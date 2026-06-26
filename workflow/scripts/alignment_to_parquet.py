#!/usr/bin/env python3
"""
Convert a sorted+padded TAF/MAF into a per-reference-base parquet matrix.

Assumes the input has been processed with `taffy sort -n sort.txt -p sort.txt -r sort.txt`,
so every block has exactly N rows in the same species order (matching the
sort file, with the reference as row 0).

Output schema:
    ref_pos (int64):     0-based position on the reference contig
    <species_1> (uint8): base identity at this reference position
    <species_2> (uint8): ...

The reference contig name is NOT stored as a column — it's expected to be
encoded in the directory layout via Hive partitioning (e.g.
ref_contig=chr15/part-0.parquet). Readers like polars, duckdb, and
pyarrow.dataset will expose it as a virtual column automatically.

Each cell is a uint8 encoded with the lookup table from the pipeline config, passed
in via --encoding/--unknown.

Only emits rows where the reference has a non-gap base. Columns representing
insertions in non-reference species relative to the reference are skipped.
"""

import argparse
import subprocess
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from loguru import logger
from tqdm import tqdm

from encoding import build_lookup, parse_codes
from taffy.lib import AlignmentReader, TafIndex, get_column_iterator

# A reference column whose first row is this byte is an insertion in non-reference
# species (no reference coordinate) and is skipped. Structural — independent of the
# configurable code assigned to '-'.
REF_GAP_CHAR = ord("-")


def load_species(sort_file: Path) -> list[str]:
    """Read sort file, stripping trailing dots from --suffix_to_append_to_labels."""
    species = []
    for line in sort_file.read_text().splitlines():
        name = line.strip().rstrip(".")
        if name:
            species.append(name)
    return species


def infer_is_maf(input_path: Path) -> bool:
    """Decide whether a file is MAF vs TAF by extension, ignoring .gz."""
    name = input_path.name
    if name.endswith(".gz"):
        name = name[:-3]
    return name.endswith(".maf")


def peek_ref_contig(input_path: Path, reader_kwargs: dict) -> str:
    """Open the file briefly to grab the reference contig name from block 0."""
    with AlignmentReader(str(input_path), **reader_kwargs) as r:
        first = next(iter(r))
        ref_seq_name = first.get_column_sequences()[0]
    if "." in ref_seq_name:
        return ref_seq_name.split(".", 1)[1]
    return ref_seq_name


def get_ref_length(input_path: Path) -> int | None:
    """Shell out to `taffy stats -i FILE -s` to get the reference contig length.

    Output format is one line per contig: 'seq_name\\tlength'.
    For per-chromosome files there should be exactly one line.
    Returns None if the call fails (tqdm falls back to total-less bar).
    """
    try:
        result = subprocess.run(
            ["taffy", "stats", "-i", str(input_path), "-s", "--logLevel", "info"],
            capture_output=True,
            text=True,
            check=True,
            timeout=60,
        )
    except (
        subprocess.CalledProcessError,
        FileNotFoundError,
        subprocess.TimeoutExpired,
    ) as e:
        logger.warning("couldn't get ref length via taffy stats: {}", e)
        return None

    # Take the first (and typically only) non-empty line.
    for line in result.stdout.splitlines():
        line = line.strip()
        if not line:
            continue
        parts = line.split("\t")
        if len(parts) >= 2:
            try:
                return int(parts[1])
            except ValueError:
                continue
    return None


def convert(
    input_path: Path,
    sort_file: Path,
    output_path: Path,
    region: str | None,
    rows_per_group: int,
    compression: str,
    lookup: np.ndarray,
) -> None:
    species = load_species(sort_file)
    n_species = len(species)
    logger.info("setup: {} species, reference = {}", n_species, species[0])

    # ---- Build reader kwargs (shared between peek and main iteration) ------
    reader_kwargs = {}
    start = end = None
    if region is not None:
        seq, coords = region.split(":")
        start, end = (int(x) for x in coords.split("-"))
        tai_path = str(input_path) + ".tai"
        if not Path(tai_path).exists():
            raise SystemExit(f"ERROR: no .tai at {tai_path}; run `taffy index` first")
        reader_kwargs["taf_index"] = TafIndex(tai_path, is_maf=infer_is_maf(input_path))
        reader_kwargs["sequence_intervals"] = ((seq, start, end - start),)
        logger.info("setup: region {}:{}-{}", seq, start, end)

    # ---- Grab ref contig name once, before the main loop -------------------
    ref_contig = peek_ref_contig(input_path, reader_kwargs)
    logger.info("setup: reference contig {}", ref_contig)

    # ---- Determine total for progress bar ----------------------------------
    # If --region specified: total = region length.
    # Else: query `taffy stats -s` for the chromosome length.
    # If that fails: None (tqdm shows a total-less bar).
    if region is not None:
        pbar_total = end - start
    else:
        pbar_total = get_ref_length(input_path)
    if pbar_total is not None:
        logger.info("setup: progress total {:,} bp", pbar_total)

    # ---- Schema ------------------------------------------------------------
    # No ref_contig column — that's encoded via Hive partitioning in the
    # output directory path by the orchestrator.
    schema = pa.schema(
        [pa.field("ref_pos", pa.int64())] + [pa.field(sp, pa.uint8()) for sp in species]
    )

    # ---- Streaming buffers -------------------------------------------------
    # buf_cols[i, :] holds the raw ASCII bytes of column i (one row per ref pos).
    # At flush, we do a single vectorized LUT lookup on the whole slab.
    buf_cols = np.empty((rows_per_group, n_species), dtype=np.uint8)
    buf_pos = np.empty(rows_per_group, dtype=np.int64)
    row_count = 0
    total_rows = 0
    skipped = 0

    writer = pq.ParquetWriter(str(output_path), schema, compression=compression)
    t_start = time.time()

    def flush():
        nonlocal row_count, total_rows
        if row_count == 0:
            return
        # Vectorized LUT lookup over the entire buffer.
        encoded = lookup[buf_cols[:row_count]]  # shape (row_count, n_species)

        arrays = [pa.array(buf_pos[:row_count])]
        for i in range(n_species):
            arrays.append(pa.array(encoded[:, i]))
        writer.write_table(pa.Table.from_arrays(arrays, schema=schema))

        total_rows += row_count
        row_count = 0

    # ---- Main loop ---------------------------------------------------------
    pbar = tqdm(
        total=pbar_total,
        unit="bp",
        unit_scale=True,
        desc=f"{ref_contig}",
        smoothing=0.1,  # some smoothing on the rate estimate
        mininterval=0.5,
    )

    with AlignmentReader(str(input_path), **reader_kwargs) as reader:
        for col_str, (ref_pos,) in get_column_iterator(
            reader, include_sequence_names=False
        ):
            col_bytes = np.frombuffer(col_str.encode("ascii"), dtype=np.uint8)

            # Skip reference-insertion columns (row 0 has a gap).
            if col_bytes[0] == REF_GAP_CHAR:
                skipped += 1
                continue

            buf_cols[row_count] = col_bytes
            buf_pos[row_count] = ref_pos
            row_count += 1
            pbar.update(1)

            if row_count >= rows_per_group:
                flush()

    flush()
    pbar.close()
    writer.close()

    elapsed = time.time() - t_start
    size_mb = output_path.stat().st_size / 1e6
    logger.success(
        "{:,} ref positions, {:,} non-ref-insertion columns skipped, {:.1f}s",
        total_rows,
        skipped,
        elapsed,
    )
    logger.success("output: {} ({:.1f} MB)", output_path, size_mb)


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--input", "-i", required=True, type=Path)
    ap.add_argument(
        "--sort-file",
        "-s",
        required=True,
        type=Path,
        help="sort file used for taffy sort -n -p (defines column layout)",
    )
    ap.add_argument("--output", "-o", required=True, type=Path)
    ap.add_argument(
        "--region", default=None, help="optional SEQ:START-END (requires .tai index)"
    )
    ap.add_argument(
        "--rows-per-group",
        type=int,
        default=1_000_000,
        help="rows per parquet row group (default 1M)",
    )
    ap.add_argument(
        "--compression",
        default="zstd",
        choices=["snappy", "zstd", "gzip", "lz4", "none"],
        help="parquet compression (default zstd)",
    )
    ap.add_argument(
        "--encoding",
        required=True,
        help="ASCII->code map as comma-separated CHAR=CODE pairs (from config encoding.codes)",
    )
    ap.add_argument(
        "--unknown",
        type=int,
        default=0,
        help="uint8 code for characters absent from --encoding (default 0)",
    )
    ap.add_argument(
        "--no-softmask",
        action="store_true",
        help="treat case-sensitively (default folds lowercase to the same code)",
    )
    args = ap.parse_args()

    lookup = build_lookup(
        parse_codes(args.encoding),
        args.unknown,
        softmask_insensitive=not args.no_softmask,
    )

    convert(
        input_path=args.input,
        sort_file=args.sort_file,
        output_path=args.output,
        region=args.region,
        rows_per_group=args.rows_per_group,
        compression=None if args.compression == "none" else args.compression,
        lookup=lookup,
    )


if __name__ == "__main__":
    main()
