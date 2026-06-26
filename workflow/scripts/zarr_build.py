#!/usr/bin/env python3
"""Build a Zarr v3 store with the alignment hierarchy.

Layout (per hg38 reference chromosome)::

    /                Group   (attrs: genome, reference, n_species)
    /<chrom>         Group   (attrs: chrom_size)
    /<chrom>/seq     Array {n_species, chrom_len}  uint8   alignment matrix (species x position)
    /<chrom>/phyloP  Array {chrom_len}             float32 conservation, per reference base
    /species         Array {n_species}             ordered species/accession labels

The store is written with the safe parallel pattern (one writer per chromosome
group -> disjoint chunks -> lock-free), exposed as three subcommands:

  init        single process: lay out the whole hierarchy, write NO chunk data
  write       one worker per chromosome: fill ONLY its own group's seq + phyloP
  consolidate single process, once, after every writer has finished

`seq` is encoded with the lookup table from the pipeline config, passed to the `write`
subcommand via --encoding/--unknown. It is dense over the full reference contig: positions
not covered by any alignment block keep the fill value (`--seq-fill`, which must equal the
encoding's unknown code). `phyloP` is read from the per-base bigWig via pybigtools.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pybigtools
import zarr
from loguru import logger

zarr.config.set({"codec_pipeline.path": "zarrs.ZarrsCodecPipeline"})

from zarr.storage import LocalStore

from encoding import build_lookup, parse_codes
from taffy.lib import AlignmentReader, get_column_iterator

# A reference column whose first row is this byte is an insertion in non-reference
# species (no reference coordinate) and is skipped. Structural — independent of the
# configurable code assigned to '-'.
REF_GAP_CHAR = ord("-")


def load_species(sort_file: Path) -> list[str]:
    """Read the taffy sort file, stripping the trailing '.' label suffix."""
    species = []
    for line in sort_file.read_text().splitlines():
        name = line.strip().rstrip(".")
        if name:
            species.append(name)
    return species


def load_chrom_sizes(contigs_file: Path, reference: str) -> dict[str, int]:
    """Parse `ref_contigs.tsv` ('<reference>.<chrom>\\t<length>') into {chrom: length}."""
    prefix = reference + "."
    sizes: dict[str, int] = {}
    for line in contigs_file.read_text().splitlines():
        if not line.strip():
            continue
        name, length = line.split("\t")
        if name.startswith(prefix):
            sizes[name[len(prefix) :]] = int(length)
    return sizes


def cmd_init(args: argparse.Namespace) -> None:
    species = load_species(args.sort_file)
    sizes = load_chrom_sizes(args.contigs, args.reference)
    n = len(species)

    missing = [c for c in args.chromosomes if c not in sizes]
    if missing:
        raise SystemExit(f"ERROR: chromosomes absent from {args.contigs}: {missing}")

    root = zarr.create_group(store=LocalStore(args.store), overwrite=True)
    root.attrs.update(genome="hg38", reference=args.reference, n_species=n)

    sp = root.create_array("species", shape=(n,), dtype="<U24")
    sp[:] = np.array(species, dtype="<U24")

    for chrom in args.chromosomes:
        size = sizes[chrom]
        grp = root.create_group(chrom)
        grp.attrs["chrom_size"] = size
        grp.create_array(
            "seq",
            shape=(n, size),
            chunks=(n, args.seq_chunk_bp),
            dtype="uint8",
            fill_value=args.seq_fill,
        )
        grp.create_array(
            "phyloP",
            shape=(size,),
            chunks=(args.seq_chunk_bp,),
            dtype="float32",
            fill_value=float("nan"),
        )
    logger.success(
        "init: {} chromosome groups, {} species -> {}",
        len(args.chromosomes),
        n,
        args.store,
    )


def _fill_seq(seq, taf_path: Path, block_bp: int, lookup: np.ndarray) -> None:
    """Stream the sorted TAF column-by-column into the dense seq array.

    Columns are encoded with the LUT and scattered to their reference position.
    Reference-insertion columns (row 0 is a gap) have no reference coordinate and
    are skipped. Contiguous runs of reference positions are flushed as single
    slice writes; uncovered positions keep the array fill value.
    """
    n_species = seq.shape[0]
    buf = np.empty((n_species, block_bp), dtype=np.uint8)
    cnt = 0
    run_start = 0
    expected = -1
    total = 0

    def flush() -> None:
        nonlocal cnt
        if cnt:
            seq[:, run_start : run_start + cnt] = buf[:, :cnt]
            cnt = 0

    with AlignmentReader(str(taf_path)) as reader:
        for col_str, (ref_pos,) in get_column_iterator(
            reader, include_sequence_names=False
        ):
            col_bytes = np.frombuffer(col_str.encode("ascii"), dtype=np.uint8)
            if col_bytes[0] == REF_GAP_CHAR:
                continue
            if cnt and (ref_pos != expected or cnt >= block_bp):
                flush()
                run_start = ref_pos
            elif cnt == 0:
                run_start = ref_pos
            buf[:, cnt] = lookup[col_bytes]
            cnt += 1
            expected = ref_pos + 1
            total += 1
            if total % 10_000_000 == 0:
                logger.info("seq: {:,} ref positions", total)
    flush()
    logger.info("seq done: {:,} reference positions", total)


def _fill_phylop(phylop, bigwig: str, chrom: str, block_bp: int) -> None:
    """Read per-base phyloP for `chrom` from the bigWig into the dense array."""
    size = phylop.shape[0]
    bw = pybigtools.open(bigwig)
    for start in range(0, size, block_bp):
        end = min(start + block_bp, size)
        vals = bw.values(chrom, start, end, fillna=None)  # float64, NaN where uncovered
        phylop[start:end] = np.asarray(vals, dtype=np.float32)
    logger.info("phyloP done: {:,} positions", size)


def cmd_write(args: argparse.Namespace) -> None:
    lookup = build_lookup(
        parse_codes(args.encoding),
        args.unknown,
        softmask_insensitive=not args.no_softmask,
    )
    # Re-open the store inside the worker (handles do not cross processes).
    root = zarr.open_group(store=LocalStore(args.store), mode="r+")
    grp = root[args.chrom]
    _fill_seq(grp["seq"], args.taf, args.block_bp, lookup)
    _fill_phylop(grp["phyloP"], args.bigwig, args.chrom, args.block_bp)
    logger.success("{} complete", args.chrom)


def cmd_consolidate(args: argparse.Namespace) -> None:
    zarr.consolidate_metadata(LocalStore(args.store))
    logger.success("consolidated metadata: {}", args.store)


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = ap.add_subparsers(dest="command", required=True)

    pi = sub.add_parser("init", help="build the empty hierarchy (single process)")
    pi.add_argument("--store", required=True)
    pi.add_argument("--sort-file", required=True, type=Path)
    pi.add_argument("--contigs", required=True, type=Path)
    pi.add_argument("--reference", required=True)
    pi.add_argument("--chromosomes", required=True, nargs="+")
    pi.add_argument("--seq-chunk-bp", type=int, default=1_048_576)
    pi.add_argument("--seq-fill", type=int, default=0)
    pi.set_defaults(func=cmd_init)

    pw = sub.add_parser("write", help="fill one chromosome group (one worker)")
    pw.add_argument("--store", required=True)
    pw.add_argument("--chrom", required=True)
    pw.add_argument("--taf", required=True, type=Path)
    pw.add_argument("--bigwig", required=True)
    pw.add_argument("--block-bp", type=int, default=1_048_576)
    pw.add_argument(
        "--encoding",
        required=True,
        help="ASCII->code map as comma-separated CHAR=CODE pairs (from config encoding.codes)",
    )
    pw.add_argument(
        "--unknown",
        type=int,
        default=0,
        help="uint8 code for characters absent from --encoding (default 0)",
    )
    pw.add_argument(
        "--no-softmask",
        action="store_true",
        help="treat case-sensitively (default folds lowercase to the same code)",
    )
    pw.set_defaults(func=cmd_write)

    pc = sub.add_parser("consolidate", help="consolidate metadata once at the end")
    pc.add_argument("--store", required=True)
    pc.set_defaults(func=cmd_consolidate)

    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
