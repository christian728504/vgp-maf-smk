# vgp-maf-smk

A Snakemake workflow that converts the monolithic VGP **577-way** whole-genome alignment
(a single-copy MAF referenced on human **hg38**) into two analysis-friendly,
per-chromosome representations: an integer-encoded **Hive-partitioned Parquet** matrix
and a **Zarr v3** store.

The input MAF is hundreds of gigabytes and traversing it directly is slow. This pipeline
turns it, once, into dense columnar/array formats that downstream code can slice by
position and species without touching the alignment again.

## Overview

The alignment is anchored on the hg38 reference: every output row/column corresponds to
exactly one reference base, with one value per aligned genome. From the indexed MAF, each
reference chromosome is processed independently:

```mermaid
flowchart LR
    MAF[(577-way MAF<br/>hg38, bgzip + .tai)] --> extract
    TREE[(guide tree<br/>Newick)] --> sortfile[sort.txt<br/>tree order]
    sortfile --> extract
    extract["per-chrom extract + sort + pad<br/>(taffy view | sort | view)"] --> TAF[(sorted TAF)]
    TAF --> parquet["encode → Parquet<br/>(uint8 matrix)"]
    TAF --> zarr["fill → Zarr v3<br/>seq + phyloP"]
    BW[(phyloP bigWig)] --> zarr
    parquet --> POUT[(ref_contig=chrN/part-0.parquet)]
    zarr --> ZOUT[(alignment.zarr)]
```

Both encoders share one 256-byte lookup table (softmask-insensitive), matching the
andrewsg-zoonomia HDF5 encoding:

| Character | `*` (absent) | `A` | `C` | `G` | `T` | `N` | `M` (conflict) | `-` (gap) | other |
|-----------|-------------:|----:|----:|----:|----:|----:|---------------:|----------:|------:|
| Code      | 0            | 1   | 2   | 3   | 4   | 5   | 6              | 7         | 0     |

Columns where the reference itself is a gap (insertions in non-reference genomes) have no
reference coordinate and are skipped, keeping both outputs strictly reference-anchored.

## Features

- **One indexed pass per chromosome.** Each contig is pulled from the MAF with
  `taffy view -r`, tree-sorted, and species-padded in a single streamed pipe — no
  intermediate split/cat stages.
- **Parquet output.** A `uint8` matrix per chromosome (`ref_pos` + one column per genome),
  zstd-compressed and Hive-partitioned by `ref_contig=` for predicate/partition pushdown in
  polars, DuckDB, or pyarrow.
- **Zarr v3 output.** A store with the HDF5-style hierarchy: `/<chrom>/seq`
  `{577, chrom_len} uint8`, `/<chrom>/phyloP` `{chrom_len} float32` (read from the per-base
  bigWig), and `/species` `{577}`. Written through the Rust [`zarrs`](https://github.com/LDeakin/zarrs)
  codec pipeline.
- **Config-driven encoding.** The ASCII→uint8 lookup table is declared once in
  `config/config.yaml` and shared by both encoders, so the Parquet and Zarr matrices use one
  identical table (matching the andrewsg-zoonomia HDF5 codes).
- **Lock-free parallel Zarr writes.** Lay out the hierarchy once, then fan out one writer per
  chromosome to disjoint chunks, and consolidate metadata at the end.
- **Local or SLURM execution** via Snakemake profiles, with per-rule thread/memory requests.
- **Timestamped, per-run logs** under `logs/<RUN_ID>/`, so concurrent or repeated runs never
  overwrite each other.

## Prerequisites

- [uv](https://docs.astral.sh/uv/) for environment and dependency management
- The `taffy` CLI on `PATH` (the Python `taffy` package is installed as a dependency; the
  workflow also shells out to the `taffy` binary)
- Python ≥ 3.12 (provisioned by uv)

The input datasets are **not** included in this repository. You provide, via `config/config.yaml`:

- the bgzipped, `.tai`-indexed single-copy MAF (referenced on hg38),
- the guide tree (Newick) from the same alignment, and
- the per-base phyloP bigWig (UCSC chrom names, hg38).

## Getting started

Install dependencies:

```bash
uv sync
```

Point `config/config.yaml` at your inputs (`maf`, `tree`, `phylop_bigwig`,
`reference_genome`, and the `chromosomes` list).

Preview the plan without running anything:

```bash
uv run snakemake -n
```

Run the whole pipeline on the local machine:

```bash
uv run snakemake --profile profiles/local
```

Or build a single chromosome end-to-end (useful for a first real slice):

```bash
RUN_ID=chr22-test uv run snakemake --profile profiles/local \
  results/parquet/ref_contig=chr22/part-0.parquet \
  results/flags/zarr_chr22.done
```

Submit to a SLURM cluster (one job per chromosome per stage):

```bash
RUN_ID=$(date --iso=seconds) uv run snakemake --profile profiles/slurm
```

> [!IMPORTANT]
> Pin `RUN_ID` when using the SLURM executor. The Snakefile is re-evaluated per submitted
> job, and an unpinned id defaults to the current timestamp — pinning keeps every job's logs
> in one `logs/<RUN_ID>/` directory.

## How it works

The workflow (`workflow/Snakefile`) chains seven stage rules (plus an `all` target):

| Rule | Output | Purpose |
|------|--------|---------|
| `sort_file` | `results/sort.txt` | Order genomes by patristic distance from the reference (ete4), as a `taffy sort` name/pad file. |
| `ref_contig_lengths` | `results/ref_contigs.tsv` | Reference contig lengths from the MAF index (`taffy stats -s`). |
| `sorted_taf` | `results/sorted_taf/<chrom>.sorted.taf.gz` (+`.tai`) | Extract one chromosome, sort to tree order, pad missing genomes; RLE + bgzip + index. |
| `chrom_parquet` | `results/parquet/ref_contig=<chrom>/part-0.parquet` | Encode the sorted TAF into a `uint8` matrix. |
| `zarr_init` | `results/flags/zarr_init.done` | Create the empty Zarr hierarchy (groups, arrays, `/species`). |
| `zarr_write_chrom` | `results/flags/zarr_<chrom>.done` | Fill one chromosome's `seq` and `phyloP`. |
| `zarr_consolidate` | `results/flags/zarr_consolidated.done` | Consolidate store metadata once all writers finish. |

> [!NOTE]
> The Zarr store is not a Snakemake-tracked output; write ordering is enforced with sentinel
> flag files under `results/flags/`. To rebuild it, delete `results/alignment.zarr` together
> with `results/flags/zarr_*`.

## Configuration

All knobs live in `config/config.yaml`:

```yaml
maf: .../vgp-577way-v1-hg38.single.maf.gz   # bgzipped, .tai-indexed
tree: .../vgp-577way-v1.nwk                  # Newick guide tree
reference_genome: GCA_000001405.15           # reference accession (hg38)
chromosomes: [chr1, ..., chr22, chrX]        # contigs to materialise

encoding:                                    # the lookup table shown above
  unknown: 0                                 # code for absent/unmapped bytes
  softmask_insensitive: true                 # fold lowercase to the same code
  codes: {"*": 0, A: 1, C: 2, G: 3, T: 4, N: 5, M: 6, "-": 7}

parquet:
  compression: zstd
  rows_per_group: 1048576

zarr:
  store: results/alignment.zarr
  phylop_bigwig: .../vgp-577way-v1-hg38.single.phyloP.bw
  seq_chunk_bp: 262144   # chunk width along position axis (~2 MB compressed/chunk)
  seq_fill: 0            # uint8 fill for uncovered reference positions (== encoding.unknown)
  block_bp: 262144       # streaming window for seq/phyloP read+write
```

Execution behavior (cores, per-rule threads and memory, SLURM vs local) is set in
`profiles/local/config.yaml` and `profiles/slurm/config.yaml`.

## Outputs

**Parquet** — one partition per chromosome, schema `ref_pos: int64` followed by one
`uint8` column per genome (named by accession). Read with partition pushdown:

```python
import polars as pl

lf = pl.scan_parquet("results/parquet/", hive_partitioning=True)
lf.filter(pl.col("ref_contig") == "chr22").head().collect()
```

**Zarr v3** — a single store with the hierarchy:

```python
import zarr

root = zarr.open_group("results/alignment.zarr", mode="r")
species = root["species"][:]            # (577,) labels
seq = root["chr22"]["seq"]              # (577, chrom_len) uint8
phylop = root["chr22"]["phyloP"]        # (chrom_len,) float32
```

> [!NOTE]
> In the Zarr `seq` array, `0` is the shared sentinel for "absent" (`*`), an unmapped/unknown
> character, and the fill for reference positions not covered by any alignment block. On the
> validated 577-way build every reference base is written and every character is in the lookup
> table, so only real codes (`1`–`7`) appear in covered regions.

## Project structure

```
config/config.yaml          workflow inputs, encoding table, and chunk settings
profiles/local, slurm       Snakemake execution profiles
pyproject.toml, uv.lock     dependencies and the locked environment
workflow/Snakefile          the pipeline rules
workflow/scripts/
  encoding.py               shared ASCII->uint8 lookup-table helper
  tree_to_sort_file.py      guide tree -> distance-ordered sort file (ete4)
  alignment_to_parquet.py   sorted TAF -> uint8 Parquet matrix
  zarr_build.py             init / write / consolidate the Zarr store
```
