<div align="center">
  <img src="docs/logo.svg" alt="RefSeq Genome Fetcher logo" width="96">
</div>

# RefSeq Genome Fetcher

[![Python >=3.10](https://img.shields.io/badge/Python-%3E%3D3.10-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![NCBI Datasets CLI](https://img.shields.io/badge/NCBI-Datasets%20CLI-2E7D32)](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/command-line-tools/download-and-install/)
[![Status: research tool](https://img.shields.io/badge/status-research%20tool-orange)](#)

Download all NCBI RefSeq reference genomes for a taxonomy ID and its descendants into a flat directory of gzipped FASTA files.

RefSeq Genome Fetcher uses the NCBI Datasets CLI to fetch a dehydrated genome package, rehydrate it as gzip FASTAs, verify checksums, and write a manifest plus a failure report.

## Contents

- [Features](#features)
- [Requirements](#requirements)
- [Quick start](#quick-start)
- [Usage](#usage)
- [Options](#options)
- [How it works](#how-it-works)
- [Genome selection](#genome-selection)
- [Output](#output)
- [Resume, retry, and MD5 verification](#resume-retry-and-md5-verification)
- [Exit codes](#exit-codes)
- [Troubleshooting](#troubleshooting)
- [Documentation](#documentation)
- [Tests](#tests)
- [License](#license)

## Features

- Downloads RefSeq reference genomes for a taxid and all descendants.
- Rehydrates only genome FASTA files into a flat output directory.
- Verifies MD5 checksums of decompressed FASTA content.
- Retries NCBI Datasets CLI commands with exponential backoff.
- Supports resuming interrupted runs and reusing downloaded packages.
- Writes `manifest.tsv` and `failed.tsv` for reproducible tracking.

## Requirements

- Python 3.10 or newer.
- NCBI Datasets CLI installed. See the [NCBI Datasets CLI installation guide](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/command-line-tools/download-and-install/).
- `datasets` available on `PATH`, or provide its location with `--datasets-bin` / `NCBI_DATASETS_BIN`.
- Optional NCBI API key via `--api-key` / `NCBI_API_KEY`.

No Python package installation is required; run the script directly.

## Quick start

```bash
python3 download_ncbi_reference_genomes.py 562 -o genomes_562 \
  --datasets-bin /path/to/datasets
```

Preview commands without downloading:

```bash
python3 download_ncbi_reference_genomes.py 562 -o genomes_562 --dry-run
```

Resume after an interrupted run:

```bash
python3 download_ncbi_reference_genomes.py 562 -o genomes_562 --resume
```

## Usage

With an API key:

```bash
NCBI_API_KEY=your_key python3 download_ncbi_reference_genomes.py 562 -o genomes_562
```

Limit assembly levels:

```bash
python3 download_ncbi_reference_genomes.py 562 -o genomes_562 \
  --assembly-level complete,chromosome
```

Retry failed Datasets CLI commands with exponential backoff:

```bash
python3 download_ncbi_reference_genomes.py 562 -o genomes_562 \
  --retries 5 --retry-delay 2
```

## Options

| Option | Description |
| --- | --- |
| `taxid` | NCBI taxonomy ID. Descendants are included. |
| `-o`, `--output-dir` | Flat output directory. Required. |
| `--datasets-bin` | NCBI Datasets CLI executable. Defaults to `datasets` or `NCBI_DATASETS_BIN`. |
| `--assembly-level` | Comma-separated subset of `chromosome`, `complete`, `contig`, `scaffold`. Default: all. |
| `--api-key` | NCBI API key. Defaults to `NCBI_API_KEY`. |
| `--max-workers` | Rehydration workers, `1`-`30`. Default: `10`. |
| `--retries` | Attempts per Datasets CLI command. Default: `3`. |
| `--retry-delay` | Initial retry delay in seconds; doubled after each failure. Default: `2`. |
| `--resume` | Reuse `.datasets_work` and keep final FASTAs whose MD5 still matches `md5sum.txt`. |
| `--dry-run` | Print commands without side effects. |
| `--log-level` | `DEBUG`, `INFO`, `WARNING`, or `ERROR`. Default: `INFO`. |

## How it works

1. Builds a Datasets CLI command with `--reference --assembly-source refseq` and no `--tax-exact-match`.
2. Downloads a dehydrated genome package into `.datasets_work`.
3. Reads assembly metadata from `ncbi_dataset/data/assembly_data_report.jsonl`.
4. Rehydrates genome FASTA files into the flat output directory.
5. Checks each decompressed FASTA against `md5sum.txt`.
6. Writes `manifest.tsv` for successes and `failed.tsv` for per-assembly failures.

## Genome selection

- Only RefSeq assemblies are requested via `--reference --assembly-source refseq`.
- Descendants are included because `--tax-exact-match` is not used.
- Only genome FASTA files are requested from the Datasets package.
- All assembly levels are included unless `--assembly-level` is given.

## Output

The output directory is flat:

```text
genomes_562/
  GCF_000001405.40_genomic.fna.gz
  GCF_000001405.41_genomic.fna.gz
  manifest.tsv
  failed.tsv
  .datasets_work/          # temporary; removed on success
```

`manifest.tsv` columns:

```text
assembly_accession  taxid  organism_name  assembly_level  refseq_category
assembly_name  assembly_status  source_database  source_fasta  local_path
size_bytes  md5  status
```

`failed.tsv` columns:

```text
assembly_accession  taxid  reason  detail
```

Common failure reasons include `not_refseq_accession`, `md5_not_found`, `md5_verification_failed`, `md5_mismatch`, `fasta_not_found`, and `copy_or_validation_failed`.

## Resume, retry, and MD5 verification

- Datasets CLI commands are retried up to `--retries` times. Delays are `--retry-delay`, twice that, four times that, and so on.
- A fatal/interrupted run retains `.datasets_work` for debugging and recovery.
- `--resume` reuses that work directory instead of discarding it.
- On resume, existing final FASTAs are checked against `md5sum.txt`. Valid ones are skipped and their entries are removed from `ncbi_dataset/fetch.txt`.
- If every fetch entry is already satisfied, rehydration is skipped.
- MD5 values apply to decompressed FASTA content. The tool decompresses `.fna.gz` files before hashing.
- Missing `md5sum.txt` is fatal. Missing checksum entries or checksum mismatches are recorded in `failed.tsv`; mismatched outputs are removed so a later run can replace them.
- The work directory is removed after a completed run, including runs with per-assembly failures. `--resume` is therefore most useful after an interrupted or fatal run.

## Exit codes

| Code | Meaning |
| --- | --- |
| `0` | Completed with no per-assembly failures. |
| `1` | Setup or fatal error, such as missing Datasets CLI, invalid arguments, download failure, or missing checksums file. |
| `2` | Completed, but one or more assemblies are listed in `failed.tsv`. |

## Troubleshooting

| Symptom | Action |
| --- | --- |
| `NCBI Datasets CLI not found` | Install the CLI or pass `--datasets-bin` / set `NCBI_DATASETS_BIN`. |
| `missing md5sum.txt` | Re-run the download; do not resume from an incomplete package. |
| Many `md5_mismatch` failures | Check for interrupted writes and re-run with `--retries`/`--resume`. |
| Rate-limit or network errors | Provide `NCBI_API_KEY` and increase `--retry-delay`. |
| Slow rehydration | Increase `--max-workers` up to `30`. |

## Documentation

- Run `python3 download_ncbi_reference_genomes.py --help` for the complete CLI reference.
- See [How it works](#how-it-works) for the download and verification pipeline.
- See [Output](#output) for generated files and column definitions.
- See the [NCBI Datasets CLI installation guide](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/command-line-tools/download-and-install/) for external setup.

## Tests

```bash
python3 -m pytest -q
python3 -m ruff check .
```

## License

Released under the [MIT License](LICENSE).
