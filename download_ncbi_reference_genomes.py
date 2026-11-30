import argparse
import csv
import gzip
import hashlib
import json
import logging
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
import zipfile
from dataclasses import dataclass
from pathlib import Path

INSTALL_URL = "https://www.ncbi.nlm.nih.gov/datasets/docs/v2/command-line-tools/download-and-install/"
ASSEMBLY_LEVELS = ("chromosome", "complete", "contig", "scaffold")
ACCESSION_RE = re.compile(r"^GCF_\d+\.\d+$")

MANIFEST_FIELDS = (
    "assembly_accession",
    "taxid",
    "organism_name",
    "assembly_level",
    "refseq_category",
    "assembly_name",
    "assembly_status",
    "source_database",
    "source_fasta",
    "local_path",
    "size_bytes",
    "md5",
    "status",
)

FAILED_FIELDS = ("assembly_accession", "taxid", "reason", "detail")


@dataclass(frozen=True)
class AssemblyRecord:
    accession: str
    taxid: str
    organism_name: str
    assembly_level: str
    refseq_category: str
    assembly_name: str
    assembly_status: str
    source_database: str


def positive_int(value: str) -> int:
    number = int(value)
    if number <= 0:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return number


def positive_float(value: str) -> float:
    number = float(value)
    if number <= 0:
        raise argparse.ArgumentTypeError("must be a positive number")
    return number


def assembly_levels(value: str) -> list[str]:
    levels = [part.strip().lower() for part in value.split(",") if part.strip()]
    invalid = [part for part in levels if part not in ASSEMBLY_LEVELS]
    if invalid:
        raise argparse.ArgumentTypeError(f"invalid assembly level(s): {', '.join(invalid)}")
    return levels


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="RefSeq Genome Fetcher - download all NCBI RefSeq reference genomes for a taxid and its descendants."
    )
    parser.add_argument("taxid", type=positive_int, help="NCBI taxonomy ID")
    parser.add_argument("-o", "--output-dir", required=True, type=Path, help="Flat output directory")
    parser.add_argument(
        "--datasets-bin",
        default=os.environ.get("NCBI_DATASETS_BIN", "datasets"),
        help="NCBI Datasets CLI executable (default: datasets or NCBI_DATASETS_BIN)",
    )
    parser.add_argument(
        "--assembly-level",
        type=assembly_levels,
        default=[],
        metavar="LEVEL[,LEVEL...]",
        help=f"Limit to: {', '.join(ASSEMBLY_LEVELS)}",
    )
    parser.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"), help="NCBI API key")
    parser.add_argument("--max-workers", type=int, default=10, help="Rehydration workers, 1-30 (default: 10)")
    parser.add_argument(
        "--retries",
        type=positive_int,
        default=3,
        help="Attempts per NCBI Datasets command (default: 3)",
    )
    parser.add_argument(
        "--retry-delay",
        type=positive_float,
        default=2.0,
        help="Initial retry delay in seconds, doubled after each failure (default: 2)",
    )
    parser.add_argument(
        "--resume",
        action="store_true",
        help="Reuse .datasets_work and keep final FASTAs whose MD5 still matches md5sum.txt",
    )
    parser.add_argument("--dry-run", action="store_true", help="Print commands without downloading")
    parser.add_argument(
        "--log-level",
        default="INFO",
        choices=("DEBUG", "INFO", "WARNING", "ERROR"),
        help="Logging level (default: INFO)",
    )
    return parser.parse_args(argv)


def resolve_datasets_bin(name: str) -> str | None:
    found = shutil.which(name)
    if found:
        return found
    candidate = Path(name).expanduser()
    if candidate.is_file() and os.access(candidate, os.X_OK):
        return str(candidate.resolve())
    return None


def format_command(command: list[str], api_key: str | None = None) -> str:
    return " ".join("<API_KEY>" if api_key and part == api_key else shlex.quote(str(part)) for part in command)


def build_download_command(datasets_bin: str, taxid: int, zip_path: Path, args: argparse.Namespace) -> list[str]:
    command = [
        datasets_bin,
        "download",
        "genome",
        "taxon",
        str(taxid),
        "--reference",
        "--assembly-source",
        "refseq",
        "--include",
        "genome",
        "--dehydrated",
        "--filename",
        str(zip_path),
        #"--no-progressbar",
    ]
    if args.assembly_level:
        command.extend(["--assembly-level", ",".join(args.assembly_level)])
    if args.api_key:
        command.extend(["--api-key", args.api_key])
    return command


def build_rehydrate_command(datasets_bin: str, extracted_dir: Path, args: argparse.Namespace) -> list[str]:
    command = [
        datasets_bin,
        "rehydrate",
        "--directory",
        str(extracted_dir),
        "--gzip",
        "--max-workers",
        str(args.max_workers),
        #"--no-progressbar",
    ]
    if args.api_key:
        command.extend(["--api-key", args.api_key])
    return command


def run_command(command: list[str], api_key: str | None, retries: int, retry_delay: float) -> None:
    rendered = format_command(command, api_key)
    for attempt in range(1, retries + 1):
        logging.info("Running: %s", rendered)
        try:
            result = subprocess.run([str(part) for part in command], capture_output=True, text=True)
        except (OSError, subprocess.SubprocessError) as error:
            detail = str(error)
            label = "process error"
        else:
            if result.returncode == 0:
                if (result.stderr or "").strip():
                    logging.debug("stderr: %s", result.stderr.strip())
                return
            detail = (result.stderr or result.stdout or "").strip()
            label = f"exit {result.returncode}"

        message = f"Command failed ({label}, attempt {attempt}/{retries}): {rendered}"
        if detail:
            message = f"{message}\n{detail}"
        if attempt == retries:
            raise RuntimeError(message)
        wait = retry_delay * (2 ** (attempt - 1))
        logging.warning("%s; retrying in %.1fs", message.replace("\n", " | "), wait)
        time.sleep(wait)


def md5_of_fasta(path: Path) -> str:
    digest = hashlib.md5()
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_md5_checksums(path: Path) -> dict[str, str]:
    checksums: dict[str, str] = {}
    for line in path.read_text().splitlines():
        parts = line.split(None, 1)
        if len(parts) != 2:
            continue
        digest, name = parts
        name = name.strip()
        if name.startswith("*"):
            name = name[1:]
        if name.startswith("./"):
            name = name[2:]
        checksums[name] = digest.lower()
    return checksums


def expected_md5(checksums: dict[str, str], accession: str) -> str | None:
    marker = f"/{accession}/"
    for name, digest in checksums.items():
        if marker in name and name.endswith("_genomic.fna"):
            return digest
    return None


def completed_accessions(output_dir: Path, checksums: dict[str, str]) -> set[str]:
    completed: set[str] = set()
    for path in output_dir.glob("GCF_*_genomic.fna.gz"):
        match = re.match(r"^(GCF_\d+\.\d+)_genomic\.fna\.gz$", path.name)
        if not match:
            continue
        accession = match.group(1)
        digest = expected_md5(checksums, accession)
        if not digest or not is_valid_gzip_fasta(path):
            continue
        try:
            actual = md5_of_fasta(path)
        except OSError:
            continue
        if actual == digest:
            completed.add(accession)
    return completed


def prune_fetch_txt(extracted_dir: Path, completed: set[str]) -> tuple[int, int]:
    path = extracted_dir / "ncbi_dataset" / "fetch.txt"
    if not path.is_file():
        return 0, 0
    kept: list[str] = []
    removed = 0
    for line in path.read_text().splitlines():
        target = line.split("\t")[-1].strip()
        match = re.search(r"(?:^|/)data/(GCF_\d+\.\d+)/", target)
        if match and match.group(1) in completed:
            removed += 1
            continue
        kept.append(line)
    if removed:
        temporary = path.with_name(f"{path.name}.tmp.{os.getpid()}.{time.time_ns()}")
        temporary.write_text("\n".join(kept) + ("\n" if kept else ""))
        os.replace(temporary, path)
    return len(kept), removed


def extract_zip_safe(zip_path: Path, destination: Path) -> None:
    destination = destination.resolve()
    with zipfile.ZipFile(zip_path) as archive:
        for member in archive.infolist():
            member_path = (destination / member.filename).resolve()
            if not member_path.is_relative_to(destination):
                raise RuntimeError(f"Unsafe path in dataset zip: {member.filename}")
        archive.extractall(destination)


def load_assembly_records(report_path: Path) -> list[AssemblyRecord]:
    records = []
    with report_path.open() as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip():
                continue
            try:
                data = json.loads(line)
            except json.JSONDecodeError as error:
                raise RuntimeError(f"Invalid assembly report line {line_number}: {error}") from error
            accession = data.get("accession") or data.get("currentAccession")
            if not accession:
                raise RuntimeError(f"Assembly report line {line_number} has no accession")
            organism = data.get("organism") or {}
            assembly_info = data.get("assemblyInfo") or {}
            records.append(
                AssemblyRecord(
                    accession=str(accession),
                    taxid=str(organism.get("taxId") or ""),
                    organism_name=str(organism.get("organismName") or organism.get("commonName") or ""),
                    assembly_level=str(assembly_info.get("assemblyLevel") or ""),
                    refseq_category=str(assembly_info.get("refseqCategory") or ""),
                    assembly_name=str(assembly_info.get("assemblyName") or ""),
                    assembly_status=str(assembly_info.get("assemblyStatus") or ""),
                    source_database=str(data.get("sourceDatabase") or ""),
                )
            )
    return records


def find_source_fasta(data_dir: Path, accession: str) -> Path | None:
    assembly_dir = data_dir / accession
    for pattern in ("*_genomic.fna.gz", "*_genomic.fna"):
        matches = sorted(assembly_dir.glob(pattern))
        if matches:
            return matches[0]
    return None


def is_valid_gzip_fasta(path: Path) -> bool:
    try:
        if not path.is_file() or path.stat().st_size == 0:
            return False
        with gzip.open(path, "rb") as handle:
            if not handle.readline().startswith(b">"):
                return False
            while handle.read(1024 * 1024):
                pass
        return True
    except (OSError, EOFError):
        return False


def write_gzip_copy(source: Path, destination: Path) -> None:
    with source.open("rb") as source_handle, gzip.open(destination, "wb") as destination_handle:
        shutil.copyfileobj(source_handle, destination_handle)


def atomic_copy(source: Path, destination: Path, needs_gzip: bool) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(f"{destination.name}.tmp.{os.getpid()}.{time.time_ns()}")
    try:
        if needs_gzip:
            write_gzip_copy(source, temporary)
        else:
            shutil.copyfile(source, temporary)
        if not is_valid_gzip_fasta(temporary):
            raise RuntimeError(f"Downloaded sequence is not a valid gzipped FASTA: {source}")
        os.replace(temporary, destination)
    except Exception:
        if temporary.exists():
            temporary.unlink()
        raise


def write_tsv(path: Path, fieldnames: tuple[str, ...], rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def flatten_outputs(extracted_dir: Path, output_dir: Path) -> dict[str, int]:
    data_dir = extracted_dir / "ncbi_dataset" / "data"
    report_path = data_dir / "assembly_data_report.jsonl"
    if not report_path.is_file():
        raise RuntimeError(f"Missing assembly data report: {report_path}")
    md5_path = extracted_dir / "md5sum.txt"
    if not md5_path.is_file():
        raise RuntimeError(f"Missing MD5 checksums: {md5_path}")

    checksums = load_md5_checksums(md5_path)
    records = load_assembly_records(report_path)
    output_dir.mkdir(parents=True, exist_ok=True)
    manifest_rows: list[dict[str, object]] = []
    failed_rows: list[dict[str, object]] = []
    counts = {"downloaded": 0, "skipped": 0, "failed": 0, "total": len(records)}

    for record in records:
        source_fasta = find_source_fasta(data_dir, record.accession)
        source_name = str(source_fasta) if source_fasta else ""
        destination = output_dir / f"{record.accession}_genomic.fna.gz"
        digest = expected_md5(checksums, record.accession)

        if not ACCESSION_RE.match(record.accession):
            reason = "not_refseq_accession"
            detail = f"Accession is not a current RefSeq assembly accession: {record.accession}"
        elif not digest:
            reason = "md5_not_found"
            detail = f"No md5sum.txt entry found for {record.accession}"
        elif is_valid_gzip_fasta(destination):
            try:
                actual = md5_of_fasta(destination)
            except OSError as error:
                reason = "md5_verification_failed"
                detail = str(error)
            else:
                if actual == digest:
                    counts["skipped"] += 1
                    manifest_rows.append(
                        {
                            "assembly_accession": record.accession,
                            "taxid": record.taxid,
                            "organism_name": record.organism_name,
                            "assembly_level": record.assembly_level,
                            "refseq_category": record.refseq_category,
                            "assembly_name": record.assembly_name,
                            "assembly_status": record.assembly_status,
                            "source_database": record.source_database,
                            "source_fasta": source_name,
                            "local_path": str(destination),
                            "size_bytes": destination.stat().st_size,
                            "md5": digest,
                            "status": "skipped",
                        }
                    )
                    continue
                destination.unlink(missing_ok=True)
                reason = "md5_mismatch"
                detail = f"Expected MD5 {digest}, found {actual} for {destination}"
        elif source_fasta is None:
            reason = "fasta_not_found"
            detail = f"No genomic FASTA found under {data_dir / record.accession}"
        else:
            try:
                atomic_copy(source_fasta, destination, source_fasta.suffix == ".fna")
                actual = md5_of_fasta(destination)
            except Exception as error:
                if destination.exists() and not is_valid_gzip_fasta(destination):
                    destination.unlink()
                reason = "copy_or_validation_failed"
                detail = str(error)
            else:
                if actual != digest:
                    destination.unlink(missing_ok=True)
                    reason = "md5_mismatch"
                    detail = f"Expected MD5 {digest}, found {actual} for {destination}"
                else:
                    counts["downloaded"] += 1
                    manifest_rows.append(
                        {
                            "assembly_accession": record.accession,
                            "taxid": record.taxid,
                            "organism_name": record.organism_name,
                            "assembly_level": record.assembly_level,
                            "refseq_category": record.refseq_category,
                            "assembly_name": record.assembly_name,
                            "assembly_status": record.assembly_status,
                            "source_database": record.source_database,
                            "source_fasta": source_name,
                            "local_path": str(destination),
                            "size_bytes": destination.stat().st_size,
                            "md5": digest,
                            "status": "downloaded",
                        }
                    )
                    continue

        counts["failed"] += 1
        failed_rows.append(
            {
                "assembly_accession": record.accession,
                "taxid": record.taxid,
                "reason": reason,
                "detail": detail,
            }
        )

    manifest_rows.sort(key=lambda row: str(row["assembly_accession"]))
    failed_rows.sort(key=lambda row: str(row["assembly_accession"]))
    write_tsv(output_dir / "manifest.tsv", MANIFEST_FIELDS, manifest_rows)
    write_tsv(output_dir / "failed.tsv", FAILED_FIELDS, failed_rows)
    return counts


def main(argv=None) -> int:
    args = parse_args(argv)
    logging.basicConfig(
        level=getattr(logging, args.log_level),
        format="%(asctime)s - %(levelname)s - %(message)s",
    )

    if not 1 <= args.max_workers <= 30:
        logging.error("--max-workers must be between 1 and 30")
        return 1
    if args.retry_delay <= 0:
        logging.error("--retry-delay must be greater than zero")
        return 1

    datasets_bin = resolve_datasets_bin(args.datasets_bin)
    if datasets_bin is None:
        logging.error("NCBI Datasets CLI not found: %s", args.datasets_bin)
        logging.error("Install it from %s or pass --datasets-bin /path/to/datasets", INSTALL_URL)
        return 1

    work_dir = args.output_dir / ".datasets_work"
    zip_path = work_dir / "dataset.zip"
    extracted_dir = work_dir / "dataset"
    download_command = build_download_command(datasets_bin, args.taxid, zip_path, args)
    rehydrate_command = build_rehydrate_command(datasets_bin, extracted_dir, args)

    if args.dry_run:
        print(format_command(download_command, args.api_key))
        print(format_command(rehydrate_command, args.api_key))
        return 0

    work_dir.mkdir(parents=True, exist_ok=True)
    report_path = extracted_dir / "ncbi_dataset" / "data" / "assembly_data_report.jsonl"
    resume_ready = args.resume and zip_path.is_file() and report_path.is_file()

    try:
        if resume_ready:
            logging.info("Resuming from existing work directory: %s", work_dir)
        else:
            if zip_path.exists():
                zip_path.unlink()
            if extracted_dir.exists():
                shutil.rmtree(extracted_dir)
            run_command(download_command, args.api_key, args.retries, args.retry_delay)
            extract_zip_safe(zip_path, extracted_dir)

        md5_path = extracted_dir / "md5sum.txt"
        if not md5_path.is_file():
            raise RuntimeError(f"Missing MD5 checksums: {md5_path}")
        checksums = load_md5_checksums(md5_path)
        remaining = 0
        if args.resume:
            completed = completed_accessions(args.output_dir, checksums)
            remaining, pruned = prune_fetch_txt(extracted_dir, completed)
            logging.info("Resume: %d completed entries skipped, %d fetch entries remain", pruned, remaining)

        if remaining or not args.resume:
            run_command(rehydrate_command, args.api_key, args.retries, args.retry_delay)
        else:
            logging.info("All fetch entries already satisfied; skipping rehydration")

        counts = flatten_outputs(extracted_dir, args.output_dir)
    except Exception as error:
        logging.error("Download failed: %s", error)
        logging.error("Work directory retained for debugging: %s", work_dir)
        return 1

    logging.info(
        "Assemblies: %d total, %d downloaded, %d skipped, %d failed",
        counts["total"],
        counts["downloaded"],
        counts["skipped"],
        counts["failed"],
    )
    shutil.rmtree(work_dir)
    return 2 if counts["failed"] else 0


if __name__ == "__main__":
    sys.exit(main())
