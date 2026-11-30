import csv
import gzip
import hashlib
import json
import subprocess
import zipfile

import pytest

import download_ncbi_reference_genomes as tool


def make_package(
    tmp_path,
    accession="GCF_000001405.40",
    fasta=">seq1\nACGT\n",
    with_fasta=True,
    with_md5=True,
    md5=None,
):
    data_dir = tmp_path / "ncbi_dataset" / "data"
    assembly_dir = data_dir / accession
    assembly_dir.mkdir(parents=True, exist_ok=True)
    report = {
        "accession": accession,
        "currentAccession": accession,
        "sourceDatabase": "SOURCE_DATABASE_REFSEQ",
        "organism": {"taxId": 9606, "organismName": "Homo sapiens"},
        "assemblyInfo": {
            "assemblyLevel": "Chromosome",
            "refseqCategory": "reference genome",
            "assemblyName": "GRCh38.p14",
            "assemblyStatus": "current",
        },
    }
    (data_dir / "assembly_data_report.jsonl").write_text(json.dumps(report) + "\n")
    if with_fasta:
        with gzip.open(assembly_dir / f"{accession}_genomic.fna.gz", "wt") as handle:
            handle.write(fasta)
    if with_md5:
        checksum = md5 or hashlib.md5(fasta.encode()).hexdigest()
        name = f"ncbi_dataset/data/{accession}/{accession}_genomic.fna"
        (tmp_path / "md5sum.txt").write_text(f"{checksum}  {name}\n")
    return tmp_path


def read_tsv(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_missing_datasets_cli_fails_fast(tmp_path, monkeypatch, caplog):
    monkeypatch.setattr(tool, "resolve_datasets_bin", lambda _: None)
    with caplog.at_level("ERROR"):
        assert tool.main(["562", "-o", str(tmp_path / "out")]) == 1
    assert "NCBI Datasets CLI not found" in caplog.text
    assert tool.INSTALL_URL in caplog.text


def test_build_command_uses_reference_refseq_and_descendants(tmp_path):
    args = tool.parse_args(
        [
            "562",
            "-o",
            str(tmp_path),
            "--assembly-level",
            "complete,chromosome",
            "--api-key",
            "secret-key",
        ]
    )
    command = tool.build_download_command("/fake/datasets", 562, tmp_path / "dataset.zip", args)
    assert command[:6] == ["/fake/datasets", "download", "genome", "taxon", "562", "--reference"]
    assert "--assembly-source" in command
    assert "refseq" in command
    assert "--include" in command
    assert "genome" in command
    assert "--dehydrated" in command
    assert "--tax-exact-match" not in command
    assert command[command.index("--assembly-level") + 1] == "complete,chromosome"
    assert "secret-key" not in tool.format_command(command, args.api_key)
    assert "<API_KEY>" in tool.format_command(command, args.api_key)


def test_dry_run_prints_redacted_commands_without_side_effects(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(tool, "resolve_datasets_bin", lambda _: "/fake/datasets")
    output_dir = tmp_path / "out"
    assert (
        tool.main(
            ["562", "-o", str(output_dir), "--dry-run", "--api-key", "secret-key", "--datasets-bin", "/fake/datasets"]
        )
        == 0
    )
    printed = capsys.readouterr().out
    assert "download genome taxon 562" in printed
    assert "rehydrate" in printed
    assert "secret-key" not in printed
    assert not output_dir.exists()


def test_flatten_outputs_creates_valid_fasta_and_manifest(tmp_path):
    package = make_package(tmp_path)
    output_dir = tmp_path / "out"

    counts = tool.flatten_outputs(package, output_dir)

    assert counts == {"downloaded": 1, "skipped": 0, "failed": 0, "total": 1}
    fasta = output_dir / "GCF_000001405.40_genomic.fna.gz"
    assert tool.is_valid_gzip_fasta(fasta)
    manifest = read_tsv(output_dir / "manifest.tsv")
    assert len(manifest) == 1
    assert manifest[0]["assembly_accession"] == "GCF_000001405.40"
    assert manifest[0]["taxid"] == "9606"
    assert manifest[0]["status"] == "downloaded"
    assert manifest[0]["local_path"] == str(fasta)
    assert not list(output_dir.glob("*.tmp.*"))

    counts_again = tool.flatten_outputs(package, output_dir)
    assert counts_again == {"downloaded": 0, "skipped": 1, "failed": 0, "total": 1}
    assert read_tsv(output_dir / "manifest.tsv")[0]["status"] == "skipped"


def test_invalid_fasta_is_recorded_and_not_copied(tmp_path):
    package = make_package(tmp_path, fasta="not a fasta")
    output_dir = tmp_path / "out"

    counts = tool.flatten_outputs(package, output_dir)

    assert counts == {"downloaded": 0, "skipped": 0, "failed": 1, "total": 1}
    assert not (output_dir / "GCF_000001405.40_genomic.fna.gz").exists()
    failed = read_tsv(output_dir / "failed.tsv")
    assert len(failed) == 1
    assert failed[0]["reason"] == "copy_or_validation_failed"
    assert not list(output_dir.glob("*.tmp.*"))


def test_missing_fasta_is_recorded(tmp_path):
    package = make_package(tmp_path, with_fasta=False)
    output_dir = tmp_path / "out"

    counts = tool.flatten_outputs(package, output_dir)

    assert counts == {"downloaded": 0, "skipped": 0, "failed": 1, "total": 1}
    failed = read_tsv(output_dir / "failed.tsv")
    assert failed[0]["reason"] == "fasta_not_found"


def test_unsafe_zip_member_is_rejected(tmp_path):
    zip_path = tmp_path / "bad.zip"
    with zipfile.ZipFile(zip_path, "w") as archive:
        archive.writestr("../outside.txt", "unexpected")
    with pytest.raises(RuntimeError, match="Unsafe path"):
        tool.extract_zip_safe(zip_path, tmp_path / "extracted")


def test_run_command_retries_failures(monkeypatch):
    responses = iter(
        [
            subprocess.CompletedProcess([], 1, stderr="boom"),
            subprocess.CompletedProcess([], 1, stderr="boom"),
            subprocess.CompletedProcess([], 0),
        ]
    )
    sleeps = []
    monkeypatch.setattr(tool.subprocess, "run", lambda *args, **kwargs: next(responses))
    monkeypatch.setattr(tool.time, "sleep", sleeps.append)

    tool.run_command(["fake"], None, 3, 0.5)

    assert sleeps == [0.5, 1.0]


def test_run_command_raises_after_retries(monkeypatch):
    sleeps = []
    monkeypatch.setattr(
        tool.subprocess,
        "run",
        lambda *args, **kwargs: subprocess.CompletedProcess([], 1, stderr="boom"),
    )
    monkeypatch.setattr(tool.time, "sleep", sleeps.append)

    with pytest.raises(RuntimeError, match="attempt 3/3"):
        tool.run_command(["fake"], None, 3, 0.01)

    assert len(sleeps) == 2


def test_md5_mismatch_is_recorded_and_output_removed(tmp_path):
    package = make_package(tmp_path, md5="0" * 32)
    output_dir = tmp_path / "out"

    counts = tool.flatten_outputs(package, output_dir)

    assert counts == {"downloaded": 0, "skipped": 0, "failed": 1, "total": 1}
    assert not (output_dir / "GCF_000001405.40_genomic.fna.gz").exists()
    failed = read_tsv(output_dir / "failed.tsv")
    assert failed[0]["reason"] == "md5_mismatch"


def test_missing_md5_entry_is_recorded(tmp_path):
    package = make_package(tmp_path, with_md5=False)
    (package / "md5sum.txt").write_text(
        "abc  ncbi_dataset/data/GCF_999999999.9/GCF_999999999.9_genomic.fna\n"
    )
    output_dir = tmp_path / "out"

    counts = tool.flatten_outputs(package, output_dir)

    assert counts == {"downloaded": 0, "skipped": 0, "failed": 1, "total": 1}
    assert read_tsv(output_dir / "failed.tsv")[0]["reason"] == "md5_not_found"


def test_missing_md5_file_is_fatal(tmp_path):
    package = make_package(tmp_path, with_md5=False)

    with pytest.raises(RuntimeError, match="Missing MD5 checksums"):
        tool.flatten_outputs(package, tmp_path / "out")


def test_prune_fetch_txt_skips_completed_entries(tmp_path):
    extracted = make_package(tmp_path)
    fetch = extracted / "ncbi_dataset" / "fetch.txt"
    fetch.write_text(
        "url1\t0\tdata/GCF_000001405.40/GCF_000001405.40_genomic.fna\n"
        "url2\t0\tdata/GCF_000000002.1/GCF_000000002.1_genomic.fna\n"
    )

    remaining, removed = tool.prune_fetch_txt(extracted, {"GCF_000001405.40"})

    assert (remaining, removed) == (1, 1)
    assert "GCF_000000002.1" in fetch.read_text()
    assert "GCF_000001405.40" not in fetch.read_text()


def test_resume_reuses_completed_output_and_skips_commands(tmp_path, monkeypatch):
    output_dir = tmp_path / "out"
    work_dir = output_dir / ".datasets_work"
    extracted = work_dir / "dataset"
    make_package(extracted)
    (work_dir / "dataset.zip").write_bytes(b"zip")
    (extracted / "ncbi_dataset" / "fetch.txt").write_text(
        "url\t0\tdata/GCF_000001405.40/GCF_000001405.40_genomic.fna\n"
    )
    assert tool.flatten_outputs(extracted, output_dir) == {
        "downloaded": 1,
        "skipped": 0,
        "failed": 0,
        "total": 1,
    }
    calls = []
    monkeypatch.setattr(tool, "resolve_datasets_bin", lambda _: "/fake/datasets")
    monkeypatch.setattr(tool, "run_command", lambda *args, **kwargs: calls.append((args, kwargs)))

    assert (
        tool.main(["562", "-o", str(output_dir), "--resume", "--datasets-bin", "/fake/datasets"])
        == 0
    )

    assert calls == []
    assert not work_dir.exists()
    assert (output_dir / "GCF_000001405.40_genomic.fna.gz").exists()
