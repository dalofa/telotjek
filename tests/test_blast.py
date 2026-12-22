from pathlib import Path
import subprocess
from types import SimpleNamespace

import pytest

from telotjek.blast import BlastHit, blast_query, build_blast_db


def test_blast_hit_coordinate_and_coverage_properties() -> None:
	hit = BlastHit(
		query_id="query",
		subject_id="subject",
		pident=95.0,
		length=80,
		qstart=1,
		qend=80,
		sstart=200,
		send=121,
		evalue=1e-20,
		bitscore=150.0,
		qlen=100,
		slen=200,
	)

	assert hit.qcov_pct == 80.0
	assert hit.strand == "-"
	assert hit.subject_start == 121
	assert hit.subject_end == 200
	assert hit.subject_covers_start(200) is False
	full_hit = BlastHit(
		"q", "s", 100.0, 200, 1, 200, 1, 200, 0.0, 400.0, 200, 200
	)
	assert full_hit.subject_covers_start(200) is True


def test_blast_hit_zero_length_query_has_zero_coverage() -> None:
	hit = BlastHit("q", "s", 0.0, 0, 0, 0, 1, 1, 1.0, 0.0, 0, 1)

	assert hit.qcov_pct == 0.0


def test_build_blast_db_invokes_makeblastdb_and_propagates_failures(
	tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
	calls = []

	def fake_run(command: list[str], **kwargs: object) -> None:
		calls.append((command, kwargs))

	monkeypatch.setattr("telotjek.blast.subprocess.run", fake_run)
	fasta_path = tmp_path / "telomeres.fasta"
	db_prefix = tmp_path / "db"

	build_blast_db(fasta_path, db_prefix)

	command, kwargs = calls[0]
	assert command == [
		"makeblastdb",
		"-in",
		str(fasta_path),
		"-dbtype",
		"nucl",
		"-parse_seqids",
		"-out",
		str(db_prefix),
	]
	assert kwargs["check"] is True

	def failing_run(*args: object, **kwargs: object) -> None:
		raise subprocess.CalledProcessError(1, "makeblastdb")

	monkeypatch.setattr("telotjek.blast.subprocess.run", failing_run)
	with pytest.raises(subprocess.CalledProcessError):
		build_blast_db(fasta_path, db_prefix)


def test_blast_query_builds_command_and_parses_tabular_hits(
	tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
	query_path = tmp_path / "query.fasta"
	db_prefix = tmp_path / "db"
	calls = []
	stdout = "q1\ts1\t99.5\t80\t1\t80\t2\t81\t1e-20\t150.0\t100\t200\n"

	def fake_run(command: list[str], **kwargs: object) -> SimpleNamespace:
		calls.append((command, kwargs))
		return SimpleNamespace(stdout=stdout)

	monkeypatch.setattr("telotjek.blast.subprocess.run", fake_run)

	hits = blast_query(query_path, db_prefix, 1e-5)

	assert hits == [
		BlastHit("q1", "s1", 99.5, 80, 1, 80, 2, 81, 1e-20, 150.0, 100, 200)
	]
	command, kwargs = calls[0]
	assert command[:7] == [
		"blastn",
		"-task",
		"blastn-short",
		"-query",
		str(query_path),
		"-db",
		str(db_prefix),
	]
	assert command[-2:] == ["-outfmt", "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen"]
	assert kwargs["check"] is True
	assert kwargs["capture_output"] is True


def test_blast_query_returns_no_hits_for_empty_output(
	tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
	monkeypatch.setattr(
		"telotjek.blast.subprocess.run",
		lambda *args, **kwargs: SimpleNamespace(stdout=""),
	)

	assert blast_query(tmp_path / "q.fa", tmp_path / "db", 1e-5) == []
