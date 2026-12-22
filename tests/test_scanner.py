import csv
from pathlib import Path

import pytest

from telotjek import scanner
from telotjek.blast import BlastHit
from telotjek.fasta import FastaRecord, read_fasta


def make_options(assembly: Path, telomeres: Path, **overrides) -> scanner.ScanOptions:
	values = {
		"assembly": assembly,
		"telomeres": telomeres,
		"window_size": 4,
		"end_tolerance": 3,
		"min_identity": 70.0,
		"min_query_coverage": 0.0,
		"min_alignment_length": 1,
		"max_evalue": 1e-5,
		"full_telomere_length": None,
		"full_table": False,
		"out": None,
	}
	values.update(overrides)
	return scanner.ScanOptions(**values)


def make_hit(query_id: str) -> BlastHit:
	return BlastHit(
		query_id=query_id,
		subject_id="telomere",
		pident=100.0,
		length=4,
		qstart=1,
		qend=4,
		sstart=1,
		send=4,
		evalue=0.0,
		bitscore=8.0,
		qlen=4,
		slen=4,
	)


def setup_scan_mocks(monkeypatch: pytest.MonkeyPatch, hits: list[BlastHit]) -> list[list[FastaRecord]]:
	queries_seen = []

	def fake_blast_query(query_path: Path, db_prefix: Path, max_evalue: float) -> list[BlastHit]:
		queries_seen.append(list(read_fasta(query_path)))
		return hits

	monkeypatch.setattr(scanner, "build_blast_db", lambda *args: None)
	monkeypatch.setattr(scanner, "blast_query", fake_blast_query)
	return queries_seen


def test_scan_assembly_queries_both_contig_ends_and_writes_compact_tsv(
	tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
	assembly = tmp_path / "assembly.fasta"
	telomeres = tmp_path / "telomeres.fasta"
	assembly.write_text(">contig-1 description\nAAAACCCCGGGGTTTT\n")
	telomeres.write_text(">reference\nACGT\n")
	query_ids = ["contig-1__left", "contig-1__right"]
	queries_seen = setup_scan_mocks(monkeypatch, [make_hit(query_id) for query_id in query_ids])

	result = scanner.scan_assembly(make_options(assembly, telomeres))

	output = capsys.readouterr().out.splitlines()
	assert result == 0
	assert queries_seen == [[
		FastaRecord("contig-1__left", "AAAA"),
		FastaRecord("contig-1__right", "TTTT"),
	]]
	assert list(csv.reader(output, delimiter="\t")) == [
		["Contig", "Side", "Match", "Coverage"],
		["contig-1", "left", "telomere", "Full"],
		["contig-1", "right", "telomere", "Full"],
	]


def test_scan_assembly_writes_full_table_and_unmatched_rows(
	tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
	assembly = tmp_path / "assembly.fasta"
	telomeres = tmp_path / "telomeres.fasta"
	output_path = tmp_path / "results.tsv"
	assembly.write_text(">contig-1\nAAAACCCC\n")
	telomeres.write_text(">reference\nACGT\n")
	setup_scan_mocks(monkeypatch, [make_hit("contig-1__left")])

	scanner.scan_assembly(
		make_options(assembly, telomeres, full_table=True, out=output_path)
	)

	with output_path.open() as handle:
		rows = list(csv.reader(handle, delimiter="\t"))
	assert len(rows) == 3
	assert len(rows[0]) == len(rows[1]) == len(rows[2]) == 16
	assert rows[1][1:5] == ["left", "telomere", "Full", "1"]
	assert rows[2][1:5] == ["right", "", "No match", "0"]


def test_scan_assembly_rejects_missing_input_files(tmp_path: Path) -> None:
	assembly = tmp_path / "missing-assembly.fasta"
	telomeres = tmp_path / "missing-telomeres.fasta"

	with pytest.raises(FileNotFoundError, match="Assembly FASTA not found"):
		scanner.scan_assembly(make_options(assembly, telomeres))

	assembly.write_text(">contig\nACGT\n")
	with pytest.raises(FileNotFoundError, match="Telomere FASTA not found"):
		scanner.scan_assembly(make_options(assembly, telomeres))


def test_scan_assembly_rejects_empty_assembly(tmp_path: Path) -> None:
	assembly = tmp_path / "empty.fasta"
	telomeres = tmp_path / "telomeres.fasta"
	assembly.write_text("")
	telomeres.write_text(">reference\nACGT\n")

	with pytest.raises(ValueError, match="No sequences found"):
		scanner.scan_assembly(make_options(assembly, telomeres))
