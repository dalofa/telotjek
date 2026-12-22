from pathlib import Path

from telotjek.fasta import FastaRecord, read_fasta, write_fasta


def test_read_fasta_parses_multiple_multiline_records(tmp_path: Path) -> None:
	fasta_path = tmp_path / "input.fasta"
	fasta_path.write_text(
		">contig-1 description text\n"
		"ACGT\n"
		"TGCA\n"
		"\n"
		">contig-2 another description\n"
		"NNNN\n"
	)

	assert list(read_fasta(fasta_path)) == [
		FastaRecord(name="contig-1", sequence="ACGTTGCA"),
		FastaRecord(name="contig-2", sequence="NNNN"),
	]


def test_read_fasta_returns_empty_iterator_for_empty_file(tmp_path: Path) -> None:
	fasta_path = tmp_path / "empty.fasta"
	fasta_path.write_text("")

	assert list(read_fasta(fasta_path)) == []


def test_write_fasta_round_trips_records_from_an_iterable(tmp_path: Path) -> None:
	records = [
		FastaRecord(name="contig-1", sequence="ACGT" * 20),
		FastaRecord(name="contig-2", sequence="NNNN"),
	]
	fasta_path = tmp_path / "roundtrip.fasta"

	write_fasta((record for record in records), fasta_path)

	assert list(read_fasta(fasta_path)) == records
