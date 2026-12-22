import csv
from pathlib import Path
import shutil

import pytest

from telotjek.fasta import read_fasta
from telotjek.scanner import ScanOptions, scan_assembly


TEST_DATA = Path(__file__).parent / "test_data" / "test_set.fasta"
HAS_BLAST = shutil.which("makeblastdb") is not None and shutil.which("blastn") is not None


@pytest.mark.integration
@pytest.mark.skipif(not HAS_BLAST, reason="BLAST+ executables are required")
def test_real_blast_scan_matches_fixture_expectations(
	capsys: pytest.CaptureFixture[str],
) -> None:
	records = list(read_fasta(TEST_DATA))
	assert records
	expected_matches = {}
	for record in records:
		header_fields = record.name.split("_")
		assert header_fields[-1] == "left", record.name
		assert header_fields[2] in {"yes", "no"}, record.name
		expected_matches[record.name] = header_fields[2] == "yes"

	options = ScanOptions(
		assembly=TEST_DATA,
		telomeres=Path(__file__).parents[1]
		/ "telotjek"
		/ "data"
		/ "all_mcl_cluster_sequences.fasta",
		window_size=240,
		end_tolerance=3,
		min_identity=70.0,
		min_query_coverage=0.0,
		min_alignment_length=50,
		max_evalue=1e-5,
		full_telomere_length=None,
		full_table=False,
		out=None,
	)
	assert scan_assembly(options) == 0

	output = capsys.readouterr().out.splitlines()
	results = csv.DictReader(output, delimiter="\t")
	left_results = {
		row["Contig"]: row
		for row in results
		if row["Side"] == "left"
	}

	assert left_results.keys() == expected_matches.keys()
	for contig, expected_match in expected_matches.items():
		result = left_results[contig]
		if expected_match:
			assert result["Match"], contig
			assert result["Coverage"] != "No match", contig
		else:
			assert result["Match"] == "", contig
			assert result["Coverage"] == "No match", contig
