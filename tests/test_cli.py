from pathlib import Path

import pytest

from telotjek import cli


def test_parse_args_defaults_and_terminal_bases_alias() -> None:
	args = cli.parse_args(["assembly.fasta", "--terminal-bases", "5"])

	assert args.assembly == Path("assembly.fasta")
	assert args.window_size == 240
	assert args.end_tolerance == 5
	assert args.min_identity == 70.0
	assert args.min_query_coverage == 0.0
	assert args.min_alignment_length == 50
	assert args.max_evalue == 1e-5
	assert args.full_table is False


def test_main_maps_arguments_to_scan_options(
	tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
	assembly = tmp_path / "assembly.fasta"
	custom_telomeres = tmp_path / "custom.fasta"
	captured = {}

	def fake_scan(options: cli.ScanOptions) -> int:
		captured["options"] = options
		return 7

	monkeypatch.setattr(cli, "scan_assembly", fake_scan)

	result = cli.main(
		[
			str(assembly),
			"--telomeres",
			str(custom_telomeres),
			"--window-size",
			"180",
			"--end-tolerance",
			"4",
			"--min-identity",
			"85",
			"--min-query-coverage",
			"20",
			"--min-alignment-length",
			"60",
			"--max-evalue",
			"0.001",
			"--full-telomere-length",
			"210",
			"--full-table",
		]
	)

	options = captured["options"]
	assert result == 7
	assert options == cli.ScanOptions(
		assembly=assembly,
		telomeres=custom_telomeres,
		window_size=180,
		end_tolerance=4,
		min_identity=85.0,
		min_query_coverage=20.0,
		min_alignment_length=60,
		max_evalue=0.001,
		full_telomere_length=210,
		full_table=True,
		out=None,
	)


def test_telo_class_selects_bundled_reference(
	tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
	captured = {}

	def fake_scan(options: cli.ScanOptions) -> int:
		captured["options"] = options
		return 0

	monkeypatch.setattr(cli, "scan_assembly", fake_scan)

	cli.main([str(tmp_path / "assembly.fasta"), "--telo_class"])

	assert captured["options"].telomeres == Path(cli.__file__).parent / "data/telo_classes.fasta"
