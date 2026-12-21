#!/usr/bin/env python3
"""Command-line interface for checking assembly ends against telomere sequences."""

from __future__ import annotations

import argparse
from pathlib import Path

from .scanner import ScanOptions, scan_assembly


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
	parser = argparse.ArgumentParser(
		description="Check assembly ends for Streptomycete telomere sequences using BLAST.",
		formatter_class=argparse.ArgumentDefaultsHelpFormatter,
	)
	parser.add_argument("assembly", type=Path, help="Input assembly FASTA")
	parser.add_argument(
		"--telomeres",
		type=Path,
		help="Telomere sequence FASTA used to build the BLAST database",
		default=Path(__file__).parent / "data/all_mcl_cluster_sequences.fasta",
	)
	parser.add_argument(
		"--telo_class",
		action="store_true",
		help="Use data/telo_classes.fasta for Algora-gllardo et al. 2021 clusters instead of the default telomere FASTA",
	)
	parser.add_argument(
		"--window-size",
		type=int,
		default=240,
		help="Terminal window size to scan from each contig end",
	)
	parser.add_argument(
		"--end-tolerance",
		"--terminal-bases",
		dest="end_tolerance",
		type=int,
		default=3,
		help="Allow a hit to start/end within this many bases of the contig end",
	)
	parser.add_argument("--min-identity", type=float, default=70.0, help="Minimum percent identity for a hit")
	parser.add_argument(
		"--min-query-coverage",
		type=float,
		default=0.0,
		help="Minimum percent query coverage for a hit",
	)
	parser.add_argument(
		"--min-alignment-length",
		type=int,
		default=50,
		help="Minimum aligned length for a hit",
	)
	parser.add_argument("--max-evalue", type=float, default=1e-5, help="Maximum E-value to keep from BLAST")
	parser.add_argument(
		"--full-telomere-length",
		type=int,
		default=None,
		help="Expected full telomere length for coverage classification; default infers from matched reference",
	)
	parser.add_argument(
		"--full-table",
		action="store_true",
		help="Output full BLAST-detail table instead of compact output",
	)
	parser.add_argument(
		"--out",
		type=Path,
		default=None,
		help="Write results to this TSV file instead of stdout",
	)
	return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
	args = parse_args(argv)
	telomeres = (
		Path(__file__).parent / "data/telo_classes.fasta"
		if args.telo_class
		else args.telomeres
	)
	return scan_assembly(
		ScanOptions(
			assembly=args.assembly,
			telomeres=telomeres,
			window_size=args.window_size,
			end_tolerance=args.end_tolerance,
			min_identity=args.min_identity,
			min_query_coverage=args.min_query_coverage,
			min_alignment_length=args.min_alignment_length,
			max_evalue=args.max_evalue,
			full_telomere_length=args.full_telomere_length,
			full_table=args.full_table,
			out=args.out,
		)
	)


if __name__ == "__main__":
	raise SystemExit(main())
