#!/usr/bin/env python3
"""Compatibility imports and entry point for the telotjek command."""

from .hit_parsing import classify_subject_coverage, is_terminal_hit, select_best_hit
from .blast import BlastHit, blast_query, build_blast_db
from .cli import main, parse_args
from .fasta import FastaRecord, read_fasta, write_fasta


if __name__ == "__main__":
	raise SystemExit(main())
