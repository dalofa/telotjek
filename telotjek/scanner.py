from __future__ import annotations

import csv
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path

from .hit_parsing import classify_subject_coverage, select_best_hit
from .blast import BlastHit, blast_query, build_blast_db
from .fasta import FastaRecord, read_fasta, write_fasta


@dataclass(frozen=True)
class ScanOptions:
	assembly: Path
	telomeres: Path
	window_size: int
	end_tolerance: int
	min_identity: float
	min_query_coverage: float
	min_alignment_length: int
	max_evalue: float
	full_telomere_length: int | None
	full_table: bool
	out: Path | None


def _write_results(
	options: ScanOptions,
	query_meta: dict[str, tuple[str, str, int]],
	hits: list[BlastHit],
) -> None:
	hits_by_query: dict[str, list[BlastHit]] = {}
	for hit in hits:
		hits_by_query.setdefault(hit.query_id, []).append(hit)

	output_handle = options.out.open("w", newline="") if options.out else sys.stdout
	try:
		writer = csv.writer(output_handle, delimiter="\t", lineterminator="\n")
		if options.full_table:
			writer.writerow(
				[
					"Contig",
					"Side",
					"Match",
					"Coverage",
					"present",
					"query_length",
					"pident",
					"alignment_length",
					"subject_start",
					"subject_end",
					"query_coverage_pct",
					"query_start",
					"query_end",
					"strand",
					"evalue",
					"bitscore",
				]
			)
		else:
			writer.writerow(["Contig", "Side", "Match", "Coverage"])

		for query_id, (contig, side, query_length) in query_meta.items():
			best_hit = select_best_hit(
				hits_by_query.get(query_id, []),
				side=side,
				min_identity=options.min_identity,
				min_query_coverage=options.min_query_coverage,
				min_alignment_length=options.min_alignment_length,
				end_tolerance=options.end_tolerance,
			)
			if best_hit is None:
				if options.full_table:
					writer.writerow(
						[contig, side, "", "No match", 0, query_length, "", "", "", "", "", "", "", "", "", ""]
					)
				else:
					writer.writerow([contig, side, "", "No match"])
				continue

			coverage_class = classify_subject_coverage(
				best_hit,
				full_length=options.full_telomere_length,
			)

			if options.full_table:
				writer.writerow(
					[
						contig,
						side,
						best_hit.subject_id,
						coverage_class,
						1,
						query_length,
						f"{best_hit.pident:.2f}",
						best_hit.length,
						best_hit.subject_start,
						best_hit.subject_end,
						f"{best_hit.qcov_pct:.2f}",
						best_hit.qstart,
						best_hit.qend,
						best_hit.strand,
						f"{best_hit.evalue:g}",
						f"{best_hit.bitscore:.1f}",
					]
				)
			else:
				writer.writerow([contig, side, best_hit.subject_id, coverage_class])
	finally:
		if options.out:
			output_handle.close()


def scan_assembly(options: ScanOptions) -> int:
	if not options.assembly.exists():
		raise FileNotFoundError(f"Assembly FASTA not found: {options.assembly}")
	if not options.telomeres.exists():
		raise FileNotFoundError(f"Telomere FASTA not found: {options.telomeres}")

	records = list(read_fasta(options.assembly))
	if not records:
		raise ValueError(f"No sequences found in assembly FASTA: {options.assembly}")

	with tempfile.TemporaryDirectory(prefix="telotjek_") as temp_dir_name:
		temp_dir = Path(temp_dir_name)
		db_prefix = temp_dir / "telomeres_db"
		query_fasta = temp_dir / "assembly_ends.fasta"

		build_blast_db(options.telomeres, db_prefix)

		query_records: list[FastaRecord] = []
		query_meta: dict[str, tuple[str, str, int]] = {}
		for record in records:
			window = min(options.window_size, len(record.sequence))
			if window <= 0:
				continue
			left_id = f"{record.name}__left"
			right_id = f"{record.name}__right"
			query_records.append(FastaRecord(name=left_id, sequence=record.sequence[:window]))
			query_records.append(FastaRecord(name=right_id, sequence=record.sequence[-window:]))
			query_meta[left_id] = (record.name, "left", len(record.sequence))
			query_meta[right_id] = (record.name, "right", len(record.sequence))

		write_fasta(query_records, query_fasta)
		hits = blast_query(query_fasta, db_prefix, options.max_evalue)
		_write_results(options, query_meta, hits)

	return 0
