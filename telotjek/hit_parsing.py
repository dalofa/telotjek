from __future__ import annotations

from typing import Iterable

from .blast import BlastHit


def is_terminal_hit(hit: BlastHit, side: str, end_tolerance: int) -> bool:
	effective_tolerance = max(end_tolerance, 13)
	if side == "left":
		return hit.qstart <= effective_tolerance
	return hit.qend >= hit.qlen - effective_tolerance + 1


def select_best_hit(
	hits: Iterable[BlastHit],
	side: str,
	min_identity: float,
	min_query_coverage: float,
	min_alignment_length: int,
	end_tolerance: int,
) -> BlastHit | None:
	filtered = [
		hit
		for hit in hits
		if hit.pident >= min_identity
		and hit.qcov_pct >= min_query_coverage
		and hit.length >= min_alignment_length
		and is_terminal_hit(hit, side, end_tolerance)
	]
	if not filtered:
		return None
	filtered.sort(key=lambda hit: (hit.length, hit.bitscore, hit.pident), reverse=True)
	return filtered[0]


def classify_subject_coverage(hit: BlastHit, full_length: int | None = None) -> str:
	if full_length is None:
		full_length = hit.slen
	tolerance = 3
	missing_from_alignment_start = max(0, hit.subject_start - 1)
	missing_from_reference_start = max(0, full_length - hit.slen)
	missing_from_start = max(missing_from_alignment_start, missing_from_reference_start)

	if missing_from_start <= tolerance:
		return "Full"
	if missing_from_start <= 13 + tolerance:
		return "Truncated; missing palindrome I"
	if missing_from_start <= 40 + tolerance:
		return "Truncated; missing palindrome I and II"
	if missing_from_start <= 65 + tolerance:
		return "Truncated; missing palindrome I, II, and III"
	if missing_from_start <= 100 + tolerance:
		return "Truncated; missing palindrome I, II, and IV"
	return "No match"
