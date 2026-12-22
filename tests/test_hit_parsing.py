import pytest

from telotjek.blast import BlastHit
from telotjek.hit_parsing import (
	classify_subject_coverage,
	is_terminal_hit,
	select_best_hit,
)


def make_hit(
	*,
	length: int = 80,
	pident: float = 95.0,
	qstart: int = 1,
	qend: int = 80,
	sstart: int = 1,
	send: int = 80,
	bitscore: float = 100.0,
	qlen: int = 100,
	slen: int = 200,
) -> BlastHit:
	return BlastHit(
		"query",
		"subject",
		pident,
		length,
		qstart,
		qend,
		sstart,
		send,
		1e-20,
		bitscore,
		qlen,
		slen,
	)


@pytest.mark.parametrize(
	("side", "qstart", "qend", "tolerance", "expected"),
	[
		("left", 13, 80, 3, True),
		("left", 14, 80, 3, False),
		("right", 21, 88, 3, True),
		("right", 20, 87, 3, False),
		("left", 20, 80, 20, True),
		("left", 21, 80, 20, False),
	],
)
def test_is_terminal_hit_boundaries(
	side: str, qstart: int, qend: int, tolerance: int, expected: bool
) -> None:
	assert is_terminal_hit(make_hit(qstart=qstart, qend=qend), side, tolerance) is expected


def test_select_best_hit_filters_thresholds_and_prefers_longer_alignment() -> None:
	hits = [
		make_hit(length=70, bitscore=120.0),
		make_hit(length=90, bitscore=110.0),
		make_hit(length=99, pident=60.0),
		make_hit(length=99, qstart=30),
	]

	selected = select_best_hit(
		hits,
		side="left",
		min_identity=70.0,
		min_query_coverage=0.0,
		min_alignment_length=50,
		end_tolerance=3,
	)

	assert selected == hits[1]


@pytest.mark.parametrize(
	("missing_bases", "expected"),
	[
		(3, "Full"),
		(16, "Truncated; missing palindrome I"),
		(43, "Truncated; missing palindrome I and II"),
		(68, "Truncated; missing palindrome I, II, and III"),
		(103, "Truncated; missing palindrome I, II, and IV"),
		(104, "No match"),
	],
)
def test_classify_subject_coverage_boundaries(missing_bases: int, expected: str) -> None:
	hit = make_hit(sstart=missing_bases + 1, send=200, slen=200)

	assert classify_subject_coverage(hit) == expected


def test_classify_subject_coverage_accounts_for_reference_length() -> None:
	hit = make_hit(sstart=1, send=100, slen=100)

	assert classify_subject_coverage(hit, full_length=116) == "Truncated; missing palindrome I"


def test_classify_subject_coverage_uses_low_coordinate_for_reverse_hits() -> None:
	hit = make_hit(sstart=4, send=1, slen=200)

	assert classify_subject_coverage(hit) == "Full"
