from telotjek import telotjek
from telotjek.blast import BlastHit, blast_query, build_blast_db
from telotjek.cli import main, parse_args
from telotjek.fasta import FastaRecord, read_fasta, write_fasta
from telotjek.hit_parsing import classify_subject_coverage, is_terminal_hit, select_best_hit


def test_legacy_module_reexports_public_helpers() -> None:
	assert telotjek.BlastHit is BlastHit
	assert telotjek.FastaRecord is FastaRecord
	assert telotjek.blast_query is blast_query
	assert telotjek.build_blast_db is build_blast_db
	assert telotjek.read_fasta is read_fasta
	assert telotjek.write_fasta is write_fasta
	assert telotjek.main is main
	assert telotjek.parse_args is parse_args
	assert telotjek.classify_subject_coverage is classify_subject_coverage
	assert telotjek.is_terminal_hit is is_terminal_hit
	assert telotjek.select_best_hit is select_best_hit
