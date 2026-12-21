from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class BlastHit:
	query_id: str
	subject_id: str
	pident: float
	length: int
	qstart: int
	qend: int
	sstart: int
	send: int
	evalue: float
	bitscore: float
	qlen: int
	slen: int

	@property
	def qcov_pct(self) -> float:
		return 100.0 * self.length / self.qlen if self.qlen else 0.0

	@property
	def strand(self) -> str:
		return "+" if self.send >= self.sstart else "-"

	@property
	def subject_start(self) -> int:
		return min(self.sstart, self.send)

	@property
	def subject_end(self) -> int:
		return max(self.sstart, self.send)

	def subject_covers_start(self, length: int) -> bool:
		return self.subject_start <= 1 and self.subject_end >= length


def build_blast_db(telomere_fasta: Path, db_prefix: Path) -> None:
	command = [
		"makeblastdb",
		"-in",
		str(telomere_fasta),
		"-dbtype",
		"nucl",
		"-parse_seqids",
		"-out",
		str(db_prefix),
	]
	subprocess.run(command, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)


def blast_query(query_fasta: Path, db_prefix: Path, max_evalue: float) -> list[BlastHit]:
	outfmt = "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen"
	command = [
		"blastn",
		"-task",
		"blastn-short",
		"-query",
		str(query_fasta),
		"-db",
		str(db_prefix),
		"-dust",
		"no",
		"-soft_masking",
		"false",
		"-evalue",
		str(max_evalue),
		"-outfmt",
		outfmt,
	]
	result = subprocess.run(command, check=True, text=True, capture_output=True)
	hits: list[BlastHit] = []
	for line in result.stdout.splitlines():
		if not line.strip():
			continue
		fields = line.split("\t")
		hits.append(
			BlastHit(
				query_id=fields[0],
				subject_id=fields[1],
				pident=float(fields[2]),
				length=int(fields[3]),
				qstart=int(fields[4]),
				qend=int(fields[5]),
				sstart=int(fields[6]),
				send=int(fields[7]),
				evalue=float(fields[8]),
				bitscore=float(fields[9]),
				qlen=int(fields[10]),
				slen=int(fields[11]),
			)
		)
	return hits
