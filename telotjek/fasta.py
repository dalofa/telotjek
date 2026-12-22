from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Iterator

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


@dataclass(frozen=True)
class FastaRecord:
	name: str
	sequence: str


def read_fasta(path: Path) -> Iterator[FastaRecord]:
	with path.open() as handle:
		for record in SeqIO.parse(handle, "fasta"):
			yield FastaRecord(name=record.id, sequence=str(record.seq))


def write_fasta(records: Iterable[FastaRecord], path: Path) -> None:
	with path.open("w") as handle:
		seq_records = (
			SeqRecord(Seq(record.sequence), id=record.name, description="")
			for record in records
		)
		SeqIO.write(seq_records, handle, "fasta")
