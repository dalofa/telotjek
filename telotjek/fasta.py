from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Iterator


@dataclass(frozen=True)
class FastaRecord:
	name: str
	sequence: str


def read_fasta(path: Path) -> Iterator[FastaRecord]:
	name = None
	chunks: list[str] = []
	with path.open() as handle:
		for raw_line in handle:
			line = raw_line.strip()
			if not line:
				continue
			if line.startswith(">"):
				if name is not None:
					yield FastaRecord(name=name, sequence="".join(chunks))
				name = line[1:].split(None, 1)[0]
				chunks = []
			else:
				chunks.append(line)
	if name is not None:
		yield FastaRecord(name=name, sequence="".join(chunks))


def write_fasta(records: Iterable[FastaRecord], path: Path) -> None:
	with path.open("w") as handle:
		for record in records:
			handle.write(f">{record.name}\n")
			sequence = record.sequence
			for offset in range(0, len(sequence), 60):
				handle.write(sequence[offset : offset + 60] + "\n")
