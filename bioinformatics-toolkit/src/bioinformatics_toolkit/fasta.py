"""Small, strict FASTA reader and writer."""

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


@dataclass(frozen=True)
class FastaRecord:
    """Identifier, sequence, and optional description for a FASTA record."""
    id: str
    sequence: str
    description: str = ""


def parse_fasta(source: str | Iterable[str]) -> list[FastaRecord]:
    """Parse multiline FASTA, retaining record IDs and original order.

    Empty records, duplicate IDs, and sequence text preceding a header are
    rejected; blank lines and whitespace within sequences are ignored.
    """
    lines = source.splitlines() if isinstance(source, str) else source
    records: list[FastaRecord] = []
    seen: set[str] = set()
    identifier: str | None = None
    description = ""
    parts: list[str] = []

    def finish() -> None:
        if identifier is not None:
            sequence = "".join(parts).upper()
            if not sequence:
                raise ValueError(f"Empty FASTA sequence: {identifier}")
            records.append(FastaRecord(identifier, sequence, description))

    for raw in lines:
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            finish()
            header = line[1:].strip().split(maxsplit=1)
            if not header:
                raise ValueError("FASTA header lacks an identifier")
            identifier = header[0]
            if identifier in seen:
                raise ValueError(f"Duplicate FASTA identifier: {identifier}")
            seen.add(identifier)
            description = header[1] if len(header) == 2 else ""
            parts = []
        else:
            if identifier is None:
                raise ValueError("FASTA sequence precedes first header")
            parts.append("".join(line.split()))
    finish()
    if not records:
        raise ValueError("No FASTA records found")
    return records


def read_fasta(path: str | Path) -> list[FastaRecord]:
    """Read a UTF-8 FASTA file."""
    with Path(path).open(encoding="utf-8") as stream:
        return parse_fasta(stream)


def format_fasta(records: Iterable[FastaRecord], width: int = 60) -> str:
    """Format records as FASTA, wrapping each sequence at width characters."""
    if width <= 0:
        raise ValueError("FASTA line width must be positive")
    lines = []
    for record in records:
        header = record.id + (" " + record.description if record.description else "")
        lines.append(">" + header)
        lines.extend(record.sequence[i:i + width] for i in range(0, len(record.sequence), width))
    return "\n".join(lines) + ("\n" if lines else "")
