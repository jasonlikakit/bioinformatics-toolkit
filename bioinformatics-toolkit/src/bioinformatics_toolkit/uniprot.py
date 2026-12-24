"""Lightweight UniProt REST integration; HTTP is used only for this module."""

import re
import urllib.error
import urllib.request
from typing import Callable, Iterable

from .fasta import parse_fasta
from .protein import nglycosylation_positions


def fetch_protein(accession: str, timeout: float = 15.0) -> str:
    """Retrieve a single UniProtKB FASTA sequence by accession.

    Accepts a Rosalind label such as P12345_NAME; its prefix is the accession.
    Isoform suffixes (e.g. P12345-2) are retained. A live connection is required.
    """
    key = accession.strip().split("_", 1)[0].upper()
    if not re.fullmatch(r"[A-Z0-9]{1,18}(?:-\d+)?", key):
        raise ValueError(f"Invalid UniProt accession: {accession!r}")
    if timeout <= 0:
        raise ValueError("HTTP timeout must be positive")
    request = urllib.request.Request(
        f"https://rest.uniprot.org/uniprotkb/{key}.fasta",
        headers={"Accept": "text/plain", "User-Agent": "bioinformatics-toolkit/0.1.0"})
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            body = response.read().decode("utf-8")
    except (urllib.error.URLError, TimeoutError) as exc:
        raise RuntimeError(f"UniProt retrieval failed for {key}: {exc}") from exc
    records = parse_fasta(body)
    if len(records) != 1:
        raise ValueError(f"Expected one UniProt sequence for {key}")
    return records[0].sequence


def protein_motif_report(accessions: Iterable[str],
                         fetcher: Callable[[str], str] = fetch_protein) -> dict[str, list[int]]:
    """MPRT — fetch proteins and report only accessions with motif matches.

    Inject a local fetcher to test the analysis without contacting UniProt.
    """
    result = {}
    for accession in accessions:
        accession = accession.strip()
        if not accession:
            continue
        matches = nglycosylation_positions(fetcher(accession))
        if matches:
            result[accession] = matches
    return result
