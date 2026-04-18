"""NCBI GenBank / Entrez data collector for viral sequences."""

import logging
import time
from datetime import datetime, timezone
from typing import Optional
from xml.etree import ElementTree

from Bio import Entrez, SeqIO
from sqlalchemy.orm import Session

from backend.config import NCBI_EMAIL, NCBI_API_KEY, DEFAULT_FETCH_LIMIT
from backend.models import ViralSequence, SequenceSource

logger = logging.getLogger(__name__)

Entrez.email = NCBI_EMAIL
if NCBI_API_KEY:
    Entrez.api_key = NCBI_API_KEY

if NCBI_EMAIL and "example.com" in NCBI_EMAIL.lower():
    logger.warning(
        "NCBI_EMAIL looks like a placeholder (example.com). NCBI Entrez guidelines "
        "require a real contact address — set NCBI_EMAIL before production use."
    )


def search_viral_sequences(
    query: str,
    max_results: int = DEFAULT_FETCH_LIMIT,
    database: str = "nucleotide",
) -> list[str]:
    """Search NCBI for viral sequence accession IDs."""
    full_query = f"({query}) AND Viruses[Organism]"
    logger.info("NCBI search: %s (limit=%d)", full_query, max_results)

    handle = Entrez.esearch(db=database, term=full_query, retmax=max_results, usehistory="y")
    record = Entrez.read(handle)
    handle.close()

    ids = record.get("IdList", [])
    logger.info("Found %d sequence IDs", len(ids))
    return ids


def fetch_sequences(
    id_list: list[str],
    database: str = "nucleotide",
    batch_size: int = 50,
) -> list[dict]:
    """Fetch full sequence records from NCBI in batches."""
    results = []
    for start in range(0, len(id_list), batch_size):
        batch = id_list[start : start + batch_size]
        logger.info("Fetching batch %d-%d of %d", start, start + len(batch), len(id_list))

        handle = Entrez.efetch(db=database, id=",".join(batch), rettype="gb", retmode="text")
        for record in SeqIO.parse(handle, "genbank"):
            parsed = _parse_genbank_record(record)
            if parsed:
                results.append(parsed)
        handle.close()
        time.sleep(0.4)  # respect NCBI rate limits

    logger.info("Parsed %d records", len(results))
    return results


def _parse_genbank_record(record) -> Optional[dict]:
    """Extract structured fields from a BioPython SeqRecord."""
    try:
        annotations = record.annotations
        features = record.features

        organism = annotations.get("organism", "Unknown")
        taxonomy = annotations.get("taxonomy", [])
        family = next((t for t in taxonomy if t.endswith("viridae")), None)
        genus = next((t for t in taxonomy if t.endswith("virus")), None)

        source_feature = next((f for f in features if f.type == "source"), None)
        host, country, collection_date, strain, segment = None, None, None, None, None
        if source_feature:
            q = source_feature.qualifiers
            host = q.get("host", [None])[0]
            country = q.get("country", [None])[0]
            strain = q.get("strain", [None])[0]
            segment = q.get("segment", [None])[0]
            raw_date = q.get("collection_date", [None])[0]
            if raw_date:
                collection_date = _parse_date(raw_date)

        cds = next((f for f in features if f.type == "CDS"), None)
        gene, product, protein_id = None, None, None
        if cds:
            q = cds.qualifiers
            gene = q.get("gene", [None])[0]
            product = q.get("product", [None])[0]
            protein_id = q.get("protein_id", [None])[0]

        mol_type = annotations.get("molecule_type", "")

        return {
            "accession": record.id,
            "organism": organism,
            "family": family,
            "genus": genus,
            "strain": strain,
            "segment": segment,
            "molecule_type": mol_type,
            "sequence": str(record.seq),
            "sequence_length": len(record.seq),
            "protein_id": protein_id,
            "gene": gene,
            "product": product,
            "host": host,
            "country": country,
            "collection_date": collection_date,
            "source": SequenceSource.NCBI,
            "metadata_json": {
                "description": record.description,
                "taxonomy": taxonomy,
                "references": [
                    {"title": r.title, "authors": r.authors, "journal": r.journal}
                    for r in annotations.get("references", [])[:3]
                ],
            },
        }
    except Exception as e:
        logger.warning("Failed to parse record %s: %s", getattr(record, "id", "?"), e)
        return None


def _parse_date(raw: str) -> Optional[datetime]:
    for fmt in ("%d-%b-%Y", "%b-%Y", "%Y-%m-%d", "%Y"):
        try:
            return datetime.strptime(raw, fmt).replace(tzinfo=timezone.utc)
        except ValueError:
            continue
    return None


def collect_and_store(
    db: Session,
    query: str,
    max_results: int = DEFAULT_FETCH_LIMIT,
) -> dict:
    """End-to-end: search NCBI, fetch records, upsert into DB."""
    ids = search_viral_sequences(query, max_results)
    if not ids:
        return {"searched": query, "found": 0, "stored": 0, "skipped": 0}

    records = fetch_sequences(ids)
    stored, skipped = 0, 0

    for rec in records:
        existing = db.query(ViralSequence).filter_by(accession=rec["accession"]).first()
        if existing:
            skipped += 1
            continue
        db.add(ViralSequence(**rec))
        stored += 1

    db.commit()
    logger.info("Stored %d, skipped %d duplicates", stored, skipped)
    return {"searched": query, "found": len(ids), "stored": stored, "skipped": skipped}


def collect_by_family(
    db: Session,
    family: str,
    max_results: int = DEFAULT_FETCH_LIMIT,
) -> dict:
    """Collect sequences for a specific virus family."""
    return collect_and_store(db, f"{family}[Organism]", max_results)
