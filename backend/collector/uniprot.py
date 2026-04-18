"""UniProt protein data collector for viral proteins."""

import logging
import time
from typing import Optional

import requests
from sqlalchemy.orm import Session

from backend.config import DEFAULT_FETCH_LIMIT
from backend.models import ViralSequence, SequenceSource

logger = logging.getLogger(__name__)

UNIPROT_API = "https://rest.uniprot.org/uniprotkb"


def search_viral_proteins(
    query: str,
    max_results: int = DEFAULT_FETCH_LIMIT,
) -> list[dict]:
    """Search UniProt for viral protein entries."""
    full_query = f"(taxonomy_id:10239) AND ({query})"
    logger.info("UniProt search: %s", full_query)

    params = {
        "query": full_query,
        "format": "json",
        "size": min(max_results, 500),
        "fields": "accession,id,protein_name,organism_name,lineage,sequence,length,gene_names,ft_domain,cc_function",
    }

    results = []
    url = f"{UNIPROT_API}/search"

    while url and len(results) < max_results:
        resp = requests.get(url, params=params, timeout=30)
        resp.raise_for_status()
        data = resp.json()

        for entry in data.get("results", []):
            parsed = _parse_uniprot_entry(entry)
            if parsed:
                results.append(parsed)

        link_header = resp.headers.get("Link", "")
        url = _extract_next_link(link_header)
        params = None  # next URL has params baked in
        time.sleep(0.5)

    logger.info("Retrieved %d UniProt entries", len(results))
    return results[:max_results]


def _parse_uniprot_entry(entry: dict) -> Optional[dict]:
    try:
        accession = entry["primaryAccession"]
        protein_name = ""
        pn = entry.get("proteinDescription", {})
        rec_name = pn.get("recommendedName") or (pn.get("submissionNames") or [{}])[0]
        if rec_name:
            protein_name = rec_name.get("fullName", {}).get("value", "")

        organism = entry.get("organism", {}).get("scientificName", "Unknown")
        lineage = entry.get("organism", {}).get("lineage", [])
        family = next((t for t in lineage if t.endswith("viridae")), None)
        genus = next((t for t in lineage if t.endswith("virus")), None)

        seq_data = entry.get("sequence", {})
        sequence = seq_data.get("value", "")
        length = seq_data.get("length", len(sequence))

        genes = entry.get("genes", [])
        gene_name = genes[0].get("geneName", {}).get("value", "") if genes else ""

        domains = []
        for feat in entry.get("features", []):
            if feat.get("type") == "Domain":
                domains.append({
                    "name": feat.get("description", ""),
                    "start": feat.get("location", {}).get("start", {}).get("value"),
                    "end": feat.get("location", {}).get("end", {}).get("value"),
                })

        functions = []
        for comment in entry.get("comments", []):
            if comment.get("commentType") == "FUNCTION":
                for txt in comment.get("texts", []):
                    functions.append(txt.get("value", ""))

        return {
            "accession": accession,
            "organism": organism,
            "family": family,
            "genus": genus,
            "strain": None,
            "segment": None,
            "molecule_type": "protein",
            "sequence": sequence,
            "sequence_length": length,
            "protein_id": accession,
            "gene": gene_name,
            "product": protein_name,
            "host": None,
            "country": None,
            "collection_date": None,
            "source": SequenceSource.UNIPROT,
            "metadata_json": {
                "domains": domains,
                "functions": functions,
                "lineage": lineage,
            },
        }
    except Exception as e:
        logger.warning("Failed to parse UniProt entry: %s", e)
        return None


def _extract_next_link(header: str) -> Optional[str]:
    for part in header.split(","):
        if 'rel="next"' in part:
            return part.split(";")[0].strip().strip("<>")
    return None


def collect_and_store(
    db: Session,
    query: str,
    max_results: int = DEFAULT_FETCH_LIMIT,
) -> dict:
    """Search UniProt and store results."""
    records = search_viral_proteins(query, max_results)
    stored, skipped = 0, 0

    for rec in records:
        existing = db.query(ViralSequence).filter_by(accession=rec["accession"]).first()
        if existing:
            skipped += 1
            continue
        db.add(ViralSequence(**rec))
        stored += 1

    db.commit()
    return {"searched": query, "source": "uniprot", "found": len(records), "stored": stored, "skipped": skipped}
