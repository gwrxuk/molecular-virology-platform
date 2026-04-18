"""Mutation detection and analysis across viral sequences."""

import logging
from collections import Counter, defaultdict
from typing import Optional

import numpy as np
from sqlalchemy.orm import Session

from backend.models import ViralSequence, MutationRecord

logger = logging.getLogger(__name__)


def detect_mutations(reference: str, query: str) -> list[dict]:
    """Detect point mutations between a reference and query sequence."""
    ref = reference.upper()
    qry = query.upper()
    min_len = min(len(ref), len(qry))

    mutations = []
    for i in range(min_len):
        if ref[i] != qry[i] and ref[i] != "N" and qry[i] != "N":
            mutations.append({
                "position": i + 1,
                "reference_base": ref[i],
                "alternate_base": qry[i],
                "mutation_type": "substitution",
            })

    if len(ref) != len(qry):
        diff = len(qry) - len(ref)
        if diff > 0:
            mutations.append({
                "position": min_len + 1,
                "reference_base": "-",
                "alternate_base": f"+{diff}bp",
                "mutation_type": "insertion",
            })
        else:
            mutations.append({
                "position": min_len + 1,
                "reference_base": f"{-diff}bp",
                "alternate_base": "-",
                "mutation_type": "deletion",
            })

    return mutations


def classify_mutation(ref_codon: str, alt_codon: str) -> str:
    """Classify a codon-level mutation as synonymous or nonsynonymous."""
    from backend.analysis.sequence import CODON_TABLE
    ref_rna = ref_codon.upper().replace("T", "U")
    alt_rna = alt_codon.upper().replace("T", "U")
    ref_aa = CODON_TABLE.get(ref_rna, "?")
    alt_aa = CODON_TABLE.get(alt_rna, "?")

    if ref_aa == alt_aa:
        return "synonymous"
    if alt_aa == "Stop":
        return "nonsense"
    if ref_aa == "Stop":
        return "readthrough"
    return "nonsynonymous"


def scan_mutations_in_group(
    db: Session,
    organism: Optional[str] = None,
    family: Optional[str] = None,
    reference_accession: Optional[str] = None,
    limit: int = 200,
) -> dict:
    """Scan mutations across a group of sequences against a reference."""
    query = db.query(ViralSequence)
    if organism:
        query = query.filter(ViralSequence.organism.ilike(f"%{organism}%"))
    if family:
        query = query.filter(ViralSequence.family == family)

    sequences = query.order_by(ViralSequence.collection_date.asc()).limit(limit).all()
    if len(sequences) < 2:
        return {"error": "Need at least 2 sequences for mutation scanning", "count": len(sequences)}

    if reference_accession:
        ref_seq = db.query(ViralSequence).filter_by(accession=reference_accession).first()
        if not ref_seq:
            return {"error": f"Reference {reference_accession} not found"}
    else:
        ref_seq = sequences[0]

    all_mutations = []
    position_counts: dict[int, Counter] = defaultdict(Counter)
    transition_count, transversion_count = 0, 0

    transitions = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C"),
                   ("A", "G"), ("G", "A"), ("C", "U"), ("U", "C")}

    for seq in sequences:
        if seq.id == ref_seq.id:
            continue
        muts = detect_mutations(ref_seq.sequence, seq.sequence)
        for m in muts:
            m["query_accession"] = seq.accession
            all_mutations.append(m)
            if m["mutation_type"] == "substitution":
                position_counts[m["position"]][m["alternate_base"]] += 1
                pair = (m["reference_base"], m["alternate_base"])
                if pair in transitions:
                    transition_count += 1
                else:
                    transversion_count += 1

    hotspots = sorted(
        [
            {
                "position": pos,
                "total_mutations": sum(counts.values()),
                "variants": dict(counts),
            }
            for pos, counts in position_counts.items()
        ],
        key=lambda x: -x["total_mutations"],
    )[:30]

    total_subs = transition_count + transversion_count
    ti_tv_ratio = round(transition_count / transversion_count, 3) if transversion_count > 0 else None

    return {
        "reference": ref_seq.accession,
        "sequences_compared": len(sequences) - 1,
        "total_mutations_found": len(all_mutations),
        "mutation_hotspots": hotspots,
        "transition_transversion_ratio": ti_tv_ratio,
        "transitions": transition_count,
        "transversions": transversion_count,
        "mutation_rate_per_site": round(len(all_mutations) / (ref_seq.sequence_length * (len(sequences) - 1)), 6)
        if ref_seq.sequence_length
        else None,
    }


def mutation_frequency_over_time(
    db: Session,
    organism: str,
    positions: list[int],
) -> dict:
    """Track mutation frequency at specific positions over collection dates."""
    sequences = (
        db.query(ViralSequence)
        .filter(ViralSequence.organism.ilike(f"%{organism}%"))
        .filter(ViralSequence.collection_date.isnot(None))
        .order_by(ViralSequence.collection_date)
        .all()
    )
    if len(sequences) < 2:
        return {"error": "Insufficient dated sequences"}

    ref = sequences[0]
    timeline: dict[int, list] = {p: [] for p in positions}

    for seq in sequences[1:]:
        if not seq.collection_date:
            continue
        for pos in positions:
            idx = pos - 1
            if idx < len(seq.sequence) and idx < len(ref.sequence):
                mutated = seq.sequence[idx] != ref.sequence[idx]
                timeline[pos].append({
                    "date": seq.collection_date.isoformat(),
                    "accession": seq.accession,
                    "mutated": mutated,
                    "base": seq.sequence[idx],
                })

    return {
        "reference": ref.accession,
        "organism": organism,
        "positions_tracked": positions,
        "timeline": timeline,
    }
