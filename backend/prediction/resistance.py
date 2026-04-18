"""Drug resistance assessment from sequence using literature-backed amino-acid rules.

No synthetic training labels: resistance calls are derived only from observed
sequence characters at curated positions (protein sequences) or explicit
inconclusive status for nucleotide-only input.
"""

import logging
import re
from typing import Optional

from sqlalchemy.orm import Session

from backend.models import ViralSequence

logger = logging.getLogger(__name__)

# Curated protein-level markers (literature / clinical references). Positions are
# conventional gene numbering (e.g. HXB2 for HIV RT/PR); they apply only when the
# submitted sequence spans that coordinate (full-length or N-term–aligned protein).
KNOWN_RESISTANCE_MARKERS = {
    "Influenza A virus": {
        "M2": {"S31N": "amantadine", "V27A": "amantadine"},
        "NA": {"H275Y": "oseltamivir", "R292K": "zanamivir", "E119V": "oseltamivir"},
    },
    "HIV-1": {
        "RT": {"M184V": "lamivudine", "K65R": "tenofovir", "K103N": "efavirenz"},
        "PR": {"D30N": "nelfinavir", "V82A": "indinavir", "I84V": "atazanavir"},
    },
    "Hepatitis C virus": {
        "NS5A": {"Y93H": "daclatasvir", "L31M": "ledipasvir"},
        "NS3": {"D168A": "simeprevir"},
    },
}

# Map common organism strings from NCBI/UniProt to marker keys above.
_ORGANISM_CANONICAL = {
    "hiv-1": "HIV-1",
    "human immunodeficiency virus 1": "HIV-1",
    "human immunodeficiency virus type 1": "HIV-1",
    "influenza a virus": "Influenza A virus",
    "hepatitis c virus": "Hepatitis C virus",
    "hcv": "Hepatitis C virus",
}

_PROTEIN_CHARS = frozenset("ACDEFGHIKLMNPQRSTVWY*")


def _canonical_organism(organism: str) -> str:
    key = organism.strip().lower()
    return _ORGANISM_CANONICAL.get(key, organism)


def _sequence_kind(sequence: str, molecule_type: Optional[str] = None) -> str:
    """Classify sequence; prefer DB `molecule_type` when provided (authoritative)."""
    if molecule_type:
        mt = molecule_type.lower()
        if mt in ("dna", "rna", "nucleotide"):
            return "nucleotide"
        if mt == "protein":
            return "protein"

    if not sequence or not sequence.strip():
        return "empty"
    letters = [c for c in sequence.upper() if c.isalpha()]
    if not letters:
        return "empty"

    # Unambiguous DNA/RNA: only IUPAC letters that are not standard one-letter amino acids
    # for A,C,G,T,N,U — if the entire sequence uses only these, treat as nucleotide.
    nuc_only = frozenset("ACGTUN")
    if len(letters) >= 15 and all(c in nuc_only for c in letters):
        return "nucleotide"

    prot_like = sum(1 for c in letters if c in _PROTEIN_CHARS)
    ratio = prot_like / len(letters)
    if ratio >= 0.92 and len(letters) >= 15:
        return "protein"
    return "ambiguous"


def _parse_mutation(mutation: str) -> Optional[tuple[str, int, str]]:
    """Parse strings like 'H275Y' -> (H, 275, Y). Position is 1-based (clinical numbering)."""
    m = re.match(r"^([A-Z\*])(\d+)([A-Z\*])$", mutation.upper())
    if not m:
        return None
    return m.group(1), int(m.group(2)), m.group(3)


def scan_known_resistance(
    sequence: str,
    organism: str,
    gene: Optional[str] = None,
    molecule_type: Optional[str] = None,
) -> dict:
    """Compare sequence to curated resistance markers using observed residues only."""
    canon = _canonical_organism(organism)
    markers = KNOWN_RESISTANCE_MARKERS.get(canon, {})
    if gene and gene in markers:
        markers = {gene: markers[gene]}

    kind = _sequence_kind(sequence, molecule_type)
    seq = sequence.upper().replace("U", "T") if kind == "nucleotide" else sequence.upper()

    found = []
    for gene_name, muts in markers.items():
        for mutation, drug in muts.items():
            parsed = _parse_mutation(mutation)
            if not parsed:
                continue
            ref_aa, pos, alt_aa = parsed
            entry = {
                "gene": gene_name,
                "mutation": mutation,
                "drug": drug,
                "position": pos,
                "reference_aa": ref_aa,
                "alternate_aa": alt_aa,
            }

            if kind != "protein":
                entry["status"] = "skipped_non_protein"
                entry["detail"] = (
                    "Curated positions are protein-level; use molecule_type=protein, "
                    "paste a translated protein, or nucleotide records are reported as "
                    "not applicable for residue rules."
                )
                if kind == "ambiguous":
                    entry["detail"] += " Input alphabet was ambiguous between DNA and protein."
                found.append(entry)
                continue

            if pos < 1 or pos > len(seq):
                entry["status"] = "position_out_of_range"
                entry["observed_aa"] = None
                entry["detail"] = f"Sequence length {len(seq)} < position {pos}"
                found.append(entry)
                continue

            observed = seq[pos - 1]
            entry["observed_aa"] = observed
            if observed == alt_aa:
                entry["status"] = "alternate_detected"
                entry["detail"] = "Observed amino acid matches known resistance-associated allele."
            elif observed == ref_aa:
                entry["status"] = "reference_observed"
                entry["detail"] = "Observed amino acid matches wild-type / reference."
            else:
                entry["status"] = "other_variant"
                entry["detail"] = "Position varies but not the listed resistance allele."

            found.append(entry)

    return {
        "organism_query": organism,
        "organism_resolved": canon,
        "gene_filter": gene,
        "sequence_kind": kind,
        "sequence_length": len(sequence) if sequence else 0,
        "known_markers_checked": sum(len(m) for m in markers.values()),
        "markers": found,
    }


def train_resistance_model(db: Session, organism: str, limit: int = 200) -> dict:
    """Supervised resistance ML is not trained here — labels are not inferred from random data."""
    _ = db, organism, limit
    return {
        "error": "resistance_ml_training_disabled",
        "detail": (
            "This platform does not train resistance classifiers from synthetic or "
            "random labels. Use scan_known_resistance / predict_resistance for "
            "literature-based amino-acid rules on protein sequences, or import "
            "expert-curated labels (e.g. Stanford HIV DB) for your own supervised training."
        ),
    }


def predict_resistance(
    sequence: str,
    organism: str,
    molecule_type: Optional[str] = None,
) -> dict:
    """Rule-based resistance summary from real sequence content (protein) only."""
    scan = scan_known_resistance(sequence, organism, molecule_type=molecule_type)

    if scan["sequence_kind"] != "protein":
        return {
            "organism": scan["organism_resolved"],
            "sequence_kind": scan["sequence_kind"],
            "prediction": "inconclusive",
            "summary": (
                "Non-protein input: no residue-level resistance call from this endpoint. "
                "Use a translated protein with numbering compatible with curated markers, "
                "or set molecule_type on the stored record when importing."
            ),
            "markers": scan["markers"],
            "method": "literature_positions_protein_only",
        }

    statuses = [m["status"] for m in scan["markers"]]
    if any(s == "alternate_detected" for s in statuses):
        pred = "resistance_allele_observed"
        summary = "At least one curated resistance-associated amino acid was observed."
    elif all(s in ("reference_observed", "position_out_of_range") for s in statuses):
        pred = "no_listed_resistance_allele_in_range"
        summary = (
            "No alternate resistance alleles detected at in-range curated positions "
            "(reference or out-of-range for partial proteins)."
        )
    elif any(s == "other_variant" for s in statuses):
        pred = "mixed_or_other_variants"
        summary = "Some positions show variants other than the listed resistance alleles."
    else:
        pred = "no_markers_for_organism"
        summary = "No curated markers for this organism, or no checks performed."

    return {
        "organism": scan["organism_resolved"],
        "sequence_kind": "protein",
        "prediction": pred,
        "summary": summary,
        "markers": scan["markers"],
        "method": "literature_amino_acid_positions",
        "note": "Clinical decisions require validated assays and full genotype rules; this is research tooling.",
    }
