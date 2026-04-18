"""Core sequence analysis: GC content, codon usage, k-mer frequencies, alignment."""

import logging
from collections import Counter
from typing import Optional

from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction
from Bio import pairwise2
import numpy as np

logger = logging.getLogger(__name__)

CODON_TABLE = {
    "UUU": "Phe", "UUC": "Phe", "UUA": "Leu", "UUG": "Leu",
    "CUU": "Leu", "CUC": "Leu", "CUA": "Leu", "CUG": "Leu",
    "AUU": "Ile", "AUC": "Ile", "AUA": "Ile", "AUG": "Met",
    "GUU": "Val", "GUC": "Val", "GUA": "Val", "GUG": "Val",
    "UCU": "Ser", "UCC": "Ser", "UCA": "Ser", "UCG": "Ser",
    "CCU": "Pro", "CCC": "Pro", "CCA": "Pro", "CCG": "Pro",
    "ACU": "Thr", "ACC": "Thr", "ACA": "Thr", "ACG": "Thr",
    "GCU": "Ala", "GCC": "Ala", "GCA": "Ala", "GCG": "Ala",
    "UAU": "Tyr", "UAC": "Tyr", "UAA": "Stop", "UAG": "Stop",
    "CAU": "His", "CAC": "His", "CAA": "Gln", "CAG": "Gln",
    "AAU": "Asn", "AAC": "Asn", "AAA": "Lys", "AAG": "Lys",
    "GAU": "Asp", "GAC": "Asp", "GAA": "Glu", "GAG": "Glu",
    "UGU": "Cys", "UGC": "Cys", "UGA": "Stop", "UGG": "Trp",
    "CGU": "Arg", "CGC": "Arg", "CGA": "Arg", "CGG": "Arg",
    "AGU": "Ser", "AGC": "Ser", "AGA": "Arg", "AGG": "Arg",
    "GGU": "Gly", "GGC": "Gly", "GGA": "Gly", "GGG": "Gly",
}


def compute_gc_content(sequence: str) -> dict:
    """Compute GC content and per-window GC profile."""
    seq = sequence.upper().replace("U", "T")
    overall_gc = gc_fraction(Seq(seq))

    window_size = max(100, len(seq) // 50)
    gc_profile = []
    for i in range(0, len(seq) - window_size + 1, window_size // 2):
        window = seq[i : i + window_size]
        gc = gc_fraction(Seq(window))
        gc_profile.append({"position": i, "gc_fraction": round(gc, 4)})

    base_counts = Counter(seq)
    composition = {base: count for base, count in sorted(base_counts.items()) if base in "ATGCN"}

    return {
        "gc_content": round(overall_gc, 4),
        "length": len(seq),
        "base_composition": composition,
        "gc_profile": gc_profile,
        "at_content": round(1 - overall_gc, 4),
    }


def compute_codon_usage(sequence: str) -> dict:
    """Compute codon usage bias (RSCU) for a coding sequence."""
    rna = sequence.upper().replace("T", "U")
    codons = [rna[i : i + 3] for i in range(0, len(rna) - 2, 3)]
    codons = [c for c in codons if len(c) == 3 and all(b in "AUGC" for b in c)]

    codon_counts = Counter(codons)
    total_codons = sum(codon_counts.values())

    aa_groups: dict[str, list[str]] = {}
    for codon, aa in CODON_TABLE.items():
        aa_groups.setdefault(aa, []).append(codon)

    rscu = {}
    for aa, synonymous in aa_groups.items():
        observed = {c: codon_counts.get(c, 0) for c in synonymous}
        total = sum(observed.values())
        n = len(synonymous)
        for c in synonymous:
            expected = total / n if n > 0 else 0
            rscu[c] = round(observed[c] / expected, 3) if expected > 0 else 0.0

    top_codons = sorted(codon_counts.items(), key=lambda x: -x[1])[:20]

    return {
        "total_codons": total_codons,
        "unique_codons": len(codon_counts),
        "rscu": rscu,
        "codon_counts": dict(codon_counts),
        "top_codons": [{"codon": c, "count": n, "amino_acid": CODON_TABLE.get(c, "?")} for c, n in top_codons],
    }


def compute_kmer_frequencies(sequence: str, k: int = 4) -> dict:
    """Compute k-mer frequency spectrum."""
    seq = sequence.upper()
    kmers = [seq[i : i + k] for i in range(len(seq) - k + 1)]
    counts = Counter(kmers)
    total = len(kmers)
    freq = {kmer: round(count / total, 6) for kmer, count in counts.most_common(50)}

    return {
        "k": k,
        "total_kmers": total,
        "unique_kmers": len(counts),
        "top_kmers": freq,
        "complexity": round(len(counts) / (4**k), 4),
    }


def pairwise_alignment(seq1: str, seq2: str, method: str = "global") -> dict:
    """Perform pairwise sequence alignment."""
    s1 = seq1.upper()[:5000]
    s2 = seq2.upper()[:5000]

    if method == "local":
        alignments = pairwise2.align.localms(s1, s2, 2, -1, -0.5, -0.1, one_alignment_only=True)
    else:
        alignments = pairwise2.align.globalms(s1, s2, 2, -1, -0.5, -0.1, one_alignment_only=True)

    if not alignments:
        return {"error": "No alignment found"}

    aln = alignments[0]
    aligned1, aligned2 = aln.seqA, aln.seqB
    score = aln.score

    matches = sum(1 for a, b in zip(aligned1, aligned2) if a == b and a != "-")
    gaps = sum(1 for a, b in zip(aligned1, aligned2) if a == "-" or b == "-")
    mismatches = len(aligned1) - matches - gaps
    identity = round(matches / len(aligned1), 4) if aligned1 else 0

    display_len = 200
    return {
        "method": method,
        "score": round(score, 2),
        "identity": identity,
        "matches": matches,
        "mismatches": mismatches,
        "gaps": gaps,
        "alignment_length": len(aligned1),
        "aligned_seq1": aligned1[:display_len],
        "aligned_seq2": aligned2[:display_len],
    }


def sequence_complexity(sequence: str) -> dict:
    """Compute linguistic complexity and low-complexity region detection."""
    seq = sequence.upper()
    n = len(seq)

    observed_2mers = len(set(seq[i : i + 2] for i in range(n - 1)))
    max_2mers = min(n - 1, 16)
    lc = round(observed_2mers / max_2mers, 4) if max_2mers > 0 else 0

    window = 50
    low_complexity_regions = []
    for i in range(0, n - window, window // 2):
        w = seq[i : i + window]
        unique = len(set(w))
        if unique <= 2:
            low_complexity_regions.append({"start": i, "end": i + window, "unique_bases": unique})

    return {
        "linguistic_complexity": lc,
        "low_complexity_regions": low_complexity_regions,
        "low_complexity_fraction": round(len(low_complexity_regions) * window / n, 4) if n else 0,
    }
