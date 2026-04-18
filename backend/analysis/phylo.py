"""Phylogenetic analysis: distance matrices and tree construction."""

import logging
from collections import defaultdict
from typing import Optional

import numpy as np
from sqlalchemy.orm import Session

from backend.models import ViralSequence

logger = logging.getLogger(__name__)


def compute_distance_matrix(sequences: list[dict]) -> dict:
    """Compute pairwise Hamming distance matrix for aligned sequences."""
    n = len(sequences)
    if n < 2:
        return {"error": "Need >= 2 sequences"}

    min_len = min(len(s["sequence"]) for s in sequences)
    matrix = np.zeros((n, n))

    for i in range(n):
        for j in range(i + 1, n):
            s1 = sequences[i]["sequence"][:min_len].upper()
            s2 = sequences[j]["sequence"][:min_len].upper()
            mismatches = sum(1 for a, b in zip(s1, s2) if a != b and a != "N" and b != "N")
            valid = sum(1 for a, b in zip(s1, s2) if a != "N" and b != "N")
            dist = mismatches / valid if valid > 0 else 0
            matrix[i][j] = dist
            matrix[j][i] = dist

    labels = [s.get("accession", f"seq_{i}") for i, s in enumerate(sequences)]

    return {
        "labels": labels,
        "matrix": [[round(float(v), 6) for v in row] for row in matrix],
        "comparison_length": min_len,
        "num_sequences": n,
    }


def neighbor_joining(distance_data: dict) -> dict:
    """Build a neighbor-joining tree from a distance matrix (simplified)."""
    labels = list(distance_data["labels"])
    D = np.array(distance_data["matrix"], dtype=float)
    n = len(labels)

    if n < 3:
        return {"newick": f"({labels[0]}:{D[0][1]/2},{labels[1]}:{D[0][1]/2});", "nodes": labels}

    nodes = list(range(n))
    node_names = {i: labels[i] for i in range(n)}
    tree_edges = []
    next_node = n

    while len(nodes) > 2:
        size = len(nodes)
        r = np.array([sum(D[i][j] for j in nodes if j != i) for i in nodes])

        best_pair = None
        best_q = float("inf")
        for idx_i in range(size):
            for idx_j in range(idx_i + 1, size):
                i, j = nodes[idx_i], nodes[idx_j]
                q = (size - 2) * D[i][j] - r[idx_i] - r[idx_j]
                if q < best_q:
                    best_q = q
                    best_pair = (idx_i, idx_j, i, j)

        idx_i, idx_j, i, j = best_pair
        dist_ij = D[i][j]
        branch_i = dist_ij / 2 + (r[idx_i] - r[idx_j]) / (2 * (size - 2)) if size > 2 else dist_ij / 2
        branch_j = dist_ij - branch_i
        branch_i = max(0, branch_i)
        branch_j = max(0, branch_j)

        u = next_node
        next_node += 1
        node_names[u] = f"node_{u}"

        tree_edges.append({"from": node_names[u], "to": node_names[i], "distance": round(branch_i, 6)})
        tree_edges.append({"from": node_names[u], "to": node_names[j], "distance": round(branch_j, 6)})

        new_row = np.zeros(next_node)
        for idx_k, k in enumerate(nodes):
            if k != i and k != j:
                new_dist = (D[i][k] + D[j][k] - D[i][j]) / 2
                new_row[k] = max(0, new_dist)

        old_size = D.shape[0]
        if u >= old_size:
            new_D = np.zeros((u + 1, u + 1))
            new_D[:old_size, :old_size] = D
            D = new_D

        for k in nodes:
            D[u][k] = new_row[k]
            D[k][u] = new_row[k]

        nodes = [k for k in nodes if k != i and k != j] + [u]

    if len(nodes) == 2:
        i, j = nodes
        tree_edges.append({
            "from": node_names[i],
            "to": node_names[j],
            "distance": round(float(D[i][j]), 6),
        })

    return {
        "edges": tree_edges,
        "num_leaves": n,
        "num_internal_nodes": next_node - n,
        "labels": labels,
    }


def build_tree_from_db(
    db: Session,
    organism: Optional[str] = None,
    family: Optional[str] = None,
    limit: int = 50,
) -> dict:
    """Fetch sequences from DB and build phylogenetic tree."""
    query = db.query(ViralSequence)
    if organism:
        query = query.filter(ViralSequence.organism.ilike(f"%{organism}%"))
    if family:
        query = query.filter(ViralSequence.family == family)

    sequences = query.order_by(ViralSequence.collection_date.asc()).limit(limit).all()
    if len(sequences) < 3:
        return {"error": "Need >= 3 sequences for tree building", "count": len(sequences)}

    seq_dicts = [{"accession": s.accession, "sequence": s.sequence} for s in sequences]
    dist = compute_distance_matrix(seq_dicts)
    tree = neighbor_joining(dist)
    tree["distance_matrix"] = dist
    return tree
