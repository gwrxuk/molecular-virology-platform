"""ML-based mutation hotspot prediction and evolutionary forecasting."""

import logging
import pickle
from pathlib import Path
from typing import Optional

import numpy as np
from sklearn.ensemble import RandomForestClassifier, GradientBoostingRegressor
from sklearn.model_selection import cross_val_score
from sklearn.preprocessing import StandardScaler
from sqlalchemy.orm import Session

from backend.config import MODEL_DIR
from backend.models import ViralSequence, PredictionResult, PredictionType

logger = logging.getLogger(__name__)

HOTSPOT_MODEL_PATH = MODEL_DIR / "mutation_hotspot_rf.pkl"
EVOLUTION_MODEL_PATH = MODEL_DIR / "evolution_trajectory_gb.pkl"


def _extract_site_features(sequence: str, position: int, window: int = 10) -> list[float]:
    """Extract features for a genomic position to predict mutation likelihood."""
    seq = sequence.upper()
    n = len(seq)
    idx = position - 1

    start = max(0, idx - window)
    end = min(n, idx + window + 1)
    region = seq[start:end]

    base_map = {"A": 0, "T": 1, "G": 2, "C": 3, "U": 1, "N": 4}
    center_base = base_map.get(seq[idx], 4) if idx < n else 4

    gc_count = sum(1 for b in region if b in "GC")
    gc_frac = gc_count / len(region) if region else 0

    purine_count = sum(1 for b in region if b in "AG")
    purine_frac = purine_count / len(region) if region else 0

    homopolymer = 1
    if idx < n:
        for i in range(idx + 1, min(idx + 10, n)):
            if seq[i] == seq[idx]:
                homopolymer += 1
            else:
                break

    dinuc_freq = {}
    for i in range(len(region) - 1):
        di = region[i : i + 2]
        dinuc_freq[di] = dinuc_freq.get(di, 0) + 1
    cpg = dinuc_freq.get("CG", 0) / max(len(region) - 1, 1)

    rel_position = position / n if n else 0

    entropy = 0
    counts = [region.count(b) for b in "ATGC"]
    total = sum(counts)
    if total > 0:
        for c in counts:
            if c > 0:
                p = c / total
                entropy -= p * np.log2(p)

    return [
        center_base,
        gc_frac,
        purine_frac,
        homopolymer,
        cpg,
        rel_position,
        entropy,
        len(region),
    ]


def train_hotspot_model(db: Session, organism: str, limit: int = 200) -> dict:
    """Train a Random Forest to predict mutation-prone sites."""
    sequences = (
        db.query(ViralSequence)
        .filter(ViralSequence.organism.ilike(f"%{organism}%"))
        .order_by(ViralSequence.collection_date.asc())
        .limit(limit)
        .all()
    )
    if len(sequences) < 10:
        return {"error": "Need >= 10 sequences to train", "count": len(sequences)}

    ref = sequences[0]
    ref_seq = ref.sequence.upper()
    n = len(ref_seq)

    mutation_counts = np.zeros(n)
    for seq in sequences[1:]:
        qry = seq.sequence.upper()
        for i in range(min(n, len(qry))):
            if ref_seq[i] != qry[i] and ref_seq[i] != "N" and qry[i] != "N":
                mutation_counts[i] += 1

    threshold = np.percentile(mutation_counts[mutation_counts > 0], 75) if mutation_counts.any() else 1
    labels = (mutation_counts >= threshold).astype(int)

    sample_positions = list(range(0, n, max(1, n // 2000)))
    X = np.array([_extract_site_features(ref_seq, p + 1) for p in sample_positions])
    y = np.array([labels[p] for p in sample_positions])

    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(X)

    model = RandomForestClassifier(n_estimators=100, max_depth=10, random_state=42, n_jobs=-1)
    scores = cross_val_score(model, X_scaled, y, cv=min(5, len(y) // 10 or 2), scoring="f1")
    model.fit(X_scaled, y)

    model_bundle = {"model": model, "scaler": scaler, "organism": organism, "ref_accession": ref.accession}
    with open(HOTSPOT_MODEL_PATH, "wb") as f:
        pickle.dump(model_bundle, f)

    feature_names = ["center_base", "gc_frac", "purine_frac", "homopolymer", "cpg", "rel_position", "entropy", "window_size"]
    importances = dict(zip(feature_names, [round(float(v), 4) for v in model.feature_importances_]))

    return {
        "organism": organism,
        "reference": ref.accession,
        "sequences_used": len(sequences),
        "sites_sampled": len(sample_positions),
        "hotspot_threshold": float(threshold),
        "positive_rate": round(float(y.mean()), 4),
        "cv_f1_scores": [round(float(s), 4) for s in scores],
        "mean_f1": round(float(scores.mean()), 4),
        "feature_importances": importances,
        "model_path": str(HOTSPOT_MODEL_PATH),
    }


def predict_hotspots(sequence: str, top_n: int = 20) -> dict:
    """Predict mutation hotspot positions for a given sequence."""
    if not HOTSPOT_MODEL_PATH.exists():
        return {"error": "Model not trained yet. Run training first."}

    with open(HOTSPOT_MODEL_PATH, "rb") as f:
        bundle = pickle.load(f)

    model = bundle["model"]
    scaler = bundle["scaler"]
    seq = sequence.upper()
    n = len(seq)

    positions = list(range(0, n, max(1, n // 1000)))
    X = np.array([_extract_site_features(seq, p + 1) for p in positions])
    X_scaled = scaler.transform(X)

    probas = model.predict_proba(X_scaled)
    hotspot_probs = probas[:, 1] if probas.shape[1] > 1 else probas[:, 0]

    scored = sorted(zip(positions, hotspot_probs), key=lambda x: -x[1])[:top_n]

    return {
        "organism": bundle.get("organism", "unknown"),
        "sequence_length": n,
        "positions_scored": len(positions),
        "top_hotspots": [
            {"position": int(p + 1), "probability": round(float(prob), 4), "base": seq[p]}
            for p, prob in scored
        ],
        "mean_hotspot_probability": round(float(hotspot_probs.mean()), 4),
    }


def predict_evolution_trajectory(
    db: Session,
    organism: str,
    n_future_steps: int = 5,
    limit: int = 100,
) -> dict:
    """Predict future mutation accumulation rate using time-series regression."""
    sequences = (
        db.query(ViralSequence)
        .filter(ViralSequence.organism.ilike(f"%{organism}%"))
        .filter(ViralSequence.collection_date.isnot(None))
        .order_by(ViralSequence.collection_date.asc())
        .limit(limit)
        .all()
    )
    if len(sequences) < 5:
        return {"error": "Need >= 5 dated sequences"}

    ref = sequences[0]
    ref_seq = ref.sequence.upper()

    time_points = []
    mutation_counts = []
    for seq in sequences[1:]:
        if not seq.collection_date or not ref.collection_date:
            continue
        days = (seq.collection_date - ref.collection_date).days
        if days <= 0:
            continue
        n_mut = sum(
            1 for a, b in zip(ref_seq, seq.sequence.upper())
            if a != b and a != "N" and b != "N"
        )
        time_points.append(days)
        mutation_counts.append(n_mut)

    if len(time_points) < 3:
        return {"error": "Insufficient temporal data"}

    X = np.array(time_points).reshape(-1, 1)
    y = np.array(mutation_counts)

    model = GradientBoostingRegressor(n_estimators=50, max_depth=3, random_state=42)
    model.fit(X, y)
    train_score = round(float(model.score(X, y)), 4)

    last_day = max(time_points)
    step = (last_day // len(time_points)) or 30
    future_days = [last_day + step * (i + 1) for i in range(n_future_steps)]
    X_future = np.array(future_days).reshape(-1, 1)
    predicted = model.predict(X_future)

    rate = np.polyfit(time_points, mutation_counts, 1)[0]

    return {
        "organism": organism,
        "reference": ref.accession,
        "data_points": len(time_points),
        "observed": [{"days": int(d), "mutations": int(m)} for d, m in zip(time_points, mutation_counts)],
        "predictions": [{"days": int(d), "predicted_mutations": round(float(p), 1)} for d, p in zip(future_days, predicted)],
        "mutation_rate_per_day": round(float(rate), 4),
        "train_r2": train_score,
    }
