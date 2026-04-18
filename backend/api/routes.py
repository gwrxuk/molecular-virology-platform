"""FastAPI route definitions for all endpoints."""

import logging
from typing import Optional

from fastapi import APIRouter, Depends, HTTPException, Query
from sqlalchemy.orm import Session
from sqlalchemy import func

from backend.database import get_db
from backend.models import ViralSequence, AnalysisResult, PredictionResult, AnalysisType, PredictionType
from backend.api.schemas import (
    CollectRequest, CollectByFamilyRequest, SequenceResponse, SequenceDetail,
    GCAnalysisRequest, CodonUsageRequest, AlignmentRequest,
    MutationScanRequest, MutationTimelineRequest, PhyloTreeRequest,
    TrainModelRequest, PredictHotspotRequest, PredictEvolutionRequest,
    PredictResistanceRequest, StatsResponse, TaskResult,
)
from backend.collector import ncbi as ncbi_collector, uniprot as uniprot_collector
from backend.analysis import sequence as seq_analysis, mutation as mut_analysis, phylo as phylo_analysis
from backend.prediction import mutation_predictor, resistance as resistance_predictor

logger = logging.getLogger(__name__)

router = APIRouter()


# ── Collection ───────────────────────────────────────────────────────
@router.post("/collect", response_model=TaskResult, tags=["Collection"])
def collect_sequences(req: CollectRequest, db: Session = Depends(get_db)):
    if req.source == "uniprot":
        result = uniprot_collector.collect_and_store(db, req.query, req.max_results)
    else:
        result = ncbi_collector.collect_and_store(db, req.query, req.max_results)
    return TaskResult(status="ok", data=result)


@router.post("/collect/family", response_model=TaskResult, tags=["Collection"])
def collect_by_family(req: CollectByFamilyRequest, db: Session = Depends(get_db)):
    result = ncbi_collector.collect_by_family(db, req.family, req.max_results)
    return TaskResult(status="ok", data=result)


# ── Sequences CRUD ───────────────────────────────────────────────────
@router.get("/sequences", response_model=list[SequenceResponse], tags=["Sequences"])
def list_sequences(
    organism: Optional[str] = Query(None),
    family: Optional[str] = Query(None),
    source: Optional[str] = Query(None),
    skip: int = Query(0, ge=0),
    limit: int = Query(50, ge=1, le=500),
    db: Session = Depends(get_db),
):
    q = db.query(ViralSequence)
    if organism:
        q = q.filter(ViralSequence.organism.ilike(f"%{organism}%"))
    if family:
        q = q.filter(ViralSequence.family == family)
    if source:
        q = q.filter(ViralSequence.source == source)
    return q.order_by(ViralSequence.created_at.desc()).offset(skip).limit(limit).all()


@router.get("/sequences/{seq_id}", response_model=SequenceDetail, tags=["Sequences"])
def get_sequence(seq_id: int, db: Session = Depends(get_db)):
    seq = db.query(ViralSequence).get(seq_id)
    if not seq:
        raise HTTPException(404, "Sequence not found")
    return seq


@router.delete("/sequences/{seq_id}", tags=["Sequences"])
def delete_sequence(seq_id: int, db: Session = Depends(get_db)):
    seq = db.query(ViralSequence).get(seq_id)
    if not seq:
        raise HTTPException(404, "Sequence not found")
    db.delete(seq)
    db.commit()
    return {"status": "deleted", "id": seq_id}


@router.get("/stats", response_model=StatsResponse, tags=["Sequences"])
def get_stats(db: Session = Depends(get_db)):
    total = db.query(ViralSequence).count()

    family_rows = db.query(ViralSequence.family, func.count()).group_by(ViralSequence.family).all()
    families = {f or "Unknown": c for f, c in family_rows}

    source_rows = db.query(ViralSequence.source, func.count()).group_by(ViralSequence.source).all()
    sources = {
        (s.value if hasattr(s, "value") else str(s)): c
        for s, c in source_rows
    }

    org_rows = (
        db.query(ViralSequence.organism, func.count())
        .group_by(ViralSequence.organism)
        .order_by(func.count().desc())
        .limit(15)
        .all()
    )
    organisms_top = [{"organism": o, "count": c} for o, c in org_rows]

    min_date = db.query(func.min(ViralSequence.collection_date)).scalar()
    max_date = db.query(func.max(ViralSequence.collection_date)).scalar()
    date_range = None
    if min_date and max_date:
        date_range = {"earliest": min_date.isoformat(), "latest": max_date.isoformat()}

    return StatsResponse(
        total_sequences=total,
        families=families,
        sources=sources,
        organisms_top=organisms_top,
        date_range=date_range,
    )


# ── Analysis ─────────────────────────────────────────────────────────
def _resolve_sequence(db, sequence_id=None, raw_sequence=None):
    if raw_sequence:
        return raw_sequence
    if sequence_id:
        seq = db.query(ViralSequence).get(sequence_id)
        if seq:
            return seq.sequence
    raise HTTPException(400, "Provide sequence_id or raw_sequence")


def _resolve_sequence_and_molecule_type(db, sequence_id=None, raw_sequence=None):
    """Return (sequence, molecule_type). molecule_type is only set for DB rows."""
    if raw_sequence:
        return raw_sequence, None
    if sequence_id:
        seq = db.query(ViralSequence).get(sequence_id)
        if seq:
            return seq.sequence, seq.molecule_type
    raise HTTPException(400, "Provide sequence_id or raw_sequence")


@router.post("/analysis/gc-content", response_model=TaskResult, tags=["Analysis"])
def analyze_gc_content(req: GCAnalysisRequest, db: Session = Depends(get_db)):
    seq = _resolve_sequence(db, req.sequence_id, req.raw_sequence)
    result = seq_analysis.compute_gc_content(seq)
    return TaskResult(status="ok", data=result)


@router.post("/analysis/codon-usage", response_model=TaskResult, tags=["Analysis"])
def analyze_codon_usage(req: CodonUsageRequest, db: Session = Depends(get_db)):
    seq = _resolve_sequence(db, req.sequence_id, req.raw_sequence)
    result = seq_analysis.compute_codon_usage(seq)
    return TaskResult(status="ok", data=result)


@router.post("/analysis/alignment", response_model=TaskResult, tags=["Analysis"])
def analyze_alignment(req: AlignmentRequest, db: Session = Depends(get_db)):
    seq1 = _resolve_sequence(db, req.sequence_id_1, req.raw_seq_1)
    seq2 = _resolve_sequence(db, req.sequence_id_2, req.raw_seq_2)
    result = seq_analysis.pairwise_alignment(seq1, seq2, req.method)
    return TaskResult(status="ok", data=result)


@router.post("/analysis/kmer", response_model=TaskResult, tags=["Analysis"])
def analyze_kmer(
    sequence_id: Optional[int] = None,
    raw_sequence: Optional[str] = None,
    k: int = Query(4, ge=2, le=8),
    db: Session = Depends(get_db),
):
    seq = _resolve_sequence(db, sequence_id, raw_sequence)
    result = seq_analysis.compute_kmer_frequencies(seq, k)
    return TaskResult(status="ok", data=result)


@router.post("/analysis/mutations", response_model=TaskResult, tags=["Analysis"])
def scan_mutations(req: MutationScanRequest, db: Session = Depends(get_db)):
    result = mut_analysis.scan_mutations_in_group(
        db, organism=req.organism, family=req.family,
        reference_accession=req.reference_accession, limit=req.limit,
    )
    return TaskResult(status="ok", data=result)


@router.post("/analysis/mutation-timeline", response_model=TaskResult, tags=["Analysis"])
def mutation_timeline(req: MutationTimelineRequest, db: Session = Depends(get_db)):
    result = mut_analysis.mutation_frequency_over_time(db, req.organism, req.positions)
    return TaskResult(status="ok", data=result)


@router.post("/analysis/phylo-tree", response_model=TaskResult, tags=["Analysis"])
def build_phylo_tree(req: PhyloTreeRequest, db: Session = Depends(get_db)):
    result = phylo_analysis.build_tree_from_db(db, organism=req.organism, family=req.family, limit=req.limit)
    return TaskResult(status="ok", data=result)


@router.post("/analysis/complexity", response_model=TaskResult, tags=["Analysis"])
def analyze_complexity(
    sequence_id: Optional[int] = None,
    raw_sequence: Optional[str] = None,
    db: Session = Depends(get_db),
):
    seq = _resolve_sequence(db, sequence_id, raw_sequence)
    result = seq_analysis.sequence_complexity(seq)
    return TaskResult(status="ok", data=result)


# ── Prediction ───────────────────────────────────────────────────────
@router.post("/predict/train", response_model=TaskResult, tags=["Prediction"])
def train_model(req: TrainModelRequest, db: Session = Depends(get_db)):
    if req.model_type == "hotspot":
        result = mutation_predictor.train_hotspot_model(db, req.organism, req.limit)
    elif req.model_type == "resistance":
        result = resistance_predictor.train_resistance_model(db, req.organism, req.limit)
    else:
        raise HTTPException(400, f"Unknown model type: {req.model_type}")
    return TaskResult(status="ok", data=result)


@router.post("/predict/hotspots", response_model=TaskResult, tags=["Prediction"])
def predict_hotspots(req: PredictHotspotRequest, db: Session = Depends(get_db)):
    seq = _resolve_sequence(db, req.sequence_id, req.raw_sequence)
    result = mutation_predictor.predict_hotspots(seq, req.top_n)
    return TaskResult(status="ok", data=result)


@router.post("/predict/evolution", response_model=TaskResult, tags=["Prediction"])
def predict_evolution(req: PredictEvolutionRequest, db: Session = Depends(get_db)):
    result = mutation_predictor.predict_evolution_trajectory(db, req.organism, req.n_future_steps, req.limit)
    return TaskResult(status="ok", data=result)


@router.post("/predict/resistance", response_model=TaskResult, tags=["Prediction"])
def predict_resistance(req: PredictResistanceRequest, db: Session = Depends(get_db)):
    seq, mol_type = _resolve_sequence_and_molecule_type(db, req.sequence_id, req.raw_sequence)
    result = resistance_predictor.predict_resistance(seq, req.organism, molecule_type=mol_type)
    return TaskResult(status="ok", data=result)


@router.post("/predict/resistance/known", response_model=TaskResult, tags=["Prediction"])
def scan_known_resistance(
    organism: str,
    gene: Optional[str] = None,
    sequence_id: Optional[int] = None,
    raw_sequence: Optional[str] = None,
    db: Session = Depends(get_db),
):
    seq, mol_type = _resolve_sequence_and_molecule_type(db, sequence_id, raw_sequence)
    result = resistance_predictor.scan_known_resistance(seq, organism, gene, molecule_type=mol_type)
    return TaskResult(status="ok", data=result)
