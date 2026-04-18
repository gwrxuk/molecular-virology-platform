"""Pydantic schemas for API request/response validation."""

from datetime import datetime
from typing import Optional, Any
from pydantic import BaseModel, Field


class CollectRequest(BaseModel):
    query: str = Field(..., description="Search query (organism name, accession, keyword)")
    source: str = Field("ncbi", description="Data source: ncbi or uniprot")
    max_results: int = Field(50, ge=1, le=1000)


class CollectByFamilyRequest(BaseModel):
    family: str = Field(..., description="Virus family (e.g. Coronaviridae)")
    max_results: int = Field(50, ge=1, le=500)


class SequenceResponse(BaseModel):
    id: int
    accession: str
    organism: str
    family: Optional[str]
    genus: Optional[str]
    strain: Optional[str]
    molecule_type: Optional[str]
    sequence_length: Optional[int]
    gene: Optional[str]
    product: Optional[str]
    host: Optional[str]
    country: Optional[str]
    collection_date: Optional[datetime]
    source: str
    created_at: datetime

    class Config:
        from_attributes = True


class SequenceDetail(SequenceResponse):
    sequence: str
    metadata_json: Optional[dict]


class GCAnalysisRequest(BaseModel):
    sequence_id: Optional[int] = None
    raw_sequence: Optional[str] = None


class CodonUsageRequest(BaseModel):
    sequence_id: Optional[int] = None
    raw_sequence: Optional[str] = None


class AlignmentRequest(BaseModel):
    sequence_id_1: Optional[int] = None
    sequence_id_2: Optional[int] = None
    raw_seq_1: Optional[str] = None
    raw_seq_2: Optional[str] = None
    method: str = Field("global", description="global or local")


class MutationScanRequest(BaseModel):
    organism: Optional[str] = None
    family: Optional[str] = None
    reference_accession: Optional[str] = None
    limit: int = Field(100, ge=2, le=500)


class MutationTimelineRequest(BaseModel):
    organism: str
    positions: list[int] = Field(..., min_length=1)


class PhyloTreeRequest(BaseModel):
    organism: Optional[str] = None
    family: Optional[str] = None
    limit: int = Field(30, ge=3, le=100)


class TrainModelRequest(BaseModel):
    organism: str
    model_type: str = Field("hotspot", description="hotspot only (resistance ML training disabled)")
    limit: int = Field(100, ge=10, le=500)


class PredictHotspotRequest(BaseModel):
    sequence_id: Optional[int] = None
    raw_sequence: Optional[str] = None
    top_n: int = Field(20, ge=1, le=100)


class PredictEvolutionRequest(BaseModel):
    organism: str
    n_future_steps: int = Field(5, ge=1, le=20)
    limit: int = Field(100, ge=5, le=500)


class PredictResistanceRequest(BaseModel):
    sequence_id: Optional[int] = None
    raw_sequence: Optional[str] = None
    organism: str


class StatsResponse(BaseModel):
    total_sequences: int
    families: dict[str, int]
    sources: dict[str, int]
    organisms_top: list[dict]
    date_range: Optional[dict]


class TaskResult(BaseModel):
    status: str
    data: Any
