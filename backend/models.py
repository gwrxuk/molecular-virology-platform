from sqlalchemy import (
    Column, Integer, String, Text, Float, DateTime, JSON, ForeignKey, Index, Enum as SQLEnum,
)
from sqlalchemy.orm import relationship
from datetime import datetime, timezone
import enum

from backend.database import Base


class SequenceSource(str, enum.Enum):
    NCBI = "ncbi"
    UNIPROT = "uniprot"
    GISAID = "gisaid"
    MANUAL = "manual"


class AnalysisType(str, enum.Enum):
    GC_CONTENT = "gc_content"
    CODON_USAGE = "codon_usage"
    MUTATION_SCAN = "mutation_scan"
    PHYLOGENETIC = "phylogenetic"
    SEQUENCE_ALIGNMENT = "sequence_alignment"
    PROTEIN_DOMAIN = "protein_domain"


class PredictionType(str, enum.Enum):
    MUTATION_HOTSPOT = "mutation_hotspot"
    EVOLUTION_TRAJECTORY = "evolution_trajectory"
    DRUG_RESISTANCE = "drug_resistance"
    HOST_RANGE = "host_range"
    PATHOGENICITY = "pathogenicity"


class ViralSequence(Base):
    __tablename__ = "viral_sequences"

    id = Column(Integer, primary_key=True, index=True)
    accession = Column(String(50), unique=True, nullable=False, index=True)
    organism = Column(String(255), nullable=False, index=True)
    family = Column(String(100), index=True)
    genus = Column(String(100))
    strain = Column(String(255))
    segment = Column(String(50))
    molecule_type = Column(String(20))  # DNA / RNA
    sequence = Column(Text, nullable=False)
    sequence_length = Column(Integer)
    protein_id = Column(String(50))
    gene = Column(String(100))
    product = Column(String(255))
    host = Column(String(255))
    country = Column(String(100))
    collection_date = Column(DateTime)
    source = Column(SQLEnum(SequenceSource), default=SequenceSource.NCBI)
    metadata_json = Column(JSON)
    created_at = Column(DateTime, default=lambda: datetime.now(timezone.utc))
    updated_at = Column(DateTime, default=lambda: datetime.now(timezone.utc), onupdate=lambda: datetime.now(timezone.utc))

    mutations = relationship("MutationRecord", back_populates="sequence", cascade="all, delete-orphan")
    analyses = relationship("AnalysisResult", back_populates="sequence", cascade="all, delete-orphan")
    predictions = relationship("PredictionResult", back_populates="sequence", cascade="all, delete-orphan")

    __table_args__ = (
        Index("ix_family_organism", "family", "organism"),
    )


class MutationRecord(Base):
    __tablename__ = "mutation_records"

    id = Column(Integer, primary_key=True, index=True)
    sequence_id = Column(Integer, ForeignKey("viral_sequences.id"), nullable=False)
    position = Column(Integer, nullable=False)
    reference_base = Column(String(10))
    alternate_base = Column(String(10))
    mutation_type = Column(String(50))  # substitution, insertion, deletion
    gene_region = Column(String(100))
    amino_acid_change = Column(String(50))
    frequency = Column(Float)
    clinical_significance = Column(String(100))
    metadata_json = Column(JSON)
    detected_at = Column(DateTime, default=lambda: datetime.now(timezone.utc))

    sequence = relationship("ViralSequence", back_populates="mutations")


class AnalysisResult(Base):
    __tablename__ = "analysis_results"

    id = Column(Integer, primary_key=True, index=True)
    sequence_id = Column(Integer, ForeignKey("viral_sequences.id"), nullable=True)
    analysis_type = Column(SQLEnum(AnalysisType), nullable=False)
    parameters = Column(JSON)
    results = Column(JSON, nullable=False)
    summary = Column(Text)
    created_at = Column(DateTime, default=lambda: datetime.now(timezone.utc))

    sequence = relationship("ViralSequence", back_populates="analyses")


class PredictionResult(Base):
    __tablename__ = "prediction_results"

    id = Column(Integer, primary_key=True, index=True)
    sequence_id = Column(Integer, ForeignKey("viral_sequences.id"), nullable=True)
    prediction_type = Column(SQLEnum(PredictionType), nullable=False)
    model_version = Column(String(50))
    input_features = Column(JSON)
    predictions = Column(JSON, nullable=False)
    confidence = Column(Float)
    summary = Column(Text)
    created_at = Column(DateTime, default=lambda: datetime.now(timezone.utc))

    sequence = relationship("ViralSequence", back_populates="predictions")
