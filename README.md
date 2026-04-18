# Molecular Virology Platform

Dockerized platform for viral genomics dataset collection, sequence analysis, and ML-based prediction.

## Screenshots

### Dashboard — Real-time dataset overview with 280 viral sequences across 8 families

![Dashboard Overview](screenshots/dashboard-overview.png)

### Interactive charts — Top organisms bar chart, data source breakdown

![Dashboard Charts](screenshots/dashboard-charts.png)

### API Documentation — Full Swagger/OpenAPI interactive docs

![API Docs](screenshots/api-docs.png)

## Architecture

```
┌──────────────┐     ┌──────────────┐     ┌──────────────┐
│  Streamlit   │────▶│  FastAPI      │────▶│  PostgreSQL  │
│  Dashboard   │     │  Backend      │     │  Database    │
│  :8501       │     │  :8000        │     │  :5432       │
└──────────────┘     └──────────────┘     └──────────────┘
                      │    │    │
                 ┌────┘    │    └────┐
                 ▼         ▼         ▼
            Collector  Analysis  Prediction
            (NCBI,     (GC, Mut, (Hotspot,
             UniProt)   Phylo)   Resistance)
```

## Features

### Data Collection
- **NCBI GenBank** — search and fetch viral nucleotide sequences via Entrez
- **UniProt** — search and fetch viral protein sequences via REST API
- Automatic deduplication, metadata extraction, taxonomy parsing

### Sequence Analysis
- **GC Content** — overall + sliding-window GC profile
- **Codon Usage** — RSCU (Relative Synonymous Codon Usage) bias
- **K-mer Frequencies** — configurable k-mer spectrum with complexity scoring
- **Mutation Scanning** — detect SNPs across sequence groups, find hotspots, Ti/Tv ratio
- **Phylogenetic Trees** — distance matrix + neighbor-joining tree construction
- **Sequence Complexity** — linguistic complexity, low-complexity region detection
- **Pairwise Alignment** — global/local alignment with identity scoring

### ML Prediction
- **Mutation Hotspot Prediction** — Random Forest trained on **observed** mutation counts vs a reference sequence in your database (no synthetic labels)
- **Evolution Trajectory** — regression on **dated** sequences vs earliest reference (mutation counts from real alignments)
- **Drug Resistance** — **literature-based amino-acid rules** only: curated positions are compared to the submitted **protein** sequence; nucleotide-only input returns inconclusive (no random or fabricated classifier labels)

### Data integrity
- Sequences come from **NCBI Entrez** and **UniProt** APIs only (no bundled fake genomes).
- Drug resistance **ML training with random labels was removed**; resistance calls use real residues at curated coordinates when the input is protein.
- Set a **real `NCBI_EMAIL`** for Entrez; a placeholder `example.com` address logs a warning.

## Quick Start

```bash
# Clone and start
cd molecular-virology-platform
cp .env.example .env  # edit with your NCBI email

docker compose up --build -d

# Services:
#   API + Swagger docs  →  http://localhost:8000/docs
#   Dashboard           →  http://localhost:8501
#   PostgreSQL          →  localhost:5432
```

## API Examples

```bash
# Collect SARS-CoV-2 sequences
curl -X POST http://localhost:8000/api/v1/collect \
  -H "Content-Type: application/json" \
  -d '{"query": "SARS-CoV-2 spike", "source": "ncbi", "max_results": 50}'

# Analyze GC content
curl -X POST http://localhost:8000/api/v1/analysis/gc-content \
  -H "Content-Type: application/json" \
  -d '{"sequence_id": 1}'

# Scan mutations across a group
curl -X POST http://localhost:8000/api/v1/analysis/mutations \
  -H "Content-Type: application/json" \
  -d '{"organism": "SARS-CoV-2", "limit": 100}'

# Train a mutation hotspot model (uses observed mutations vs reference in DB)
curl -X POST http://localhost:8000/api/v1/predict/train \
  -H "Content-Type: application/json" \
  -d '{"organism": "Influenza A virus", "model_type": "hotspot"}'

# Rule-based resistance scan (protein sequences / UniProt rows use molecule_type=protein)
curl -X POST http://localhost:8000/api/v1/predict/resistance \
  -H "Content-Type: application/json" \
  -d '{"sequence_id": 1, "organism": "Influenza A virus"}'

# Predict mutation hotspots
curl -X POST http://localhost:8000/api/v1/predict/hotspots \
  -H "Content-Type: application/json" \
  -d '{"sequence_id": 1, "top_n": 20}'
```

## Configuration

| Variable | Description | Default |
|---|---|---|
| `NCBI_EMAIL` | Email for NCBI Entrez (required) | `researcher@example.com` |
| `NCBI_API_KEY` | NCBI API key (optional, higher rate limits) | — |
| `DEFAULT_FETCH_LIMIT` | Default max sequences per collection | `100` |

## Project Structure

```
molecular-virology-platform/
├── docker-compose.yml          # Orchestration
├── Dockerfile                  # API service
├── Dockerfile.dashboard        # Dashboard service
├── requirements.txt            # Backend dependencies
├── requirements-dashboard.txt  # Dashboard dependencies
├── backend/
│   ├── main.py                 # FastAPI app
│   ├── config.py               # Configuration
│   ├── database.py             # SQLAlchemy setup
│   ├── models.py               # ORM models
│   ├── api/
│   │   ├── routes.py           # REST endpoints
│   │   └── schemas.py          # Pydantic schemas
│   ├── collector/
│   │   ├── ncbi.py             # NCBI GenBank collector
│   │   └── uniprot.py          # UniProt collector
│   ├── analysis/
│   │   ├── sequence.py         # GC, codon, k-mer, alignment
│   │   ├── mutation.py         # Mutation detection & scanning
│   │   └── phylo.py            # Distance matrix & NJ tree
│   └── prediction/
│       ├── mutation_predictor.py  # Hotspot & evolution ML
│       └── resistance.py         # Drug resistance prediction
├── dashboard/
│   └── app.py                  # Streamlit dashboard
├── data/                       # Collected data (mounted volume)
└── models/                     # Trained ML models (mounted volume)
```

## Tech Stack

- **Backend**: Python 3.12, FastAPI, SQLAlchemy, BioPython
- **ML**: scikit-learn (Random Forest, Gradient Boosting)
- **Database**: PostgreSQL 16
- **Dashboard**: Streamlit, Plotly, Pandas
- **Infrastructure**: Docker, Docker Compose
