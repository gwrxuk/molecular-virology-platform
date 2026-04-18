import os
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent

DATABASE_URL = os.getenv("DATABASE_URL", "postgresql://virology:virology@db:5432/virology")
REDIS_URL = os.getenv("REDIS_URL", "redis://redis:6379/0")

NCBI_EMAIL = os.getenv("NCBI_EMAIL", "researcher@example.com")
NCBI_API_KEY = os.getenv("NCBI_API_KEY", "")

DATA_DIR = BASE_DIR / "data"
MODEL_DIR = BASE_DIR / "models"
DATA_DIR.mkdir(exist_ok=True)
MODEL_DIR.mkdir(exist_ok=True)

VIRUS_FAMILIES = [
    "Coronaviridae",
    "Orthomyxoviridae",
    "Filoviridae",
    "Flaviviridae",
    "Retroviridae",
    "Paramyxoviridae",
    "Togaviridae",
    "Rhabdoviridae",
]

DEFAULT_FETCH_LIMIT = int(os.getenv("DEFAULT_FETCH_LIMIT", "100"))
