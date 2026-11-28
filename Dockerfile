FROM python:3.11-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1

WORKDIR /app

# Create non-root research user
RUN useradd --create-home --shell /bin/bash researcher

COPY pyproject.toml README.md LICENSE ./
COPY src/ ./src/
COPY configs/ ./configs/
COPY data/metadata/ ./data/metadata/
COPY scripts/ ./scripts/
COPY tests/ ./tests/

RUN pip install --upgrade pip && \
    pip install --no-cache-dir -e ".[dev]" && \
    chown -R researcher:researcher /app

USER researcher

CMD ["python", "scripts/verify_foundation.py"]
