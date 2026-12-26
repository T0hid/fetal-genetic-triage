# Fetal Genetic Triage + FetalPP4 v2 web app. Research prototype, not for clinical use.
#   docker build -t fetal-triage .
#   docker run --rm -p 127.0.0.1:8000:8000 fetal-triage      -> http://localhost:8000
# All pinned public data (HPO, Orphanet, PanelApp, GenCC, Descartes fetal scRNA, IMPC/MGI,
# gnomAD v4.1, curated fetal KB, and calibrated PP4 v2 cutoffs) is bundled into the image,
# so the running container needs no internet access. See SOURCES.md for licences.
FROM python:3.11-slim AS build
ENV PIP_NO_CACHE_DIR=1 PIP_DISABLE_PIP_VERSION_CHECK=1
WORKDIR /app
COPY pyproject.toml README.md SOURCES.md ./
COPY src ./src
COPY scripts ./scripts
COPY examples ./examples
COPY data ./data
RUN python -m venv /venv && /venv/bin/pip install ".[web,case]"

FROM python:3.11-slim
LABEL org.opencontainers.image.title="fetal-genetic-triage" \
      org.opencontainers.image.version="0.6.0-rc1" \
      org.opencontainers.image.description="Research-use-only two-stage Fetal Genetic Triage & FetalPP4 v2 prototype (not clinically validated)."
RUN useradd --create-home --uid 10001 fgt
COPY --from=build /venv /venv
COPY --from=build --chown=fgt:fgt /app/data /app/data
COPY --from=build /app/examples /app/examples
COPY SOURCES.md README.md /app/
ENV PATH=/venv/bin:$PATH PYTHONUNBUFFERED=1 \
    FGT_DATA=/app/data FGT_EXAMPLES=/app/examples FGT_HOST=0.0.0.0 FGT_PORT=8000 FGT_SOURCES=ORPHA FGT_JURISDICTION=neutral
USER fgt
WORKDIR /app
# Pre-build the knowledge base cache so start-up is fast with a read-only file system.
# The cache key includes file times; image layers keep whole seconds only, so pin them first.
RUN mkdir -p /app/data/cache \
 && touch -d "2026-01-01T00:00:00Z" /app/data/raw/* \
 && python -c "from fgt.kb import build_kb; build_kb('/app/data', ('ORPHA',))"
EXPOSE 8000
HEALTHCHECK --interval=30s --timeout=3s --start-period=45s CMD python -c "import os,urllib.request; urllib.request.urlopen('http://127.0.0.1:%s/readyz' % os.environ.get('FGT_PORT','8000'), timeout=2)" || exit 1
CMD ["fgt-web"]
