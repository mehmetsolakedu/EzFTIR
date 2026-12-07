# EZFTIR v0.4.2 — Zero-Dependency Production Container (ftir.mehmetsolak.cc)
# Build from EZFTIR root: docker build -f deploy/Dockerfile -t ezftir:0.4.2 .
FROM python:3.11-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PORT=8766 \
    FTIR_BIND=0.0.0.0 \
    FTIR_PUBLIC_ORIGIN=https://ftir.mehmetsolak.cc

RUN useradd --create-home --uid 10001 --shell /usr/sbin/nologin ezftir

WORKDIR /app
COPY --chown=ezftir:ezftir ftir_app ./ftir_app
COPY --chown=ezftir:ezftir data ./data

USER ezftir
EXPOSE 8766

HEALTHCHECK --interval=30s --timeout=5s --start-period=10s --retries=3 \
  CMD python3 -c "import os, urllib.parse, urllib.request; p = os.environ.get('PORT', '8766'); orig = os.environ.get('FTIR_PUBLIC_ORIGIN', '').split(',')[0].strip(); h = os.environ.get('FTIR_HEALTH_HOST') or (urllib.parse.urlparse(orig).netloc if orig else '127.0.0.1:' + p); req = urllib.request.Request('http://127.0.0.1:' + p + '/api/health', headers={'Host': h}); resp = urllib.request.urlopen(req, timeout=3); assert resp.status == 200"

CMD ["python3", "-m", "ftir_app.server", "--public"]
