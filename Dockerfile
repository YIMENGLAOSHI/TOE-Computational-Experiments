# Core is standard-library only; numpy is the optional spectral fast path for d_s.
FROM python:3.12-slim

ENV PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1 \
    TOE_DATA_ROOT=/data

WORKDIR /app
COPY . .
RUN pip install --no-cache-dir . && pip install --no-cache-dir "numpy>=1.24,<3" || true

RUN useradd -r -u 10001 toe && mkdir -p /data && chown -R toe /data /app
USER toe

CMD ["python", "-m", "unittest", "discover", "-s", "tests"]
