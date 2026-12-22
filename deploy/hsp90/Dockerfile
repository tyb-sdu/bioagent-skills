FROM python:3.12-slim-bookworm

ENV PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1 \
    BIOAGENT_JOBS_DIR=/data/jobs MPLCONFIGDIR=/data/matplotlib HOME=/data

WORKDIR /opt/bioagent
RUN apt-get update && apt-get install -y --no-install-recommends libgomp1 fonts-dejavu-core \
    && rm -rf /var/lib/apt/lists/* \
    && groupadd --gid 10001 bioagent \
    && useradd --uid 10001 --gid 10001 --no-create-home --home-dir /data bioagent \
    && install -d -o 10001 -g 10001 -m 0700 /data /data/jobs

COPY pyproject.toml README.md LICENSE ./
COPY scripts scripts
COPY catalog catalog
COPY .agents/skills .agents/skills
COPY deploy/hsp90/serve.py deploy/hsp90/verify.py /opt/bioagent/
RUN python -m pip install --no-cache-dir --only-binary=:all: '.[hsp90,mcp]'

USER 10001:10001
CMD ["python", "/opt/bioagent/serve.py"]
