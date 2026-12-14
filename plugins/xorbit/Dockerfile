# XORBIT CPU runtime image: AutoDock Vina, GROMACS, Open Babel, acpype
# (AmberTools), DSSP and gmx_MMPBSA plus the locked Python runtime and the
# packaged skills. Build from this directory:
#
#   docker build -t xorbit:cpu .
#
# GNINA (NVIDIA GPU), ChimeraX and PyMOL are not part of this image.
ARG MICROMAMBA_IMAGE=mambaorg/micromamba:2.3.3-ubuntu22.04
FROM ${MICROMAMBA_IMAGE}

ARG XORBIT_VERSION=0.0.0-dev
ARG XORBIT_REVISION=unknown
ARG XORBIT_CREATED=unknown

USER root
SHELL ["/bin/bash", "-euo", "pipefail", "-c"]

COPY docker/environment.yml /opt/xorbit/environment.yml
RUN micromamba install -y -n base -f /opt/xorbit/environment.yml \
    && micromamba env export -n base --explicit > /opt/xorbit/conda-explicit.lock \
    && micromamba clean --all --yes

ENV PATH=/opt/conda/bin:/opt/xorbit/bin:$PATH \
    AMBERHOME=/opt/conda \
    UV_PROJECT=/opt/xorbit/plugin \
    UV_PROJECT_ENVIRONMENT=/opt/xorbit/venv \
    UV_PYTHON=/opt/conda/bin/python \
    UV_PYTHON_DOWNLOADS=never \
    UV_CACHE_DIR=/tmp/uv-cache \
    MPLCONFIGDIR=/tmp/matplotlib \
    MPLBACKEND=Agg \
    PYTHONDONTWRITEBYTECODE=1 \
    XORBIT_IMAGE_METADATA=/opt/xorbit/image.json

COPY pyproject.toml uv.lock /opt/xorbit/plugin/
RUN cd /opt/xorbit/plugin \
    && uv sync --locked --no-install-project --link-mode copy \
    && rm -rf /tmp/uv-cache
# The virtual environment is complete and read-only from here on.
ENV UV_NO_SYNC=1 UV_OFFLINE=1

COPY runtime-contract.json /opt/xorbit/plugin/
COPY skills /opt/xorbit/plugin/skills
COPY docker/xorbit docker/smoke-test.sh /opt/xorbit/bin/
RUN chmod 0755 /opt/xorbit/bin/xorbit /opt/xorbit/bin/smoke-test.sh \
    && python - <<PY
import hashlib, json, pathlib
root = pathlib.Path("/opt/xorbit")
digest = lambda name: hashlib.sha256((root / name).read_bytes()).hexdigest()
(root / "image.json").write_text(json.dumps({
    "schema_version": "1.0",
    "artifact_type": "xorbit_runtime_image",
    "name": "xorbit-cpu",
    "version": "${XORBIT_VERSION}",
    "revision": "${XORBIT_REVISION}",
    "created": "${XORBIT_CREATED}",
    "conda_lock": {"path": "/opt/xorbit/conda-explicit.lock", "sha256": digest("conda-explicit.lock")},
    "python_lock": {"path": "/opt/xorbit/plugin/uv.lock", "sha256": digest("plugin/uv.lock")},
}, indent=2) + "\n")
PY

LABEL org.opencontainers.image.title="XORBIT CPU runtime" \
      org.opencontainers.image.source="https://github.com/Frankkk1912/xorbit" \
      org.opencontainers.image.licenses="MIT" \
      org.opencontainers.image.version="${XORBIT_VERSION}" \
      org.opencontainers.image.revision="${XORBIT_REVISION}"

USER $MAMBA_USER
WORKDIR /work
# The base image's entrypoint activates conda, which the GROMACS activation
# script does not survive; every tool here already works straight from PATH.
ENTRYPOINT []
CMD ["xorbit", "--help"]
