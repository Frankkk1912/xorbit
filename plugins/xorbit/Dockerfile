# XORBIT runtime images. Build from this directory.
#
#   CPU (default): AutoDock Vina, GROMACS, Open Babel, acpype (AmberTools),
#   DSSP and gmx_MMPBSA, the locked Python runtime and the packaged skills.
#
#     docker build -t xorbit:cpu .
#
#   GPU (NVIDIA): the same tools with the CUDA build of GROMACS, plus GNINA.
#
#     docker build -t xorbit:gpu --build-arg XORBIT_VARIANT=gpu .
#     docker run --rm --gpus all xorbit:gpu xorbit smoke-test
#
# ChimeraX and PyMOL are not part of either image.
ARG MICROMAMBA_IMAGE=mambaorg/micromamba:2.3.3-ubuntu22.04
ARG XORBIT_VARIANT=cpu

FROM ${MICROMAMBA_IMAGE} AS tools-cpu
USER root
SHELL ["/bin/bash", "-euo", "pipefail", "-c"]
COPY docker/environment.yml /opt/xorbit/environment.yml
RUN micromamba install -y -n base -f /opt/xorbit/environment.yml \
    && micromamba env export -n base --explicit > /opt/xorbit/conda-explicit.lock \
    && micromamba clean --all --yes

FROM ${MICROMAMBA_IMAGE} AS tools-gpu
USER root
SHELL ["/bin/bash", "-euo", "pipefail", "-c"]
ARG GNINA_VERSION=1.3.3
ARG GNINA_SHA256=3340c1f49cd3c7c84d8699182a1c6af13c7fa2a22448d1204640446106f72172
ARG GNINA_URL=https://github.com/gnina/gnina/releases/download/v${GNINA_VERSION}/gnina.cuda12.8.static
COPY docker/environment-gpu.yml /opt/xorbit/environment.yml
# No GPU exists at build time; CONDA_OVERRIDE_CUDA lets the CUDA builds resolve.
RUN CONDA_OVERRIDE_CUDA=11.8 micromamba install -y -n base -f /opt/xorbit/environment.yml \
    && micromamba env export -n base --explicit > /opt/xorbit/conda-explicit.lock \
    && micromamba clean --all --yes
COPY docker/environment-gnina-cuda.yml /opt/xorbit/gnina/environment.yml
RUN CONDA_OVERRIDE_CUDA=12.8 micromamba create -y -p /opt/xorbit/gnina/cuda -f /opt/xorbit/gnina/environment.yml \
    && micromamba env export -p /opt/xorbit/gnina/cuda --explicit > /opt/xorbit/gnina/cuda-explicit.lock \
    && micromamba clean --all --yes
ADD --checksum=sha256:${GNINA_SHA256} --chmod=0755 ${GNINA_URL} /opt/xorbit/gnina/gnina.real
COPY --chmod=0755 docker/gnina /opt/xorbit/bin/gnina
ENV GNINA_VERSION=${GNINA_VERSION} GNINA_SHA256=${GNINA_SHA256} \
    NVIDIA_VISIBLE_DEVICES=all NVIDIA_DRIVER_CAPABILITIES=compute,utility

FROM tools-${XORBIT_VARIANT} AS runtime
ARG XORBIT_VARIANT
ARG XORBIT_VERSION=0.0.0-dev
ARG XORBIT_REVISION=unknown
ARG XORBIT_CREATED=unknown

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
    XORBIT_VARIANT=${XORBIT_VARIANT} \
    XORBIT_IMAGE_METADATA=/opt/xorbit/image.json

# Liberation Sans has Arial's metrics. Without it matplotlib falls back to
# DejaVu Sans and a figure made in the image does not match one made outside.
# conda-forge carries no Liberation font, so it comes from the Ubuntu base.
RUN apt-get update \
    && apt-get install -y --no-install-recommends fonts-liberation \
    && rm -rf /var/lib/apt/lists/*

COPY pyproject.toml uv.lock /opt/xorbit/plugin/
# The MCP server has its own lock and environment, so its dependencies never
# touch the scientific Python runtime above.
COPY mcp-server/pyproject.toml mcp-server/uv.lock /opt/xorbit/mcp-server/
RUN cd /opt/xorbit/plugin \
    && uv sync --locked --no-install-project --link-mode copy \
    && UV_PROJECT=/opt/xorbit/mcp-server UV_PROJECT_ENVIRONMENT=/opt/xorbit/mcp-venv \
       uv sync --locked --no-install-project --link-mode copy \
    && rm -rf /tmp/uv-cache
# The virtual environment is complete and read-only from here on.
ENV UV_NO_SYNC=1 UV_OFFLINE=1

COPY runtime-contract.json /opt/xorbit/plugin/
COPY skills /opt/xorbit/plugin/skills
COPY mcp-server/xorbit_mcp /opt/xorbit/mcp-server/xorbit_mcp
COPY --chmod=0755 docker/xorbit docker/smoke-test.sh /opt/xorbit/bin/
COPY docker/write-image-metadata.py /opt/xorbit/write-image-metadata.py
RUN XORBIT_VERSION="${XORBIT_VERSION}" XORBIT_REVISION="${XORBIT_REVISION}" XORBIT_CREATED="${XORBIT_CREATED}" \
    python /opt/xorbit/write-image-metadata.py

LABEL org.opencontainers.image.title="XORBIT ${XORBIT_VARIANT} runtime" \
      org.opencontainers.image.source="https://github.com/Frankkk1912/xorbit" \
      org.opencontainers.image.version="${XORBIT_VERSION}" \
      org.opencontainers.image.revision="${XORBIT_REVISION}"

# Run as UID/GID 1000, the usual first user on a Linux host, so files written to
# a mounted project folder belong to that user. Any other --user also works.
ENV HOME=/tmp
USER 1000:1000
WORKDIR /work
# The base image's entrypoint activates conda, which the GROMACS activation
# script does not survive; every tool here already works straight from PATH.
ENTRYPOINT []
CMD ["xorbit", "--help"]
