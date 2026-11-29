FROM mambaorg/micromamba:1.5-jammy

LABEL maintainer="nf-meta-gwas"
LABEL description="gwaslab environment for GWAS summary statistics processing"

COPY environment.yml /tmp/environment.yml

RUN micromamba install -y -n base -f /tmp/environment.yml && \
    micromamba clean --all --yes

ENV PYTHONUNBUFFERED=1
ENV MPLCONFIGDIR=/tmp/matplotlib
ENV NUMBA_CACHE_DIR=/tmp/numba_cache
ENV GWASLAB_CACHE_DIR=/tmp/gwaslab_cache
ENV PATH="/opt/conda/bin:$PATH"

RUN mkdir -p /tmp/gwaslab_cache

RUN python -c "import gwaslab as gl; gl.download_ref('ensembl_hg38_gtf')"

# The step above makes these folders as root. Other users need to write to them
# too: gwaslab can't be imported if the Numba cache isn't writable.
RUN mkdir -p /tmp/matplotlib /tmp/numba_cache && \
    chmod -R a+rwX /tmp/matplotlib /tmp/numba_cache /tmp/gwaslab_cache
