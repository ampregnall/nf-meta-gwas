FROM rocker/r-ver:4.6.2

LABEL maintainer="nf-meta-gwas"
LABEL description="MungeSumstats with the GRCh38 genome and dbSNP 155, for GWAS summary statistics"

# procps has ps, which Nextflow needs. argparse needs python3.
RUN apt-get update && apt-get install -y --no-install-recommends \
    curl \
    procps \
    python3 \
    libbz2-dev \
    libcurl4-openssl-dev \
    libdeflate-dev \
    liblzma-dev \
    libpng-dev \
    libssl-dev \
    libxml2-dev \
    zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

# A Bioconductor release only gets bug fixes, and 3.24 needs R 4.6
RUN Rscript -e "install.packages(c('BiocManager', 'argparse', 'data.table', 'R.utils', 'testthat'))" && \
    Rscript -e "BiocManager::install(version = '3.24', ask = FALSE, update = FALSE)" && \
    Rscript -e "BiocManager::install(c('MungeSumstats', 'rtracklayer'), ask = FALSE, update = FALSE)"

# Compute nodes have no internet access, so the reference data is in the image.
# dbSNP is 6 GB. Unpacking it while it downloads saves that much disk space,
# which CI needs. These packages only have data, so a fixed version is safe.
RUN set -eu; \
    url=https://bioconductor.org/packages/3.24/data/annotation/src/contrib; \
    for package in BSgenome.Hsapiens.NCBI.GRCh38_1.3.1000 SNPlocs.Hsapiens.dbSNP155.GRCh38_0.99.24; do \
        mkdir /tmp/package; \
        curl -fsSL "$url/$package.tar.gz" -o - | tar -xz -C /tmp/package; \
        R CMD INSTALL --no-docs --no-test-load /tmp/package/*; \
        rm -rf /tmp/package; \
    done

# R only warns when a package fails to install, so check that every package works.
# This stops a broken image from being published.
COPY test_packages.R /tmp/test_packages.R
RUN Rscript /tmp/test_packages.R && rm /tmp/test_packages.R
