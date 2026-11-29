FROM rocker/tidyverse:4.4

LABEL maintainer="nf-meta-gwas"
LABEL description="R environment for GWAS meta-analysis and eQTL/pQTL colocalization with HyPrColoc"

# Install system dependencies for package compilation
RUN apt-get update && apt-get install -y --no-install-recommends \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libgit2-dev \
    libgmp-dev \
    libmpfr-dev \
    && rm -rf /var/lib/apt/lists/*

# Install arrow using Posit Package Manager binary for faster install
RUN Rscript -e "install.packages('arrow', repos = 'https://packagemanager.posit.co/cran/__linux__/jammy/latest')"

# Install CRAN packages (vroom, glue, dplyr already in rocker/tidyverse)
RUN Rscript -e "install.packages(c('logger', 'argparse', 'box'), repos = 'https://cloud.r-project.org')"

# Install specific RcppEigen version required by HyPrColoc
RUN Rscript -e "remotes::install_version('RcppEigen', version = '0.3.3.9.3', repos = 'https://cloud.r-project.org')"

# Install HyPrColoc at a fixed commit. install_github() uses GitHub's API, which
# sometimes returns 403 in CI. upgrade = 'never' keeps the RcppEigen version above.
RUN Rscript -e "remotes::install_url('https://github.com/jrs95/hyprcoloc/archive/0348bbdd977be731d82e4efda115a9bed63cd44f.tar.gz', build_vignettes = FALSE, upgrade = 'never')"

# R only warns when a package fails to install, so check that every package works.
# This stops a broken image from being published.
COPY test_packages.R /tmp/test_packages.R
RUN Rscript /tmp/test_packages.R && rm /tmp/test_packages.R
