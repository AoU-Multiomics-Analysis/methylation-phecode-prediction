# syntax=docker/dockerfile:1.7
FROM mambaorg/micromamba:2.5.0

RUN micromamba install --yes --name base --strict-channel-priority \
      --channel conda-forge --channel bioconda \
      'r-base=4.5.3' \
      'bioconda::r-wgcna=1.74' \
      'r-data.table=1.18.4' \
      'r-r.utils=2.13.0' \
      'r-optparse=1.8.2' \
      'r-ggplot2=4.0.3' \
      'r-dplyr=1.1.4' \
      'r-readr=2.2.0' \
      'r-scales=1.4.0' \
      'r-tibble=3.3.1' \
    && micromamba clean --all --yes

# Cromwell can override the micromamba entry point. Keep Rscript on PATH.
ENV PATH="/opt/conda/bin:${PATH}"

USER root
COPY --chmod=0644 scripts/prepare_residuals.R scripts/scan_connectivity.R \
    scripts/report_scan.R scripts/cluster_modules.R /opt/wgcna/
RUN chmod 0755 /opt/wgcna
USER $MAMBA_USER
