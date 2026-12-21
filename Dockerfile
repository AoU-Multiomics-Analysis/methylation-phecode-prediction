# syntax=docker/dockerfile:1.7
FROM mambaorg/micromamba:2.5.0

RUN micromamba install --yes --name base --strict-channel-priority \
      --channel conda-forge --channel bioconda \
      'r-base=4.5.3' \
      'r-data.table=1.18.4' \
      'r-r.utils=2.13.0' \
      'r-optparse=1.8.2' \
      'r-glmnet=4.1_10' \
      'r-dplyr=1.1.4' \
      'r-matrixstats=1.5.0' \
      'r-withr=3.0.3' \
    && micromamba clean --all --yes

# Cromwell can override the micromamba entry point. Keep Rscript on PATH.
ENV PATH="/opt/conda/bin:${PATH}"

USER root
COPY --chmod=0644 scripts/run_phecode_cv.R scripts/phecode_cv_models.R /opt/phecode-cv/
COPY --chmod=0644 scripts/run_ancestry_clock.R scripts/ancestry_cohort.R \
    scripts/ancestry_fit.R scripts/ancestry_metrics.R /opt/phecode-cv/
# Give runtime users search permission on the directory that COPY creates.
RUN chmod 0755 /opt/phecode-cv
USER $MAMBA_USER
