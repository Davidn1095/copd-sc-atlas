# Software environment: R 4.6.1, Bioconductor 3.23 and Python 3.12.
#   base image          bioconductor/bioconductor_docker for R 4.6.1 and Bioconductor 3.23, by digest
#   Ubuntu packages     Ubuntu snapshot of 2026-10-23 09:00 UTC (Python 3.12; poppler-utils, for pdftotext; libtbb-dev,
#                       which decontX links against)
#   R packages          Posit CRAN snapshot 2026-10-22 and Bioconductor 3.23 (build/install.R); once locks/R.tsv exists, every
#                       package must end at its locked version
#   Python packages     a virtual environment with every package at its pinned version (locks/pip.txt), no dependency
#                       resolution
# Locks (tests/export_locks.sh) carry the tag of the build that wrote them (locks/tag.txt). A build of the locks' own tag
# must reproduce them exactly; a build of a new tag must keep every package of the existing locks at its locked version and may
# add only the packages named in this recipe and build/install.R and their dependencies.

ARG TAG=2026.12
FROM bioconductor/bioconductor_docker@sha256:821dbf9ac119eac41f177531c7ca8fc7084c99c04eb218a1aa7f52cb63bad5d9

LABEL maintainer="David Nunez"
LABEL description="pulmonary_diseases environment: R 4.6.1, Bioconductor 3.23, Python 3.12"
LABEL org.opencontainers.image.source="https://github.com/Davidn1095/pulmonary_diseases"
ARG TAG
LABEL pulmonary_diseases.version="${TAG}"

# R_LIBS_USER and PYTHONNOUSERSITE keep host-side libraries out of the search path; R_ENVIRON_USER and R_PROFILE_USER make
# R ignore the ~/.Renviron and ~/.Rprofile of whoever runs the image (HPC systems mount home in the container).
# RETICULATE_PYTHON points R's anndata reading at the image's Python.
ENV LC_ALL=C.UTF-8 \
    LANG=C.UTF-8 \
    DEBIAN_FRONTEND=noninteractive \
    R_LIBS_USER=/opt/r-user-lib-unused \
    R_ENVIRON_USER=/dev/null \
    R_PROFILE_USER=/dev/null \
    PYTHONNOUSERSITE=1 \
    PULMONARY_TAG=${TAG} \
    VIRTUAL_ENV=/opt/venv \
    RETICULATE_PYTHON=/opt/venv/bin/python
ENV PATH="/opt/venv/bin:${PATH}"

COPY locks/ /opt/pulmonary-locks/

# ---------------------------------------------------------------------------- Ubuntu packages (snapshot)
RUN set -e && apt-get update --snapshot 20261023T090000Z && \
    apt-get install -y --no-install-recommends --snapshot 20261023T090000Z \
        python3 python3-venv python3-dev wget poppler-utils libtbb-dev \
    && apt-get clean && rm -rf /var/lib/apt/lists/*

# ---------------------------------------------------------------------------- Python 3.12 virtual environment
RUN set -e && python3 -m venv /opt/venv && \
    pip install --no-cache-dir "pip==26.2.2" && \
    L=/opt/pulmonary-locks && \
    if [ "$(cat $L/tag.txt 2>/dev/null)" = "${TAG}" ]; then \
        pip install --no-cache-dir --no-deps -r $L/pip.txt; \
    else \
        pip install --no-cache-dir --no-deps -r $L/pip-constraints-atlas-2026.10c.txt "cellmapper==0.2.6"; \
    fi && \
    pip check && \
    pip freeze --all | LC_ALL=C sort > /tmp/pip.now && LC_ALL=C sort $L/pip.txt > /tmp/pip.lock && \
    if [ "$(cat $L/tag.txt 2>/dev/null)" = "${TAG}" ]; then \
        diff /tmp/pip.lock /tmp/pip.now; \
    else \
        missing=$(LC_ALL=C comm -23 /tmp/pip.lock /tmp/pip.now) && \
        if [ -n "$missing" ]; then echo "previous lock not kept: $missing"; exit 1; fi; \
    fi && \
    python -c "import sys; assert sys.version_info[:2] == (3, 12), sys.version"

# ---------------------------------------------------------------------------- R packages
COPY build/install.R /tmp/install.R
RUN Rscript /tmp/install.R

# ---------------------------------------------------------------------------- tests
COPY tests/ /opt/pulmonary-tests/
RUN rm -rf /tmp/* /var/tmp/* && apt-get clean && rm -rf /var/lib/apt/lists/*

CMD ["Rscript"]
