# ArchR 1.0.3 image with Python leidenalg, so that Seurat::FindClusters(algorithm = 4) (Leiden) works inside ArchR
# (addIterativeLSI clusterParams, addClusters). The base image's /opt/conda Python 3.12 has no leidenalg, and its
# reticulate 1.22 cannot configure Python >= 3.12 (config.py imports `imp`), so Leiden runs from a Python 3.10 env;
# reticulate 1.22 also needs NumPy 1.x.
FROM charlotteboys/archr_1.0.3-base-r4.1:0.0.1

# /opt/conda belongs to root; the base image runs as myuser
USER root
RUN /opt/conda/bin/conda create -y -p /opt/conda/envs/leiden -c conda-forge --override-channels \
        python=3.10 leidenalg=0.9.1 "numpy<2" scipy pandas && \
    /opt/conda/bin/conda clean -a -y

ENV RETICULATE_PYTHON=/opt/conda/envs/leiden/bin/python

COPY tests /opt/tests/
COPY config.yaml /opt/tests/

USER myuser
