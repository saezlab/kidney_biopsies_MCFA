FROM quay.io/jupyter/minimal-notebook:latest

USER root

RUN apt-get update && \
    apt-get install --no-install-recommends --yes \
        fonts-dejavu-core \
        libcairo2-dev \
        libxt-dev && \
    apt-get clean && \
    rm -rf /var/lib/apt/lists

USER ${NB_USER}

# install conda dependencies
COPY --chown=${NB_UID} conda_dependencies.yaml ${HOME}/
RUN mamba env update -n base --file ${HOME}/conda_dependencies.yaml && \
    mamba clean -a -q -y && \
    rm ${HOME}/conda_dependencies.yaml

# install R packages not available in conda
COPY --chown=${NB_UID} install_r_packages.R ${HOME}/
RUN Rscript ${HOME}/install_r_packages.R && \
    rm ${HOME}/install_r_packages.R

COPY --chown=${NB_UID} tests ${HOME}/tests/
COPY --chown=${NB_UID} config.yaml ${HOME}/

WORKDIR ${HOME}
