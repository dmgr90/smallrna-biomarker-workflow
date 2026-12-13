FROM mambaorg/micromamba:latest

# Install all tools from environment.yml into the base environment
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean --all --yes

ARG MAMBA_DOCKERFILE_ACTIVATE=1
ENV PATH=/opt/conda/bin:$PATH

# The project folder is mounted here at run time: docker run -v "$PWD":/work
WORKDIR /work
