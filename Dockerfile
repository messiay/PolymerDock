# Use an official Micromamba base image
FROM mambaorg/micromamba:1.5.8

USER root

# Install system dependencies
RUN apt-get update && apt-get install -y --no-install-recommends \
    wget \
    curl \
    git \
    libglu1-mesa \
    libxi6 \
    libxrender1 \
    libxrandr2 \
    libxcursor1 \
    libxcomposite1 \
    libasound2 \
    libdbus-1-3 \
    libfontconfig1 \
    libxkbcommon0 \
    ca-certificates \
    && rm -rf /var/lib/apt/lists/*

# Install GNINA (statically linked Linux binary)
RUN wget --no-check-certificate -q https://github.com/gnina/gnina/releases/download/v1.0.3/gnina -O /usr/bin/gnina && \
    chmod +x /usr/bin/gnina

# Install AutoDock Vina
RUN wget --no-check-certificate -q https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/v1.2.5/vina_1.2.5_linux_x86_64 -O /usr/bin/vina && \
    chmod +x /usr/bin/vina

# Set up the work directory
WORKDIR /app

# Switch to mambauser to run micromamba installs in the base environment
USER $MAMBA_USER

# Install Python 3.10 and modeling dependencies sequentially to avoid OOM
RUN micromamba install -y -n base -c conda-forge \
    python=3.10 \
    rdkit \
    biopython \
    openmm \
    mdtraj \
    openbabel \
    && micromamba clean -afy

RUN micromamba install -y -n base -c conda-forge \
    openff-toolkit \
    && micromamba clean -afy

RUN micromamba install -y -n base -c conda-forge \
    openmmforcefields \
    && micromamba clean -afy

# Install the rest of the application requirements using pip in base env
RUN micromamba run -n base pip install --no-cache-dir \
    meeko \
    gemmi \
    pdbfixer \
    propka \
    fastapi \
    uvicorn \
    pydantic \
    matplotlib \
    pyyaml \
    pandas \
    scipy \
    numpy

# Copy application files as root to set ownership
USER root
COPY --chown=$MAMBA_USER:$MAMBA_USER . /app

# Switch back to mambauser for running the container
USER $MAMBA_USER

# Expose web app port
EXPOSE 8501

# Run the FastAPI application using micromamba environment runner
CMD ["micromamba", "run", "-n", "base", "uvicorn", "api:app", "--host", "0.0.0.0", "--port", "8501"]
