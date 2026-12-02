#!/bin/bash
# Starts the StructureMASST web server (Rust). It launches the Python compute
# worker (bin/compute_worker.py) itself, using the conda env's python.

source activate StructureMASST_env
# keep user site-packages (~/.local) out of the worker and of the LifeMASST runs
export PYTHONNOUSERSITE=1
export STRUCTUREMASST_PYTHON="$(which python)"
export PORT="${PORT:-5000}"
cd /app
exec structure-masst
