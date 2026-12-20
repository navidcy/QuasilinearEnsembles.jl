#!/bin/bash
# One-off setup, run on a Gadi login node (it needs internet):
#
#     cd /path/to/QuasilinearEnsembles.jl
#     bash gadi/setup.sh
#
# Installs juliaup and Julia 1.13 under /g/data/$PROJECT/$USER/qle, instantiates gadi/Project.toml,
# points CUDA.jl at Gadi's local toolkit and precompiles everything, so that jobs need no network.
set -euo pipefail
cd "$(dirname "$0")/.."
source gadi/env.sh

mkdir -p "${QLE_ROOT}"
if ! command -v juliaup >/dev/null; then
    curl -fsSL https://install.julialang.org | sh -s -- --yes --add-to-path=no --path "${QLE_ROOT}/juliaup"
fi
juliaup add 1.13 && juliaup default 1.13

julia --project=gadi -e '
    using Pkg
    Pkg.instantiate()
    using CUDA
    CUDA.set_runtime_version!(local_toolkit = true)   # writes gadi/LocalPreferences.toml
    Pkg.precompile()
'
echo "Setup done. Submit the smoke test with: qsub gadi/smoke_test.pbs"
