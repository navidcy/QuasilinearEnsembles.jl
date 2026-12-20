# Source this on Gadi (login node or inside a job): `source gadi/env.sh`.
#
# Julia and its depot live on /g/data, since $HOME is small and /scratch is purged.
# $PROJECT is set by Gadi to your default NCI project; override it before sourcing if needed.

export QLE_ROOT=/g/data/${PROJECT}/${USER}/qle
export JULIAUP_DEPOT_PATH=${QLE_ROOT}/juliaup
export JULIA_DEPOT_PATH=${QLE_ROOT}/julia-depot
export PATH=${QLE_ROOT}/juliaup/bin:${PATH}

# Use Gadi's CUDA toolkit instead of downloading one: compute nodes have no internet.
# Check `module avail cuda` and keep this in step with gadi/setup.sh.
module load cuda/12.6.2 2>/dev/null || module load cuda
export JULIA_CUDA_USE_COMPAT=false

export JULIA_NUM_THREADS=${PBS_NCPUS:-1}
