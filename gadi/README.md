# Running on NCI Gadi

1. On a login node, from the repository root: `bash gadi/setup.sh`. It installs Julia 1.13 and the
   package environment under `/g/data/$PROJECT/$USER/qle` and precompiles everything, because
   compute nodes have no internet. CUDA.jl uses Gadi's `cuda` module.
2. In `gadi/*.pbs`, replace `PROJECT_CODE` with your NCI project.
3. `qsub gadi/smoke_test.pbs`: runs the test suite on one V100 (`gpuvolta`).
4. `qsub gadi/scaling.pbs`: cost per time step on a Yin-Yang grid for panel Nφ = 64, 128, 256 and
   ensemble sizes N = 1, 4, 16, 64.
