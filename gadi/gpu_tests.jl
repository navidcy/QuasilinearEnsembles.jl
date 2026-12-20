# Run the package's test suite on a GPU. Used by gadi/smoke_test.pbs.
using CUDA
CUDA.versioninfo()
CUDA.functional() || error("CUDA is not functional on this node")
CUDA.allowscalar(false)

ENV["QLE_ARCH"] = "GPU"
include(joinpath(@__DIR__, "..", "test", "runtests.jl"))
