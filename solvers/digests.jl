# Print the digests (test T19) of the meshes of the named configs, made in this sandbox, as one JSON line.
# Usage: julia --project=. solvers/digests.jl NAME [NAME ...]
using Writer, Printf, Random
const SOLVERS = @__DIR__
const REPO = dirname(SOLVERS)
include(joinpath(SOLVERS, "core.jl"))
include(joinpath(SOLVERS, "diffusion.jl"))
include(joinpath(SOLVERS, "common.jl"))
include(joinpath(SOLVERS, "minijson.jl"))
out = Dict{String,Any}()
for name in ARGS
    out[name] = mesh_digest(getmeshes(name)[end])
end
println(jsonval(out))
