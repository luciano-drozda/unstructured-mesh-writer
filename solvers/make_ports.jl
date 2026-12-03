# Make the STADE ports of the kernels of core.jl. Usage: julia --project=. solvers/make_ports.jl [cuda] [jacc]
# The files go to solvers/gen/: core_kernels.jl (the kernel block) and core_kernels_<backend>.jl.
using STADE
const SOLVERS = @__DIR__
text = read(joinpath(SOLVERS, "core.jl"), String)
a = first(findfirst("# computing kernels", text))
b = first(findfirst("# end of computing kernels", text))
gen = joinpath(SOLVERS, "gen")
mkpath(gen)
stage1 = joinpath(gen, "core_kernels.jl")
write(stage1, text[a:b - 1])
backends = isempty(ARGS) ? ["cuda"] : ARGS
for be in backends
    out = joinpath(gen, "core_kernels_$be.jl")
    f = be == "cuda" ? STADE.stade_cuda_file : be == "jacc" ? STADE.stade_jacc_file : error("unknown backend $be")
    f(stage1, out)
    println("wrote $out ($(filesize(out)) bytes)")
end
