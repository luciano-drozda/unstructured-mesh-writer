# Make the STADE ports of the kernels of core.jl and flow.jl.
# Usage: julia --project=. solvers/make_ports.jl [cuda] [jacc]
# The files go to solvers/gen/. The file core_kernels.jl holds the kernel blocks of both files.
# The file core_kernels_<backend>.jl holds the ports.
using STADE
const SOLVERS = @__DIR__
# Return the kernel block of a file: the text between the two banner lines.
function kernel_block(file)
    text = read(joinpath(SOLVERS, file), String)
    a = first(findfirst("# computing kernels", text))
    b = first(findfirst("# end of computing kernels", text))
    return text[a:b - 1]
end
gen = joinpath(SOLVERS, "gen")
mkpath(gen)
stage1 = joinpath(gen, "core_kernels.jl")
write(stage1, kernel_block("core.jl") * "\n" * kernel_block("flow.jl"))
backends = isempty(ARGS) ? ["cuda"] : ARGS
for be in backends
    out = joinpath(gen, "core_kernels_$be.jl")
    f = be == "cuda" ? STADE.stade_cuda_file : be == "jacc" ? STADE.stade_jacc_file : error("unknown backend $be")
    f(stage1, out)
    println("wrote $out ($(filesize(out)) bytes)")
end
