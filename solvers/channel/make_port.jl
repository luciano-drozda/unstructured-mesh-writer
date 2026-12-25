# Make the STADE CUDA port of the kernels of kernels.jl.
# Usage: julia --project=. solvers/channel/make_port.jl
# The output is solvers/gen/channel_kernels_cuda.jl.
using STADE
const DIR = @__DIR__
text = read(joinpath(DIR, "kernels.jl"), String)
a = first(findfirst("\n# computing kernels", text))
b = first(findfirst("\n# end of computing kernels", text))
gen = joinpath(dirname(DIR), "gen")
mkpath(gen)
stage1 = joinpath(gen, "channel_kernels.jl")
write(stage1, text[a:b])
out = joinpath(gen, "channel_kernels_cuda.jl")
STADE.stade_cuda_file(stage1, out)
println("wrote $out ($(filesize(out)) bytes)")
