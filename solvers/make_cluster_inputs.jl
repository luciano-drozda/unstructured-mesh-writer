# Write the inputs of a cluster job: the mesh programs and the configs. Usage:
#   julia --project=. solvers/make_cluster_inputs.jl NAME [NAME ...]
# NAME is a config of the gallery or of solvers/cases. A name like lh_channel_fh0.04 is the
# config lh_channel with the first height 0.04. The files go to solvers/gen/programs/NAME.jl
# and solvers/gen/configs/NAME.yaml.
using Writer
const SOLVERS = @__DIR__
const REPO = dirname(SOLVERS)
gen = joinpath(SOLVERS, "gen")
mkpath(joinpath(gen, "programs")); mkpath(joinpath(gen, "configs"))
for name in ARGS
    m = match(r"^(.*)_fh([0-9.]+)$", name)
    base = m === nothing ? name : m.captures[1]
    src = isfile(joinpath(SOLVERS, "cases", base * ".yaml")) ? joinpath(SOLVERS, "cases", base * ".yaml") :
          joinpath(REPO, "gallery", base * ".yaml")
    text = read(src, String)
    m === nothing || (text = replace(text, r"first_height: [0-9.]+" => "first_height: $(m.captures[2])"))
    yf = joinpath(gen, "configs", name * ".yaml")
    write(yf, text)
    program = Writer.writer_make_program(yf)[1]
    cp(program, joinpath(gen, "programs", name * ".jl"); force = true)
    println("$name: program $(filesize(joinpath(gen, "programs", name * ".jl"))) bytes")
end
