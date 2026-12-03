# Main script of the render job. It makes the mesh files of the sphere gallery configs on the node.
# It draws them with ParaView (pvbatch and render.py). It prints one JSON line with the PNG files as base64 text.
using Base64
const SOLVER_DIR = ENV["SOLVER_DIR"]
include(joinpath(SOLVER_DIR, "minijson.jl"))
const PVBATCH = "/softs/visu/paraview/ParaView-6.1.0-RC1-MPI-Linux-Python3.12-x86_64/bin/pvbatch"
work = mktempdir()
res = Dict{String,Any}("julia" => string(VERSION), "host" => strip(read(`hostname`, String)))

# Make the mesh files of the config NAME in the folder work. The program of the writer is in programs/NAME.jl.
function make_mesh(name)
    cp(joinpath(SOLVER_DIR, "configs", name * ".yaml"), joinpath(work, name * ".yaml"))
    mod = Module(:Program)
    Base.include(mod, joinpath(SOLVER_DIR, "programs", name * ".jl"))
    redirect_stdout(devnull) do
        Base.invokelatest(mod.main, joinpath(work, name))
    end
end

# The commands that start pvbatch. The first has a clean environment, because the variables of Julia, MPI and SLURM
# make ParaView stop with an MPI error. The second also uses xvfb-run when the node has it.
function pv_commands(xdmf, extra)
    base = [PVBATCH, "--force-offscreen-rendering", joinpath(SOLVER_DIR, "render.py"), xdmf, extra...]
    clean = ["env", "-i", "HOME=" * work, "PATH=/usr/bin:/bin", "TMPDIR=" * work]
    return [Cmd([clean; base]), Cmd([clean; "xvfb-run"; "-a"; base])]
end

# Draw the xdmf files with render.py and return the PNG files as base64 text.
function render(files, extra)
    out = Dict{String,Any}()
    for f in files
        xdmf = joinpath(work, f * ".xdmf")
        png = joinpath(work, f * ".png")
        logs = String[]
        for cmd in pv_commands(xdmf, extra)
            proc = run(pipeline(ignorestatus(cmd); stdout = joinpath(work, "pv.log"), stderr = joinpath(work, "pv.err")))
            push!(logs, "exit " * string(proc.exitcode) * "\n" * read(joinpath(work, "pv.log"), String) * "\n--stderr--\n" * read(joinpath(work, "pv.err"), String))
            isfile(png) && break
        end
        out[f] = isfile(png) ? Dict{String,Any}("bytes" => filesize(png), "png" => base64encode(read(png))) :
                               Dict{String,Any}("error" => last(join(logs, "\n=====\n"), 2500))
    end
    return out
end

try
    make_mesh("hier_tetra_sphere")
    res["files_after_mesh"] = readdir(work)
    res["hier"] = render(["hier_tetra_sphere_L$k" for k in 0:2], ["700", "600"])
    make_mesh("layers_tetra_sphere")
    res["layers"] = render(["layers_tetra_sphere"], ["1600", "1000", "--clip-z", "--line-width=1"])
catch e
    res["error"] = first(sprint(showerror, e, catch_backtrace()), 2500)
end
res["files_end"] = readdir(work)
println(jsonval(res))
