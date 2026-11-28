#!/usr/bin/env julia
#=
Profile of the mesh programs (step 0 and step 0b of the GPU plan).

Usage:
    julia --project=. tools/kernel_profile.jl OUTDIR

The script writes one YAML file for each of the five mesh types into
OUTDIR, makes the mesh program of each with `writer_make_program`, and
runs it under the Julia sampling profiler. It prints the time of the
phases: the builder, the output of the files, and the share of the
computing kernels. It writes these files into OUTDIR:

    profile_<name>.csv   function,share for one mesh type
    profile_all.csv      function,share as the mean of the five types

The share of a function is the part of the samples that have the function
in their stack. The share is inclusive, so the shares of nested
functions add up to more than 100 %. The file profile_all.csv is the
input of `tools/kernel_audit.py --profile`.

The sizes of the meshes are in the table `cases` below. The environment
variable PROFILE_SECONDS sets the time that each case runs under the
profiler. The default is 15.
=#

using Profile
using Writer

const SECONDS = parse(Float64, get(ENV, "PROFILE_SECONDS", "15"))

# name, YAML text
cases = [
    ("gridsplit", "mesh_type: gridsplit\nbox_length: [2.0, 1.0]\nn_divisions: [300, 150]\nstretching_ratio: [1.1, 1.2]\n"),
    ("equilateral", "mesh_type: equilateral\nbox_length: [2.0, 1.0]\nn_divisions: [160, 100]\n"),
    ("kuhn", "mesh_type: kuhn\nbox_length: [1.0, 1.0, 1.0]\nn_divisions: [36, 36, 36]\n"),
    ("triangle", "mesh_type: triangle\nbox_length: [3.0, 1.0]\nobstacles:\n  - shape: circle\n    center: [1.0, 0.5]\n    radius: 0.2\n" *
                 "mesh_options:\n  mesh_size: 0.03\n  mesh_size_obstacle: 0.015\n"),
    ("tetra", "mesh_type: tetra\nbox_length: [2.0, 1.0, 1.0]\nobstacles:\n  - shape: sphere\n    center: [0.7, 0.5, 0.5]\n    radius: 0.2\n" *
              "mesh_options:\n  mesh_size: 0.16\n  mesh_size_obstacle: 0.08\n"),
]

outDir = isempty(ARGS) ? error("usage: kernel_profile.jl OUTDIR") : abspath(ARGS[1])
mkpath(outDir)

# Return the name of each function that has a frame in the program file.
function function_names(frames, programFile)
    names = Set{Symbol}()
    for fr in frames
        if endswith(String(fr.file), basename(programFile))
            push!(names, fr.func)
        end
    end
    return names
end

allShares = Dict{Symbol,Vector{Float64}}()
println(rpad("mesh type", 12), rpad("cells", 10), rpad("build s", 10), rpad("write s", 10), rpad("kernel share", 14), "runs")
for (name, yamlText) in cases
    yamlPath = joinpath(outDir, name * ".yaml")
    write(yamlPath, yamlText)
    program = redirect_stdout(devnull) do
        Writer.writer_make_program(yamlPath)[1]
    end
    mod = Module(:ProfileProgram)
    Base.include(mod, program)
    stem = joinpath(outDir, name)
    cfg = Base.invokelatest(mod._program_config)
    mt = cfg["mesh_type"]
    # time of the two phases, after one run that compiles the code
    redirect_stdout(devnull) do
        Base.invokelatest(mod.main, stem)
    end
    logBuf = IOBuffer()
    builder = getfield(mod, Symbol("_build_" * mt))
    tBuild = @elapsed res = Base.invokelatest(builder, logBuf, cfg)
    tWrite = @elapsed redirect_stdout(devnull) do
        Base.invokelatest(mod._write_level, logBuf, name * ".yaml", Base.invokelatest(mod._program_yaml), stem, cfg, res, nothing)
    end
    nCells = size(res.cells, 1)
    # profile of the whole program, repeated up to the time limit
    Profile.clear()
    Profile.init(n = 10^7, delay = 0.002)
    runs = 0
    t0 = time()
    while true
        Profile.@profile redirect_stdout(devnull) do
            Base.invokelatest(mod.main, stem)
        end
        runs += 1
        time() - t0 >= SECONDS && break
    end
    data, lidict = Profile.retrieve()
    counts = Dict{Symbol,Int}()
    total = 0
    kernelSamples = 0
    sample = UInt64[]
    function flush_sample!()
        isempty(sample) && return
        frames = Base.StackTraces.StackFrame[]
        for ip in sample
            haskey(lidict, ip) && append!(frames, lidict[ip])
        end
        names = function_names(frames, program)
        if !isempty(names)
            total += 1
            for n in names
                counts[n] = get(counts, n, 0) + 1
            end
            any(n -> endswith(String(n), "_kernel"), names) && (kernelSamples += 1)
        end
        empty!(sample)
    end
    for ip in data
        if ip == 0
            flush_sample!()
        else
            push!(sample, ip)
        end
    end
    flush_sample!()
    open(joinpath(outDir, "profile_$name.csv"), "w") do io
        println(io, "function,share")
        for (n, c) in sort(collect(counts), by = x -> -x[2])
            println(io, n, ",", c / max(total, 1))
            push!(get!(allShares, n, Float64[]), c / max(total, 1))
        end
    end
    println(rpad(name, 12), rpad(nCells, 10), rpad(round(tBuild, digits = 3), 10), rpad(round(tWrite, digits = 3), 10),
            rpad(string(round(100 * kernelSamples / max(total, 1), digits = 1), " %"), 14), runs)
end
open(joinpath(outDir, "profile_all.csv"), "w") do io
    println(io, "function,share")
    for (n, v) in sort(collect(allShares), by = x -> -sum(x[2]))
        println(io, n, ",", sum(v) / length(cases))
    end
end
println("profile files are in ", outDir)
