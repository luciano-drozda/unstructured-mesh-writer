# Launcher of the long cluster runs (T18, T13 on the GPU). It runs in a job of the pipeline (1 CPU, 15 minutes).
# It copies the files to $WORK/batch_run and starts one batch job on the partition gpua30 for each line of batch_jobs.txt.
# A line has five fields: NAME SCRIPT MEMORY TIME CPUS, for example "t18_m t18_main.jl 96G 02:00:00 4".
# The batch job runs "julia SCRIPT NAME" and the script writes result_NAME.json.
# It prints one JSON line with the batch job numbers.
using Printf
const SOLVER_DIR = ENV["SOLVER_DIR"]
include(joinpath(SOLVER_DIR, "minijson.jl"))
work = ENV["WORK"]
run_dir = joinpath(work, "batch_run")
res = Dict{String,Any}("run_dir" => run_dir, "jobs" => Dict{String,Any}())
mkpath(run_dir)
for (root, dirs, files) in walkdir(SOLVER_DIR)
    for f in files
        f == "files.tgz" && continue
        src = joinpath(root, f)
        dst = joinpath(run_dir, relpath(src, SOLVER_DIR))
        mkpath(dirname(dst))
        cp(src, dst; force = true)
    end
end
res["files_copied"] = true
for line in eachline(joinpath(SOLVER_DIR, "batch_jobs.txt"))
    isempty(strip(line)) && continue
    name, mainFile, mem, tm, cpus = split(line)
    rm(joinpath(run_dir, "result_$(name).json"); force = true)
    script = joinpath(run_dir, "run_$(name).sh")
    write(script, """#!/bin/bash
cd $run_dir
export SOLVER_DIR=$run_dir
julia $run_dir/$mainFile $name > $run_dir/stdout_$(name).txt 2> $run_dir/stderr_$(name).txt
""")
    cmd = `sbatch --parsable --job-name=$name --partition=gpua30 --gres=gpu:a30:1 --cpus-per-task=$cpus --mem=$mem --time=$tm --output=$run_dir/slurm_$(name).out --error=$run_dir/slurm_$(name).err $script`
    out = try
        strip(read(pipeline(cmd; stderr = stdout), String))
    catch e
        "ERR " * sprint(showerror, e)
    end
    res["jobs"][name] = out
end
println(jsonval(res))
