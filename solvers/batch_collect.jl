# Collector of the long cluster runs. It runs in a job of the pipeline.
# It prints the queue state of the batch jobs. For each name it prints the text of result_NAME.json, if the file exists.
# It also prints the first lines of the error output of the job.
const SOLVER_DIR = ENV["SOLVER_DIR"]
include(joinpath(SOLVER_DIR, "minijson.jl"))
run_dir = joinpath(ENV["WORK"], "batch_run")
res = Dict{String,Any}()
res["squeue"] = try strip(read(pipeline(`squeue --me -o "%i %j %T %M %R"`; stderr = stdout), String)) catch e "ERR" end
for name in split(strip(read(joinpath(SOLVER_DIR, "batch_names.txt"), String)))
    d = Dict{String,Any}()
    f = joinpath(run_dir, "result_$(name).json")
    d["result"] = isfile(f) ? read(f, String) : "none"
    for (key, fn) in (("stderr", "stderr_$(name).txt"), ("slurm_err", "slurm_$(name).err"))
        p = joinpath(run_dir, fn)
        txt = isfile(p) ? read(p, String) : ""
        # from the first error line on, because the warnings of CUDA come first
        i = findfirst("ERROR", txt)
        txt = i === nothing ? txt : txt[first(i):end]
        d[key] = length(txt) > 1800 ? txt[1:1800] : txt
    end
    res[name] = d
end
println(jsonval(res))
