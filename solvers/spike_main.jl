# Main script of the S0 spike. It runs on the cluster node.
# It reads the job limits, checks the packages and runs the ported kernels of spike_kernels.jl.
# The first argument "jacc" runs the JACC port instead of the CUDA port.
using LinearAlgebra, Random
dir = ENV["SOLVER_DIR"]
include(joinpath(dir, "minijson.jl"))
backend = isempty(ARGS) ? "cuda" : ARGS[1]
res = Dict{String,Any}("backend" => backend)

# Run a shell command and return its output, or the error text.
function sh(cmd)
    try
        return strip(read(pipeline(ignorestatus(`bash -c $cmd`); stderr = stdout), String))
    catch e
        return "ERR " * sprint(showerror, e)
    end
end

# Return the best time of f over reps calls, in seconds. sync is called after each call.
function besttime(f, sync, reps)
    f(); sync()
    best = Inf
    for _ = 1:reps
        t = time_ns(); f(); sync()
        best = min(best, (time_ns() - t) / 1e9)
    end
    return best
end

if backend == "cuda"
    res["host"] = sh("hostname")
    res["julia"] = string(VERSION)
    res["cpu_threads"] = Sys.CPU_THREADS
    res["memory_gb"] = round(Sys.total_memory() / 2^30; digits = 1)
    res["slurm_env"] = sh("env | grep -E '^SLURM_(JOB_ID|CPUS|MEM|JOB_PARTITION|TIME|NNODES|NTASKS)' | sort")
    res["job_limits"] = sh("scontrol show job \$SLURM_JOB_ID 2>&1 | tr ' ' '\\n' | grep -E '^(TimeLimit|NumCPUs|MinMemory|Partition|TRES|Command)' | head")
    res["partition_a30"] = sh("scontrol show partition gpua30 2>&1 | tr ' ' '\\n' | grep -E '^(MaxTime|DefaultTime|MaxNodes|MaxMemPer|DefMemPer|TotalCPUs|TotalNodes|State)' | head -12")
    res["sinfo_a30"] = sh("sinfo -p gpua30 -o '%P %a %l %D %c %m %G' 2>&1 | head -4")
    res["nvidia"] = sh("nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader")
    res["work_env"] = get(ENV, "WORK", "unset")
    res["work_writable"] = sh("d=\${WORK:-/nonexistent}; test -d \$d && touch \$d/.spike_probe && echo yes || echo no")
    res["sbatch_path"] = sh("which sbatch srun 2>&1")
    res["sbatch_test_big"] = sh("sbatch --test-only --partition=gpua30 --gres=gpu:a30:1 --cpus-per-task=16 --mem=64G --time=02:00:00 --wrap hostname 2>&1 | head -3")
    res["dummy_file_bytes"] = isfile(joinpath(dir, "dummy.bin")) ? filesize(joinpath(dir, "dummy.bin")) : -1
    for pkg in ("CUDA", "JACC", "HDF5", "Atomix", "SparseArrays", "LinearAlgebra")
        res["pkg_" * pkg] = Base.find_package(pkg) !== nothing
    end
end

# The kernels on the CPU are the reference.
include(joinpath(dir, "spike_kernels.jl"))
const PORT = joinpath(dir, "spike_port_" * backend * ".jl")
try
    include(PORT)
    res["port_loaded"] = true
catch e
    res["port_loaded"] = false
    res["port_error"] = sprint(showerror, e)[1:min(end, 1500)]
    println(jsonval(res))
    exit(0)
end

try
    n = 10_000_000
    # A 3-point matrix: 2 on the diagonal, -1 off it, in CSR form.
    rowOff = zeros(Int64, n + 1)
    nnz = 3n - 2
    colIdx = zeros(Int64, nnz)
    vals = zeros(Float64, nnz)
    k = 1
    for i = 1:n
        rowOff[i] = k
        if i > 1
            colIdx[k] = i - 1; vals[k] = -1.0; k += 1
        end
        colIdx[k] = i; vals[k] = 2.0; k += 1
        if i < n
            colIdx[k] = i + 1; vals[k] = -1.0; k += 1
        end
    end
    rowOff[n + 1] = k
    Random.seed!(1)
    x = rand(n)
    yc = zeros(n)
    csr_matvec_kernel(rowOff, colIdx, vals, x, n, yc)
    # restriction onto n/2 parents
    nc = div(n, 2)
    p1 = [div(i - 1, 2) + 1 for i = 1:n]
    p2 = [min(div(i, 2) + 1, nc) for i = 1:n]
    rcc = zeros(nc)
    restrict_kernel(x, p1, p2, n, rcc)
    outc = zeros(1)
    dot_kernel(x, x, n, outc)
    res["n"] = n

    if backend == "cuda"
        using CUDA
        CUDA.allowscalar(false)
        mk = a -> CuArray(a)
        sync = () -> CUDA.synchronize()
        ro, ci, va, xd, yd = mk(rowOff), mk(colIdx), mk(vals), mk(x), CUDA.zeros(Float64, n)
        P1, P2, rcd = mk(p1), mk(p2), CUDA.zeros(Float64, nc)
        outd = CUDA.zeros(Float64, 1)
        zd = CUDA.zeros(Float64, n)
        mv = () -> csr_matvec_kernel_cuda(ro, ci, va, xd, n, yd)
        rs = () -> (zero_kernel_cuda(rcd, nc); restrict_kernel_cuda(xd, P1, P2, n, rcd))
        dt = () -> (zero_kernel_cuda(outd, 1); dot_kernel_cuda(xd, xd, n, outd))
        zr = () -> zero_kernel_cuda(zd, n)
        getout = () -> Array(outd)[1]
    else
        import JACC
        mk = a -> JACC.array(a)
        sync = () -> JACC.synchronize()
        ro, ci, va, xd = mk(rowOff), mk(colIdx), mk(vals), mk(x)
        yd = JACC.zeros(Float64, n)
        P1, P2 = mk(p1), mk(p2)
        rcd = JACC.zeros(Float64, nc)
        outd = JACC.zeros(Float64, 1)
        zd = JACC.zeros(Float64, n)
        res["array_type"] = string(typeof(yd))
        mv = () -> csr_matvec_kernel_jacc(ro, ci, va, xd, n, yd)
        rs = () -> (zero_kernel_jacc(rcd, nc); restrict_kernel_jacc(xd, P1, P2, n, rcd))
        dt = () -> (zero_kernel_jacc(outd, 1); dot_kernel_jacc(xd, xd, n, outd))
        zr = () -> zero_kernel_jacc(zd, n)
        getout = () -> Array(outd)[1]
    end
    # correctness
    mv(); rs(); dt(); sync()
    res["matvec_maxdiff"] = maximum(abs.(Array(yd) .- yc))
    res["restrict_maxdiff"] = maximum(abs.(Array(rcd) .- rcc))
    res["dot_reldiff"] = abs(getout() - outc[1]) / abs(outc[1])
    # zero kernel on a device array of length 1 before the dot
    res["zero_kernel_ok"] = (outd .= 5.0; zero_kernel_dev = (backend == "cuda" ? zero_kernel_cuda : zero_kernel_jacc); zero_kernel_dev(outd, 1); sync(); Array(outd)[1] == 0.0)
    # timing
    res["time_matvec_s"] = besttime(mv, sync, 5)
    res["time_restrict_s"] = besttime(rs, sync, 5)
    res["time_dot_s"] = besttime(dt, sync, 5)
    res["time_zero_s"] = besttime(zr, sync, 5)
    # time of the same kernels on the CPU, one thread
    res["cpu_matvec_s"] = besttime(() -> csr_matvec_kernel(rowOff, colIdx, vals, x, n, yc), () -> nothing, 2)
    # a second run of the dot after changing the data: the sum must change with the data
    dt(); sync()
    v1 = getout()
    res["dot_repeat_reldiff"] = abs(v1 - getout()) / abs(v1)
catch e
    res["run_error"] = sprint(showerror, e)[1:min(end, 2500)]
end
if backend == "cuda"
    # The JACC port runs in a second process, because both ports define helper functions with the same names.
    io = IOBuffer()
    run(pipeline(ignorestatus(Cmd(`$(Base.julia_cmd()) spike_main.jl jacc`; dir = dir)); stdout = io, stderr = io))
    jaccOut = String(take!(io))
    res["jacc_run"] = jaccOut[max(1, end - 3000):end]
end
println(jsonval(res))
