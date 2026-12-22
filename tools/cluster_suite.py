#!/usr/bin/env python3
"""cluster_suite.py: make a job payload that runs the split test suite on a cluster node.

Usage: python3 tools/cluster_suite.py PARTSDIR OUT.json [--refs REFDIR] [--stade DIR] [--topology T]

PARTSDIR is the folder that tools/split_suite.jl wrote (without --include-writer).
OUT.json is the payload for the Slurm pipeline (the topology cpu_parallel_v100 by default).
--refs adds the reference outputs (the folder of WRITER_REF_DIR). --stade is the folder of
the package STADE (default: the newest one in ~/.julia/packages/STADE).

The job needs no network. It unpacks the package, the parts and STADE, loads the package
once (this compiles it), and then runs the parts with tools/run_parts.sh on all cores.
The tests that start a second Julia with the project of the repo are skipped: the standalone
run (WRITER_SKIP_STANDALONE) and the multigrid script (the script is not in the archive).
The job prints one JSON line with the total, the time of each part and the tails of the logs of failing parts.
"""
import base64, glob, io, json, os, sys, tarfile

SCRIPT = r'''
t0 = time()
w = mktempdir()
open(joinpath(w, "pk.b64"), "w") do io
    write(io, "@@B64@@")
end
run(setenv(`bash -c "base64 -d pk.b64 | tar xz"`; dir = w))
nproc = Sys.CPU_THREADS
env = copy(ENV)
env["JULIA_LOAD_PATH"] = "@:@v#.#:@stdlib:" * joinpath(w, "STADE") * ":" * joinpath(w, "pkg", "Writer")
env["WRITER_REPO"] = joinpath(w, "repo")
env["WRITER_SKIP_STANDALONE"] = "1"
isdir(joinpath(w, "ref")) && (env["WRITER_REF_DIR"] = joinpath(w, "ref"))
# Load the package once, so that the processes of the parts use the compiled code.
warm = joinpath(w, "warm.log")
okWarm = success(pipeline(setenv(`julia -e "using Writer"`, env; dir = w), stdout = warm, stderr = warm))
t1 = time()
out = joinpath(w, "run.log")
okRun = success(pipeline(setenv(`bash parts/run_parts.sh parts $nproc none`, env; dir = w), stdout = out, stderr = out))
t2 = time()
txt = read(out, String)
lines = split(txt, "\n")
times = String[]
for f in sort(glob_parts(w))
    d = replace(f, ".jl" => ".done")
    isfile(d) && push!(times, strip(read(d, String)))
end
fails = String[]
for l in lines
    m = match(r"^(part_\d+)\.jl: (NO RESULT|passed \d+ failed [1-9])", l)
    m === nothing && continue
    log = joinpath(w, "parts", m.captures[1] * ".log")
    tail = isfile(log) ? String(last(read(log, String), 1500)) : ""
    push!(fails, m.captures[1] * ": " * tail)
end
esc(s) = replace(replace(replace(string(s), "\\" => "\\\\"), "\"" => "\\\""), "\n" => "\\n")
summary = filter(l -> occursin(r"^(passed:|\d+ outputs compared)", l), lines)
print("{\"ok\": ", okWarm && okRun, ", \"nproc\": ", nproc, ", \"julia\": \"", VERSION, "\", \"warm_s\": ", round(t1 - t0, digits = 1),
      ", \"run_s\": ", round(t2 - t1, digits = 1), ", \"summary\": \"", esc(join(summary, " | ")), "\", \"part_lines\": \"", esc(join(filter(l -> startswith(l, "part_"), lines), " | ")),
      "\", \"times\": \"", esc(join(times, " | ")), "\", \"fails\": \"", esc(join(fails, " ||| ")), "\", \"warm_tail\": \"", esc(String(last(read(warm, String), 800))), "\"}\n")
'''
SCRIPT = SCRIPT.replace("sort(glob_parts(w))", "sort([joinpath(w, \"parts\", f) for f in readdir(joinpath(w, \"parts\")) if endswith(f, \".jl\")])")

def add_tree(tf, src, dst, skip=lambda p: False):
    for root, dirs, files in os.walk(src):
        for f in files:
            p = os.path.join(root, f)
            if skip(p):
                continue
            tf.add(p, arcname=os.path.join(dst, os.path.relpath(p, src)))

def main():
    args = sys.argv[1:]
    opt = {"--refs": None, "--stade": None, "--topology": "cpu_parallel_v100"}
    pos = []
    i = 0
    while i < len(args):
        if args[i] in opt:
            opt[args[i]] = args[i + 1]; i += 2
        else:
            pos.append(args[i]); i += 1
    parts, out = pos
    here = os.path.dirname(os.path.abspath(__file__))
    repo = os.path.dirname(here)
    stade = opt["--stade"]
    if stade is None:
        stade = sorted(glob.glob(os.path.expanduser("~/.julia/packages/STADE/*")), key=os.path.getmtime)[-1]
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tf:
        for f in ("Manifest.toml", "Project.toml", "src/Writer.jl"):
            tf.add(os.path.join(repo, f), arcname="repo/" + f)
        add_tree(tf, os.path.join(repo, "gallery"), "repo/gallery")
        tf.add(os.path.join(repo, "Project.toml"), arcname="pkg/Writer/Project.toml")
        tf.add(os.path.join(repo, "src", "Writer.jl"), arcname="pkg/Writer/src/Writer.jl")
        add_tree(tf, stade, "STADE", skip=lambda p: any(x in p for x in ("/.git/", "/test/", "/claude/", "/docs/")))
        for f in glob.glob(os.path.join(parts, "part_*.jl")):
            tf.add(f, arcname="parts/" + os.path.basename(f))
        tf.add(os.path.join(here, "run_parts.sh"), arcname="parts/run_parts.sh")
        if opt["--refs"]:
            add_tree(tf, opt["--refs"], "ref")
    b64 = base64.b64encode(buf.getvalue()).decode()
    payload = {"input": {"_script": SCRIPT.replace("@@B64@@", b64), "_topology": opt["--topology"]}}
    with open(out, "w") as f:
        json.dump(payload, f)
    print("payload %s: %.1f MB (archive %.1f MB)" % (out, os.path.getsize(out) / 1e6, len(buf.getvalue()) / 1e6))

main()
