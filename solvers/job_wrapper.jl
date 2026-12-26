# Wrapper of a cluster job. make_job.py puts the constants TGZ_B64, MAIN and TIMEOUT in front of this text.
# The wrapper unpacks the files, runs the main script in a child process, and prints one JSON line.
using Base64

# Return a JSON string literal.
function jesc(s)
    s = replace(String(s), "\\" => "\\\\", "\"" => "\\\"", "\n" => "\\n", "\r" => "", "\t" => " ")
    return "\"" * s * "\""
end

# Return the last n characters of a text.
tail(x, n) = length(x) > n ? x[end-n+1:end] : x

dir = mktempdir()
write(joinpath(dir, "files.tgz"), base64decode(TGZ_B64))
run(`tar xzf $(joinpath(dir, "files.tgz")) -C $dir`)
logf = joinpath(dir, "child.log")
outf = joinpath(dir, "child.out")
env = copy(ENV)
env["SOLVER_DIR"] = dir
proc = run(pipeline(setenv(`$(Base.julia_cmd()) $(joinpath(dir, MAIN))`, env); stdout = outf, stderr = logf); wait = false)
t0 = time()
while process_running(proc) && time() - t0 < TIMEOUT
    sleep(2)
end
finished = !process_running(proc)
finished || kill(proc)
sleep(1)
logtext = isfile(logf) ? read(logf, String) : ""
outtext = isfile(outf) ? read(outf, String) : ""
lines = filter(!isempty, split(outtext, "\n"))
last = isempty(lines) ? "" : String(lines[end])
# A process that the system kills (for example out of memory) leaves no message. The signal tells it.
code = finished ? proc.exitcode : -1
sig = finished ? proc.termsignal : 0
println("{\"finished\": ", finished, ", \"exit_code\": ", code, ", \"signal\": ", sig, ", \"seconds\": ", round(time() - t0; digits = 1),
        ", \"log\": ", jesc(tail(logtext, 5000)), ", \"stdout_lines\": ", length(lines),
        ", \"child_json\": ", jesc(last), "}")
