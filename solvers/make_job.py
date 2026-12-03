#!/usr/bin/env python3
"""Build the payload JSON of a cluster job.
Usage: make_job.py --main MAIN.jl --out PAYLOAD.json [--file PATH ...] [--timeout SECONDS]
The files go into one tar.gz that the job unpacks. MAIN.jl must also be in the list of files
(it is added when it is missing). The job runs MAIN.jl in a child process with the
environment variable SOLVER_DIR set to the folder of the files."""
import argparse, base64, io, json, os, tarfile

HERE = os.path.dirname(os.path.abspath(__file__))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--main", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--file", action="append", default=[])
    ap.add_argument("--timeout", type=int, default=3000)
    ap.add_argument("--topology", default="single_gpu")
    a = ap.parse_args()
    files = list(a.file)
    if a.main not in files:
        files.append(a.main)
    for extra in ("minijson.jl",):
        p = os.path.join(HERE, extra)
        if p not in files:
            files.append(p)
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tf:
        for f in files:
            tf.add(f, arcname=os.path.basename(f))
    b64 = base64.b64encode(buf.getvalue()).decode()
    wrapper = open(os.path.join(HERE, "job_wrapper.jl")).read()
    head = f'const TGZ_B64 = "{b64}"\nconst MAIN = "{os.path.basename(a.main)}"\nconst TIMEOUT = {a.timeout}\n'
    script = head + wrapper
    json.dump({"input": {"_script": script, "_topology": a.topology}}, open(a.out, "w"))
    print(f"payload {a.out}: {os.path.getsize(a.out)} bytes, {len(files)} files")

main()
