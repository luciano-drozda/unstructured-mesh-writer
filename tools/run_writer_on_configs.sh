#!/bin/bash
# Generate the reference configs and run the package Writer on them.
# Usage: tools/run_writer_on_configs.sh OUTDIR
# OUTDIR gets the groups structured/, triangle/, tetra/, hierarchy/ and step/, each
# with one .yaml file per config, the .h5 and .xdmf files, and one log file
# per group. A config with a hierarchy gives one .h5 and one .xdmf file
# for each level (name_L0, name_L1, and so on).
# Use OUTDIR as WRITER_REF_DIR for test_writer.jl, or compare two such
# folders with tools/compare_h5.jl.
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
OUT=$1
rm -rf "$OUT"; mkdir -p "$OUT"
python3 "$HERE/gen_configs.py" "$OUT"
for g in structured triangle tetra hierarchy step; do
    # Generate the programs, then run each one in the environment of the project.
    julia --project="$HERE/.." -e 'using Writer
for p in writer_file(ARGS[1])
    run(`$(Base.julia_cmd()) --project=$(Base.active_project()) $p`)
end' "$OUT/$g" > "$OUT/$g.log" 2>&1 || echo "$g: exit $?"
done
