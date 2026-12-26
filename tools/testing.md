# Testing

Run every command from the root folder of the repository.

## Test suite

`julia --project=. test_writer.jl` runs the unit, config, end-to-end and gallery tests of the package `Writer`.
With `WRITER_REF_DIR=<folder>` it also compares the output with stored reference outputs bit by bit.
Make such a folder with `tools/run_writer_on_configs.sh <folder>`. It holds 82 outputs: 51 plain meshes and 31 hierarchy levels. The last full run had 4956 checks and no failure (2026-12-26, with the key `size_boxes`, 120 parts, 82 outputs compared, on 2 cores in about 72 minutes). See `tools/README.md` for the other tools.

The whole suite took 61 to 99 minutes on 2 cores in the full runs of v0.0.98 to v0.0.100. To run it in parallel, split it into parts. Each part holds the sections that depend on each other, and the parts run as separate Julia processes:

```
julia tools/split_suite.jl parts
WRITER_REF_DIR=<folder> tools/run_parts.sh parts 8
```

The runner prints the counts of each part and the total `passed: N   failed: M`. The total equals the total of `test_writer.jl`.

The split is made again from the test file each time, so a new test needs no change in the tools. The suite makes 120 parts. Two sections are split below the level of a section: "Hierarchy" item by item, and "Bodies on a wall (3-D)" by the statements of its block. The regression runs in 6 slices (`WRITER_REF_SLICE=i/6`).

On 2 cores the parts of v0.0.100 took about 99 minutes together. On a node of the partition `gpu` of the cluster (`cpu_parallel_v100`, 36 cores, job 2140762, v0.0.100) all 118 parts took 790 s (13 minutes) from the start of the first part to the end of the last, with no failure and 82 outputs compared. The longest part is "Bodies on a wall (2-D)" (784 s there). `tools/cluster_suite.py` makes the payload of that job. The cluster run skips 10 checks that need a second Julia with the project of the repo. The random tests count 12 more checks with Julia 1.11 than with Julia 1.10. So the cluster run of v0.0.100 has 4736 checks, and the sandbox run has 4734.

One rule is fixed in `tools/split_suite.jl`: the section "Generator" reads files of the section "End-to-end tests", so both are in one part. A part that fails for another missing file shows a link of this kind, and the list `FORCED` in the tool takes it.

The comparison is bit by bit, except for the float fields of the configs with `stretching_ratio`. These use a relative tolerance of 1e-13.

## Test solvers

The folder `solvers/` holds two small solvers that read the files of the writer like a user would. It exists only on the branch `claude`.
The kernels follow the house style of STADE, so a CUDA port comes from `solvers/make_ports.jl`.

- A diffusion solver (vertex-centered P1, Chebyshev multigrid on the writer hierarchy as a conjugate gradient preconditioner).
- A laminar flow solver (pressure correction, SUPG). `solvers/flow_design.md` describes it.

`julia --project=. solvers/test_solvers.jl` runs 174 checks (T01 to T09 and T17). `julia --project=. solvers/test_flow.jl` runs 47 checks (T11 to T16).
The cluster runs T13, T14, T16, T18, T19 and T20. T16 is a smoke run of a 3-D channel with layers and a Smagorinsky model (`solvers/cases/flow_channel3d.yaml`). `solvers/results.md` lists the measured numbers. It also records the writer defects that the solvers found (finding 9, fixed in v0.0.58 to v0.0.62) and the cylinder benchmark: when the time march runs to a change of 1e-8 or less, c_D and c_L converge into the published ranges (finding 12). `solvers/spike.md` and `solvers/flow_design.md` hold the design notes.
