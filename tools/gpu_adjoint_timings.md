# GPU adjoint timings, kuhn root (A30, Julia 1.11.9)

Date: 2026-11-28. Writer v0.0.38. STADE 0.6.0, `keep_push_pop = false`.
The adjoint call only. Best of two calls, in seconds. Compile time is not counted.

| n  | cells     | CPU adjoint | CUDA adjoint, old (push!/pop! on host) | CUDA adjoint, new (stack arrays) |
|----|-----------|-------------|----------------------------------------|----------------------------------|
| 10 | 6 000     | 0.00044     | 3.1                                    | 0.0149                           |
| 30 | 162 000   | 0.0147      | 83.8                                   | 0.253                            |
| 60 | 1 296 000 | 0.111       | not measured                           | 2.10                             |

CUDA and CPU adjoints agree to a relative difference of 9e-16 (n = 10), 1e-14 (n = 30) and 5e-14 (n = 60).

## Findings

1. Stack arrays instead of host push!/pop! make the CUDA adjoint about 200 to 330 times faster at the same size.
2. The CUDA adjoint is still 17 to 19 times slower than the CPU adjoint.
   Time grows linearly with the cell count (about 1.6 us per cell on the GPU, 0.09 us per cell on the CPU).
3. Cause: STADE runs the cell loop of `signed_measure_3d_kernel` (6*nx*ny*nz iterations) as ONE GPU thread
   (`cuda_serial_root_kuhn_volumes_b_19!` and `_b_20!`, `threads = 1`). The loop is not parallelized.
   The `stretch_positions_kernel` loops are also serial, but they are short (n iterations).
4. JACC: STADE leaves the same loop as a host loop with scalar reads from device arrays
   (`CUDA.@allowscalar` in the generated file). At n = 60 this does not finish in 5 minutes.
5. A first call of a new adjoint variant costs about 45 s of compilation at n = 10.

## Fix (v0.0.39, checked locally, not yet timed on the A30)

The cause of finding 3 is float temporaries. A float variable set inside a cell loop
(`ax`, `crossx`, `x0`, ...) makes STADE treat the loop as carrying a value between iterations.
STADE then saves the old value in a stack and runs the loop on one GPU thread.

`signed_measure_3d_kernel` and `signed_measure_2d_kernel` now write `meas[c]` as one expression of
`pts[...]` reads. The arithmetic order is the same, so `meas` is bit-identical.

Count of kernels in the CUDA adjoint port, per root, generated locally:

| Root | Serial kernels | Parallel kernels | What remains serial |
|------|----------------|------------------|---------------------|
| equilateral | 0 | 36 | nothing |
| gridsplit | 36 | 16 | `stretch_positions_kernel` only |
| kuhn | 54 | 19 | `stretch_positions_kernel` only |

`stretch_positions_kernel` is a true recurrence. Each of its loops runs n iterations, not one per cell.
Test suite: 3339 passed, 82 outputs identical to the references.

## Timed on the A30 with v0.0.39 (2026-11-29)

Kuhn root, adjoint call only, best of two calls, in seconds. Job adj-a30-sweep-6.

| n  | cells     | CPU     | CUDA before v0.0.39 | CUDA v0.0.39 | CUDA speed-up over CPU | Relative difference |
|----|-----------|---------|---------------------|--------------|------------------------|---------------------|
| 10 | 6 000     | 0.00049 | 0.0149              | 0.00103      | 0.5 (CUDA is 2 times slower) | 1.1e-15       |
| 30 | 162 000   | 0.0140  | 0.253               | 0.00131      | 11                     | 6.1e-15             |
| 60 | 1 296 000 | 0.110   | 2.10                | 0.00333      | 33                     | 1.7e-14             |

- At n = 60 the CUDA adjoint is 630 times faster than before v0.0.39.
- At n = 10 the run is limited by the launches of the 54 short serial kernels of `stretch_positions_kernel`.
- JACC and gridsplit were not timed.

## Primal and adjoint on the A30, CPU, CUDA and JACC (2026-11-29)

Writer v0.0.39. Jobs time-kuhn-2 and time-gridsplit-2. Best call in seconds. The primal is the
root function of the derivative file (`root_kuhn_volumes`, `root_gridsplit_areas`) and the adjoint is its `_b` function.
"x CPU" is the CPU time divided by the GPU time, so a value below 1 means the GPU is slower.

Kuhn (3-D, n x n x n divisions)

| n  | cells     | Backend | Primal  | x CPU | Adjoint | x CPU | Relative difference of the adjoint |
|----|-----------|---------|---------|-------|---------|-------|------------------------------------|
| 10 | 6 000     | CPU     | 0.00018 | 1     | 0.00046 | 1     | |
| 10 | 6 000     | CUDA    | 0.00020 | 0.88  | 0.00103 | 0.45  | 4.6e-16 |
| 10 | 6 000     | JACC    | 0.00062 | 0.28  | 0.00440 | 0.10  | 1.8e-15 |
| 30 | 162 000   | CPU     | 0.00461 | 1     | 0.01445 | 1     | |
| 30 | 162 000   | CUDA    | 0.00023 | 19.8  | 0.00135 | 10.7  | 2.2e-14 |
| 30 | 162 000   | JACC    | 0.00156 | 3.0   | 0.01061 | 1.4   | 1.7e-14 |
| 60 | 1 296 000 | CPU     | 0.03688 | 1     | 0.10997 | 1     | |
| 60 | 1 296 000 | CUDA    | 0.00043 | 85    | 0.00332 | 33    | 3.4e-14 |
| 60 | 1 296 000 | JACC    | 0.00292 | 12.6  | 0.02224 | 4.9   | 4.0e-14 |

Gridsplit (2-D, n x n divisions)

| n    | cells     | Backend | Primal  | x CPU | Adjoint | x CPU | Relative difference of the adjoint |
|------|-----------|---------|---------|-------|---------|-------|------------------------------------|
| 100  | 20 000    | CPU     | 0.00017 | 1     | 0.00050 | 1     | |
| 100  | 20 000    | CUDA    | 0.00016 | 1.08  | 0.00070 | 0.72  | 2.6e-14 |
| 100  | 20 000    | JACC    | 0.00261 | 0.06  | 0.02173 | 0.02  | 1.5e-14 |
| 300  | 180 000   | CPU     | 0.00147 | 1     | 0.00501 | 1     | |
| 300  | 180 000   | CUDA    | 0.00026 | 5.6   | 0.00105 | 4.8   | 4.4e-13 |
| 300  | 180 000   | JACC    | 0.00777 | 0.19  | 0.06297 | 0.08  | 4.0e-13 |
| 1000 | 2 000 000 | CPU     | 0.01684 | 1     | 0.05404 | 1     | |
| 1000 | 2 000 000 | CUDA    | 0.00087 | 19.4  | 0.00379 | 14.3  | 8.2e-14 |
| 1000 | 2 000 000 | JACC    | 0.02541 | 0.66  | 0.20868 | 0.26  | 1.2e-13 |

The primal results agree with the CPU to 2.4e-16 (relative). The first call of a GPU variant costs
5 to 29 s of compilation.

### JACC check: are the offloadable loops parallelized?

Checked locally on the generated JACC ports of the kuhn, gridsplit and equilateral roots.

- Every cell loop and point loop is a `JACC.parallel_for`: 1 launch per kernel in the primal and 2 in the adjoint.
  This includes `signed_measure_2d_kernel` and `signed_measure_3d_kernel`.
- The equilateral root has no host loop at all: 36 launches in the adjoint, 0 host loops, 0 scalar reads.
- The only host loops left are the loops of `stretch_positions_kernel` (a true recurrence).
  In the adjoint each of them reads device scalars one by one (`CUDA.@allowscalar`: 39 blocks in kuhn, 26 in gridsplit).
  In the primal they use one small glue kernel launch per iteration.

### Why JACC is slow for gridsplit

The JACC time grows with n, not with the cell count. For gridsplit, n grows 10 times
(100 to 1000) and the cell count grows 100 times. The JACC adjoint grows 9.6 times and the JACC primal grows 9.7 times.
The CUDA port runs the stretch loops as single-thread kernels, so a loop iteration costs a few instructions.
The JACC port pays one kernel launch or one device-to-host copy for each iteration.

## Closed-form `stretch_positions_kernel` on the A30 (v0.0.40, 2026-11-29)

The breakpoints now have a closed form (the sum of the first i widths is (ratio^i - 1) / (ratio - 1)),
so every loop of the kernel is independent. There are three branches, which keep the rounding error near 1e-16:
a first-order expansion for ratio within 1e-10 of 1, a sinh form for small n * log(ratio), and a power form for the rest.

Effect on the generated derivative:

- The adjoint stack shrinks. The branch stack of the kernel has 5 entries and does not depend on n.
- No host loop over `i` is left in the JACC port (kuhn 36 before, gridsplit 24 before).
- No serial kernel is left in the CUDA port, except one-off branch reads.
- The derivative agrees with central differences in all branches, including ratio = 1 exactly.

Job time-all-1, one job for both roots, 153 s in total. Best call in seconds. "x CPU" is the CPU time divided by the GPU time.

| Root | n | Cells | CUDA primal | x CPU | CUDA adjoint | x CPU | JACC primal | x CPU | JACC adjoint | x CPU |
|------|---|-------|-------------|-------|--------------|-------|-------------|-------|--------------|-------|
| kuhn | 10 | 6 000 | 0.00010 | 1.7 | 0.00077 | 0.57 | 0.00028 | 0.63 | 0.00158 | 0.28 |
| kuhn | 30 | 162 000 | 0.00015 | 31 | 0.00118 | 11.7 | 0.00037 | 12.8 | 0.00166 | 8.3 |
| kuhn | 60 | 1 296 000 | 0.00034 | 111 | 0.00309 | 35 | 0.00062 | 60 | 0.00376 | 28 |
| kuhn | 90 | 4 374 000 | 0.00083 | 151 | 0.00832 | 43 | 0.00114 | 111 | 0.00895 | 40 |
| gridsplit | 100 | 20 000 | 0.00008 | 2.1 | 0.00055 | 1.0 | 0.00024 | 0.74 | 0.00116 | 0.49 |
| gridsplit | 300 | 180 000 | 0.00013 | 11.8 | 0.00062 | 7.2 | 0.00031 | 4.8 | 0.00096 | 4.7 |
| gridsplit | 1000 | 2 000 000 | 0.00054 | 31 | 0.00225 | 22.6 | 0.00073 | 23 | 0.00238 | 21 |
| gridsplit | 2000 | 8 000 000 | 0.00147 | 72 | 0.00700 | 36 | 0.00168 | 63 | 0.00629 | 40 |

Before the closed form, at gridsplit n = 1000 the JACC primal took 0.0254 s and the JACC adjoint took 0.2087 s.
They now take 0.00073 s and 0.00238 s (35 times and 88 times faster).

Differences from the CPU: primal below 3e-15, adjoint below 1.1e-12 (relative). The adjoint values are sums over
millions of cells, so their rounding differences are larger than those of the primal.

Numerical change in the output: the breakpoints of a stretched mesh differ from the old running sum by at most
1.3e-15 (the closed form is the more accurate one for ratios near 1). Meshes with ratio 1 are bit-identical.
The regression test compares the float fields of the 5 configs with stretching with a relative tolerance of 1e-13.
All other fields are still compared bit by bit.

`stretching_ratio` must be greater than 0. The old code accepted any number.
A ratio such as 3.0 with n = 1000 overflows, as it did before.

## Next step

Time the full mesh program (with HDF5 output) on the GPU, and the JACC and CUDA ports of the other roots.
