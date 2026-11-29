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

## Triangle and tetra roots on the A30 (v0.0.40, 2026-11-29)

Local check of the CUDA and JACC ports: 0 serial kernels, 0 host loops, 0 scalar reads. Nothing needed a fix.
(The two `for` loops in the CUDA file are device-side block loops of the scale reduction.)
Job time-tritet-1. Best call in seconds. The mesh is a structured grid cut into triangles or tetrahedra.
The roots copy the points, scale them with a 2 or 3 entry array, and compute the signed measure.

| Root | n | Cells | CUDA primal | x CPU | CUDA adjoint | x CPU | JACC primal | x CPU | JACC adjoint | x CPU |
|------|---|-------|-------------|-------|--------------|-------|-------------|-------|--------------|-------|
| triangle | 100 | 20 000 | 0.00004 | 3.3 | 0.00012 | 4.8 | 0.00011 | 1.4 | 0.00027 | 2.2 |
| triangle | 400 | 320 000 | 0.00008 | 26 | 0.00053 | 18 | 0.00015 | 15 | 0.00101 | 9.2 |
| triangle | 1000 | 2 000 000 | 0.00038 | 36 | 0.00268 | 23 | 0.00036 | 38 | 0.00505 | 12 |
| triangle | 2000 | 8 000 000 | 0.00098 | 56 | 0.01014 | 25 | 0.00112 | 49 | 0.01952 | 13 |
| tetra | 10 | 6 000 | 0.00004 | 1.9 | 0.00011 | 2.0 | 0.00009 | 0.8 | 0.00025 | 0.9 |
| tetra | 30 | 162 000 | 0.00006 | 28 | 0.00043 | 13 | 0.00013 | 13 | 0.00062 | 8.9 |
| tetra | 60 | 1 296 000 | 0.00017 | 79 | 0.00207 | 21 | 0.00025 | 53 | 0.00293 | 15 |
| tetra | 90 | 4 374 000 | 0.00052 | 87 | 0.00682 | 23 | 0.00062 | 73 | 0.00943 | 16 |

The adjoint is 12 to 25 times faster than the CPU at the largest sizes. The JACC adjoint is about 2 times slower
than the CUDA adjoint here, because its reduction for the gradient of `scale` is less efficient.

Differences from the CPU: tetra primal 4e-16, adjoint below 5e-13. The triangle primal differs by up to 1.4e-11
(relative to the largest area) at n = 2000. This comes from the formula of `signed_measure_2d_kernel`, which subtracts
absolute coordinates. The cancellation grows as the cells get small (areas of 1e-6 against terms of 1e-3), and the GPU
uses fused multiply-add. The 3-D kernel uses edge vectors from the first vertex and is not affected.
A form with edge vectors, 0.5 * ((x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0)), would reduce this error, but it changes the output bits of all 2-D meshes.

## Full mesh programs on the A30 (v0.0.40, 2026-11-29)

Job time-prog-1. The program of a config with and without `gpu_backend`, run as `main(stem)`. Times after a warm-up run
(first call: 8 s for kuhn CPU, 28 s for kuhn CUDA, 9 s for kuhn JACC, 3 to 8 s for gridsplit). In seconds.
"Build" is `_build_kuhn` or `_build_gridsplit` (the mesh kernels). "Main" is the whole run. The rest of the run is
`_write_level`: the edge tables, the derived fields, the quality statistics, and the HDF5 file with `deflate = 4`.

| Root | n | Cells | Backend | Build | x CPU | Main | x CPU | Main minus build | Largest relative difference of the float outputs |
|------|---|-------|---------|-------|-------|------|-------|------------------|-----|
| kuhn | 10 | 6 000 | CPU | 0.0003 | 1 | 0.050 | 1 | 0.049 | |
| kuhn | 10 | 6 000 | CUDA | 0.0011 | 0.25 | 0.040 | 1.25 | 0.039 | 6.5e-16 |
| kuhn | 10 | 6 000 | JACC | 0.0014 | 0.20 | 0.041 | 1.22 | 0.039 | 6.5e-16 |
| kuhn | 30 | 162 000 | CPU | 0.0072 | 1 | 0.526 | 1 | 0.519 | |
| kuhn | 30 | 162 000 | CUDA | 0.0124 | 0.58 | 0.490 | 1.07 | 0.478 | 9.1e-16 |
| kuhn | 30 | 162 000 | JACC | 0.0091 | 0.80 | 0.491 | 1.07 | 0.482 | 9.1e-16 |
| kuhn | 50 | 750 000 | CPU | 0.0287 | 1 | 2.530 | 1 | 2.501 | |
| kuhn | 50 | 750 000 | CUDA | 0.0439 | 0.65 | 2.493 | 1.01 | 2.449 | 8.5e-16 |
| kuhn | 50 | 750 000 | JACC | 0.0401 | 0.72 | 2.442 | 1.04 | 2.402 | 1.1e-15 |
| gridsplit | 100 | 20 000 | CPU | 0.0003 | 1 | 0.062 | 1 | 0.062 | |
| gridsplit | 100 | 20 000 | CUDA | 0.0016 | 0.22 | 0.064 | 0.96 | 0.063 | 8.5e-15 |
| gridsplit | 100 | 20 000 | JACC | 0.0018 | 0.19 | 0.065 | 0.96 | 0.063 | 8.5e-15 |
| gridsplit | 400 | 320 000 | CPU | 0.0054 | 1 | 0.703 | 1 | 0.698 | |
| gridsplit | 400 | 320 000 | CUDA | 0.0145 | 0.37 | 0.716 | 0.98 | 0.702 | 3.5e-14 |
| gridsplit | 400 | 320 000 | JACC | 0.0148 | 0.36 | 0.716 | 0.98 | 0.702 | 3.5e-14 |
| gridsplit | 1000 | 2 000 000 | CPU | 0.0353 | 1 | 4.699 | 1 | 4.664 | |
| gridsplit | 1000 | 2 000 000 | CUDA | 0.1278 | 0.28 | 5.091 | 0.92 | 4.963 | 1.1e-13 |
| gridsplit | 1000 | 2 000 000 | JACC | 0.1065 | 0.33 | 5.058 | 0.93 | 4.952 | 1.1e-13 |

- The output files agree: no field other than a float differs, and the floats differ by 1e-13 at most.
- The whole run is 0.92 to 1.25 times the CPU time. The GPU port gives no useful gain for a mesh program.
- The mesh kernels are 0.6 to 3 % of the run. The GPU build is 1.2 to 5 times slower than the CPU build, because
  `_dev_call` copies every array to the device and back at each call, and the kernels do little work.
- More than 95 % of the run is in `_write_level`. A test rewrite of the same datasets without compression took
  0.06 s at kuhn n = 50 and 0.13 s at gridsplit n = 1000. So the compressed write (`deflate = 4`) and the edge tables
  hold the time. The profile in `step0_times.md` gives the HDF5 write 68 to 79 %.

## Next step

Measure the effect of the compression level on the run time (a `deflate` option in the config), and the share of
`_build_edge_registry`. The GPU port pays off for derivatives and repeated evaluations, not for the one-off mesh build.
