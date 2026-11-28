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

## Next step

Time gridsplit, and check the JACC port of the kuhn adjoint.
