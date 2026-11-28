# Step 0: measured times (GPU plan)

Made with `tools/kernel_profile.jl` (profile and phases) and a timing script for STADE (see below). The machine has 2 CPU cores and no GPU. Each time is the second run of the code in one process, so it has no compile time.

## Phases of the mesh programs

| Mesh type | Cells | Build (s) | Write files (s) | Share of the kernels in the run time |
|---|---|---|---|---|
| gridsplit | 90 000 | 0.007 | 0.315 | 2.2 % |
| equilateral | 32 100 | 0.021 | 0.065 | 2.9 % |
| kuhn | 279 936 | 0.011 | 0.816 | 4.7 % |
| triangle | 13 490 | 0.020 | 0.081 | 4.7 % |
| tetra | 12 775 | 0.280 | 0.099 | 5.3 % |

The "write files" phase includes the edge tables, the quality statistics and the HDF5 output. The share of the kernels is the part of the profile samples that have a function with the name `*_kernel` in the stack.

What the profile shows (`tools/kernel_audit_profile.csv` is the mean of the five types):

- For the structured meshes, `write_hdf5` holds 68 % to 79 % of the samples. `_build_edge_registry` holds 8 % to 25 %.
- For the Delaunay meshes, the exact predicates dominate. For `tetra`, `_insphere_exact` holds about 44 % of the samples. The `_exp_*` functions that it calls hold up to 36 %.
- The computing kernels hold 2 % to 6 % of the samples. A GPU port of the kernels alone therefore cannot speed up a run by more than this share.

## STADE run times

The times include the compile time of the first call of each code path in the process. The first `stade_cuda_file` call took 19.7 s. The next calls took 0.4 s to 1.6 s.

| Mesh type | Lines of stage 1 of the root | Adjoint (s) | Tangent (s) | Kernels in the program | Lines of stage 1 of the kernels | `stade_cuda_file` (s) | `stade_jacc_file` (s) |
|---|---|---|---|---|---|---|---|
| gridsplit | 196 | 4.6 | 1.1 | 17 | 688 | 19.7 | 2.7 |
| equilateral | 206 | 0.6 | 0.2 | 14 | 611 | 0.4 | 0.0 |
| kuhn | 254 | 0.7 | 0.1 | 16 | 659 | 0.0 | 0.0 |
| triangle | 76 | 0.2 | 0.0 | 25 | 1017 | 1.6 | 0.1 |
| tetra | 86 | 0.0 | 0.0 | 22 | 803 | 1.6 | 0.1 |

Values of 0.0 are below 0.05 s. STADE gave the same output at each call, so the generator can skip a run when stage 1 has not changed.

## Kernel calls of a GPU program

A mock device counted the kernel calls of one run (see the test "mock device" in `test_writer.jl`). A `_dev_call` copies every array to the device and back at each call.

| Config | Kernel calls |
|---|---|
| gridsplit, kuhn, equilateral | 11 to 18 |
| hierarchy of gridsplit or kuhn | 38 to 52 |
| triangle (mesh size 0.25) | about 850 |
| tetra (mesh size 0.34) | about 30 600 |
| hierarchy of tetra | about 32 200 |

The Delaunay programs call small kernels many times. With the copy of all arrays at each call, such a program is slower on a GPU than on the CPU. Step 6 must keep the arrays on the device for these types, or must leave the Delaunay engine on the CPU.
