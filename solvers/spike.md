# Spike S0: STADE kernels and cluster limits

Date: 2026-12-03. Files: `spike_kernels.jl`, `spike_main.jl`. Run: jobs `spike1` to `spike4` on the A30 queue.

## Result

The three kernel patterns that the solvers need run on the A30 through STADE. They give the same answers as the CPU run of the same kernels.

| Kernel | Pattern | CUDA port | JACC port | One CPU thread |
|---|---|---|---|---|
| `csr_matvec_kernel` | One row for each thread, gather | 1.0 ms | 1.1 ms | 54 ms |
| `restrict_kernel` | Scatter-accumulate into two parents | 0.60 ms | 0.65 ms | not timed |
| `dot_kernel` | Sum into one fixed entry | 0.13 ms | 2.1 ms | not timed |
| `zero_kernel` | Vector fill | 0.13 ms | 0.15 ms | not timed |

The size is 10 million rows (30 million entries). The time is the best of 5 calls. The GPU is an NVIDIA A30 (24 GB). Julia is 1.11.9.

| Check | CUDA port | JACC port |
|---|---|---|
| Matrix-vector product, largest difference from CPU | 0 | 0 |
| Restriction, largest difference from CPU | 4.4e-16 | 4.4e-16 |
| Dot product, relative difference from CPU | 3.6e-14 | 3.5e-14 |
| Two runs of the dot product on the same data | identical | identical |

## Findings about STADE

- The CUDA port of `dot_kernel` sums inside each block and then does one atomic add for each block. This is why it is fast. The JACC port is 16 times slower for this kernel.
- A statement that sets `out[1] = 0.0` before the loop of a reduction does not appear in the port. The caller must set the sum to zero before the call. The kernel header says so. The solver calls `zero_kernel` first.
- The generated header lines run `Pkg.add` only for a package that the active project lacks. The packages CUDA, JACC and Atomix are present on the cluster, so no download happens.
- The port keeps the CPU name with a suffix: `name_cuda` and `name_jacc`. A device array of `Float64` or `Int64` goes in as it is. The ports of the two backends define helper functions with the same names, so one process loads one backend.
- `tools/check_style.py` now scans a whole file when the file has no banner lines.

## Findings about the cluster

| Item | Value |
|---|---|
| Time limit of a job from the pipeline | 15 minutes |
| CPUs and memory of a job from the pipeline | 1 CPU, 8000 MB |
| Partition `gpua30` | 7 nodes, 32 CPUs, 256 GB and 4 A30 each. The limit is 16 hours. |
| Packages | CUDA, JACC, Atomix, HDF5, LinearAlgebra and SparseArrays are present. There is no JSON package. |
| Size of a job script | 6 MB ran. The data go inside the script text. |
| `$WORK` | `/scratch/coop/drozda`. A job can write there. |
| `sbatch` inside a job | It exists. A test with 16 CPUs, 64 GB and 2 hours was accepted. |

Consequences for the plan:

- A job from the pipeline has 1 CPU, 8 GB of memory and 15 minutes. All tests with small and medium meshes fit. The solver drives the A30, so the CPU does little.
- A large mesh does not fit in 8 GB of host memory. Test T18 starts a larger job with `sbatch` from inside a job (package S3). Such a job asks for more CPUs, more memory and more time on the partition `gpua30`.
- The A30 has 24 GB. A mesh with 10 million vertices needs about 2.5 GB for the matrix. It fits.
