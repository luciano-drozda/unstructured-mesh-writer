# Large meshes: memory, time and limits

This note comes from `tools/measure_large.jl` and from a review of the 32-bit limits of the writer. The measurements ran in the sandbox of the development (2 cores, 7 GiB, Julia 1.10, one thread). The largest mesh had 2.7 million cells. The run at 10^8 cells is for the user machine (800 GB). See "Run on a large machine".

## Peak memory

The table shows the peak resident memory of the whole process after the last level (`Sys.maxrss`). The column "per cell" is the peak above the start of the script (0.45 GiB), divided by the cells of the finest level. The script holds one level and its parent level at the same time.

| Case | Cells at the finest level | Peak GiB | Per cell (bytes) |
|---|---|---|---|
| 2-D circle, 5 levels | 1 000 192 | 1.03 | 682 |
| 3-D sphere, 3 levels, mesh_size 0.3 | 552 384 | 0.89 | 963 |
| 3-D sphere, 3 levels, mesh_size 0.22 | 1 008 064 | 1.35 | 1016 |
| 3-D sphere with boundary layers, 3 levels | 2 729 664 | 2.59 | 865 |

The memory grows linearly with the cells. The writer uses these figures: 800 bytes for each triangle and 1150 bytes for each tetrahedron, above 0.5 GiB. The margin is 10 to 15 percent. For 10^8 tetrahedra the estimate is 107 GiB, and for 10^8 triangles it is 75 GiB. The garbage collector of Julia can raise the peak. A margin of 2 to 3 times is still far below 800 GB.

`hierarchy` logs the estimate before it refines. It stops with an error when the estimate is above the memory of the machine. It warns when the estimate is above half of it. `max_cells` is 10^8 by default. The cap of the key is 2^31 - 1.

## Time of the phases (3-D, 1 008 064 cells, deflate 2)

| Phase | Time |
|---|---|
| Delaunay mesher, level 0 with 15 751 cells | 7.8 s, with the compilation |
| Refinement 1 to 2 (126 008 to 1 008 064 cells) | 0.96 s |
| Edge registry | 0.3 s |
| Cell quality | 0.15 s |
| Boundary faces | 0.15 s |
| Whole level (all phases and the files) | 3.6 s |

The refinement is fast. The mesher of level 0 is the sequential part. A level 0 of 195 000 tetrahedra took 10.7 s, with the compilation. The plan for 10^8 cells at the finest level uses a level 0 of about 200 000 cells with 3 refinements, or 1.5 million cells with 2.

## HDF5 compression

3-D, 1 008 064 cells at the finest level. The time is the time of the whole level.

| `hdf5_deflate` | Time | File of the finest level |
|---|---|---|
| 0 | 0.86 s | 0.240 GiB |
| 2 (default) | 3.6 s | 0.052 GiB |
| 9 | 42.6 s | 0.048 GiB |

Level 9 makes the file only 8 percent smaller than level 2 and takes 12 times as long. The advice is to keep 2. A level of 0 gives a file 4.6 times as large and a faster write. Use 0 when the disk is fast and the files are short-lived. A linear scale gives 6 minutes at deflate 2 and 70 minutes at deflate 9 for 10^8 cells. The writer compresses with one thread.

## 32-bit limits

| Place | Limit | Result for 10^8 cells |
|---|---|---|
| Edge registry key (vertex below 2^31, position below 2^32) | 7.1 x 10^8 tetrahedra and 1.4 x 10^9 triangles | The writer stops with an error before the sort. |
| Boundary face key (two vertex numbers below 2^31) | 2.1 x 10^9 vertices | Checked in `_boundary_faces3`. |
| `max_cells` | 2^31 - 1 | Checked in the config. |
| `Int32` cell numbers in `_layer_min_volume_ratio` | 2^31 cells | Checked. |
| HDF5 chunk | 4 GiB | Fixed. Before, each dataset was one chunk. A dataset such as `cell_vertex_normal` of 10^8 tetrahedra has 9.6 GB and would have failed. Now a chunk has at most 256 MiB. |
| Marker, layer and cell number arrays | `Int32` values are small numbers | No problem. |

## Run on a large machine

1. Run `julia --project=. tools/measure_large.jl 3 0.07 4 /scratch/large layers` for a start. Increase the mesh size step by step. Use `top` to see the memory.
2. Choose the level 0 mesh size so that the finest level has about 10^8 cells. A level 0 of 195 000 cells with 4 levels gives about 10^8 cells.
3. Copy the table that the script prints. Check the memory against the estimate of the writer.
4. Run `tools/hierarchy_multigrid_check.jl` or the conformity checks of the tests on the level files of a smaller case.
