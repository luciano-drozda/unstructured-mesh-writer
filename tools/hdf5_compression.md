# HDF5 compression and the run time of a mesh program

Date: 2026-11-29. Writer v0.0.40. Machine: 2 CPU cores, no GPU. CPU program, no `gpu_backend`.
Each time is the best of 2 runs of `main(stem)` after a warm-up run in the same process. The program writes
every dataset with `create_dataset(...; chunk = size(out), deflate = 4)`. For each row, the text of the
generated program was changed in that one call. Cases: kuhn with 50 x 50 x 50 divisions (750 000 cells) and
gridsplit with 1000 x 1000 divisions (2 000 000 cells).

## Run time and file size

| Setting | kuhn main (s) | kuhn file (MiB) | gridsplit main (s) | gridsplit file (MiB) |
|---|---|---|---|---|
| no chunk, no compression | 0.79 to 0.83 | 173.8 | 1.69 to 1.70 | 389.2 |
| chunk, no compression | 0.94 | 173.8 | 1.67 | 389.3 |
| deflate 1 | 1.74 to 1.81 | 24.0 | 3.41 | 41.7 |
| deflate 4 (current) | 2.12 | 21.3 | 4.68 | 36.8 |
| deflate 9 | 63.9 | 18.0 | 157.9 | 35.7 |
| shuffle + deflate 1 | 1.66 | 4.1 | 3.08 | 7.4 |
| shuffle + deflate 2 | 1.38 | 3.6 | 3.29 | 6.8 |
| shuffle + deflate 4 | 1.77 | 2.3 | 4.18 | 4.9 |

## What this shows

- Compression is the largest single cost of a run. At the current setting it takes about 1.2 s of 2.1 s (kuhn) and
  3.0 s of 4.7 s (gridsplit), which is 57 % and 64 % of the time.
- Level 9 is not usable: it is 30 times slower than level 4 and saves 15 % of the file.
- The byte-shuffle filter makes the same compression better and not slower. `shuffle + deflate 4` is 17 % faster than
  the current setting on kuhn (1.77 s against 2.12 s), 11 % faster on gridsplit, and the file is 9 times smaller
  (2.3 MiB against 21.3 MiB, and 4.9 MiB against 36.8 MiB).
- `shuffle + deflate 1` or 2 is the best trade-off: 21 to 35 % faster than the current setting, and the file is
  still 5 to 6 times smaller than the current one.
- Without compression a run is 2.5 times faster, but the file is 8 to 10 times larger than with `deflate 4`.

## What is left without compression

Profile of the uncompressed run (kuhn, 0.8 s): `_write_level` 54 % (it holds `_build_edge_registry` 23 %,
`_cell_quality` 5 %, and the HDF5 calls 15 %), `_build_kuhn` 29 %. The mesh kernels (for example
`tet_dihedral_kernel`) hold 3 %. Gridsplit has the same shape: `_write_level` 59 %, `_build_edge_registry` 22 %, kernels 2 to 4 %.

## Change made (v0.0.41)

The config key `hdf5_deflate` (integer 0 to 9, default 2) sets the level. Level 0 writes no compression. A level above 0 uses
`shuffle = ()` and then `deflate = level`. The values in the datasets do not change, only the stored bytes.

## `_build_edge_registry` (v0.0.42 and v0.0.43)

The old version made a key for each pair of a cell and a local edge and sorted all keys with a stable merge sort.
The new version puts each pair into the bucket of the lower vertex of its edge, sorts each short bucket by
(higher vertex, position), and numbers the edges by their first position. The edge numbers, the edge table and
the cell-to-edge table are the same as before, entry by entry. A test compares the two versions on 300 random
meshes and on a kuhn mesh.

v0.0.43 removes the arrays of lower and higher vertices. The function now counts the bucket sizes in one pass
and packs the key (higher vertex, position) into one integer in a second pass. The array `rank` holds the first-appearance
marker and then the running sum. The function allocates 119 MiB on kuhn n = 50.

| Case | Old (s) | v0.0.43 (s) | Speed-up |
|---|---|---|---|
| kuhn 50 x 50 x 50 (750 000 tetrahedra), the function alone | 0.305 | 0.099 | 3.1 |
| gridsplit 1000 x 1000 (2 000 000 triangles), the function alone | 0.505 | 0.103 | 4.9 |

In a fresh process the first call is slower (0.14 s on kuhn) because of page faults on new memory, and a garbage
collection can add 0.08 s to one call.

## Quality statistics and derived fields (measured, no change made)

Times on kuhn n = 50 (750 000 tetrahedra, 132 651 points), best of three calls in one process, no compression:

| Step | Time (ms) | Allocated (MiB) |
|---|---|---|
| `tet_dihedral_kernel` | 44.5 | 0 |
| circumcenter kernel | 14.8 | 0 |
| quality kernel | 11.8 | 0 |
| `_cell_quality` as a whole (kernels and 10 work arrays) | 83.3 | 60.3 |
| `cell_vertex_normal_3d_kernel` | 9.3 | 0 |
| `zeros(nCells, 4, 3)` for the normals | 32.5 | 68.7 |
| `vertex_volume_kernel` | 14.1 | 0 |
| `_vertex_to_cell` | 19.2 | 26.9 |
| `cells .- 1` | 3.8 | 22.9 |

The computing is small. Inside a whole run, the same steps take longer: the phase of the quality statistics takes
about 200 ms and the phase of the normals about 64 ms. The extra time is the cost of new memory. The operating system
maps the pages of a large new array at the first write, and the garbage collector runs after large allocations. The
cost of the normals array (32.5 ms to make, 9.3 ms to fill) shows this.

Possible changes, none made:
- Reuse the work arrays of `_cell_quality` (`ids`, `hAt`, `sizeRatio`, the circumcenter arrays). This removes about 40 MiB
  and saves an estimated 10 to 20 ms of 900 ms.
- Write the normals into a buffer that the HDF5 writer reuses. This changes the program structure for a gain below 5 percent.

The kernels use the same code path on the CPU and the GPU, so a change here must keep the output bit for bit. The
estimated gains are too small for that risk, so v0.0.43 leaves these steps as they are.

## Boundary faces and periodic pairs (v0.0.44)

A 3-D mesh now has a table of boundary faces (`boundary/face_vertices`, `face_cell`, `face_markers`), and a mesh with
periodic axes has the edge pairs and the face pairs of the periodic sides. See the README, sections "Markers" and
"Periodic sides".

The cost on kuhn n = 50 (750 000 tetrahedra, 30 000 boundary faces), second run in a process, default compression:

| Step | Time (ms) |
|---|---|
| Find the boundary faces (`_boundary_faces3`) and their markers | 70 to 100 |
| Pair the edges and the faces of 3 periodic axes (7 600 edge pairs and 5 000 face pairs on one axis) | 11 |
| Whole run | about 1.6 s. The two steps add about 0.1 s |

The face search counts the faces of each cell in buckets of the lowest vertex, sorts each bucket, and keeps the faces whose
key occurs once. It does not use the vertex markers, so it finds every boundary face of any mesh. A search that skips the
cells with no marked vertex would be faster, but a vertex with a wrong marker would then hide a face. I did not build it.

Tests: 134 new checks (face set against an independent count, outward normals, closed surface, areas of the sides, the step
and a box obstacle, edge and face pairs for 5 periodic meshes, the warning for an edge with no image). The regression
against the reference outputs now accepts datasets that only the new file has. The old datasets stay bit-identical.

Periodic cell pairs (v0.0.45): a 3-D mesh takes the cells from `face_cell` of the face pairs. A 2-D mesh makes an array of the
cell of each edge from `cell_to_edge`, and only when an axis is periodic. The cost is below 1 ms for the meshes of the tests.
The tests have 41 more checks, 3530 in total.
