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

## `_build_edge_registry` (v0.0.42)

The old version made a key for each pair of a cell and a local edge and sorted all keys with a stable merge sort.
The new version puts each pair into the bucket of the lower vertex of its edge, sorts each short bucket by
(higher vertex, position), and numbers the edges by their first position. The edge numbers, the edge table and
the cell-to-edge table are the same as before, entry by entry. A test compares the two versions on 300 random
meshes and on a kuhn mesh.

| Case | Old (s) | New (s) | Speed-up |
|---|---|---|---|
| kuhn 50 x 50 x 50 (750 000 tetrahedra), the function alone | 0.292 | 0.18 | 1.6 |
| gridsplit 1000 x 1000 (2 000 000 triangles), the function alone | 0.470 | 0.149 | 3.2 |
| kuhn n = 50, whole run with the default compression | 1.51 | 1.33 | 1.14 |
| gridsplit n = 1000, whole run with the default compression | 3.07 | 2.77 | 1.11 |

Phases of the new function on kuhn, in ms: lower and higher vertex 42, sort of the buckets 28,
final pass 25, fill 19, count 7, rank 7. No phase dominates, so a further gain needs a change of the data layout (for
example 32-bit integers), and it would be small. What is left in a run is the compressed write (see above), the
quality statistics, and the derived fields.
