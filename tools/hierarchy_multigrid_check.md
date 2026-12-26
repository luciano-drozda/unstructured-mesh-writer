# The multigrid check of a mesh hierarchy

The script `hierarchy_multigrid_check.jl` tests that the levels of a mesh hierarchy work with geometric multigrid. It writes each test hierarchy to a temporary folder. Then it reads the level files with `load_hierarchy`, as a solver does, and uses only the stored arrays.

Run it from the root folder of the repository:

```
julia --project=. tools/hierarchy_multigrid_check.jl [NAME ...]
```

Without a name, the script runs all 19 test hierarchies. It exits with code 1 if a check fails.

If a name is unknown, the script prints it with the list of known names. Then it exits with code 1 and runs no check.

## The model problem

The script solves a Poisson problem with a source term of 1 and linear (P1) finite elements.

- The value is zero on the obstacles, on the step and on the box sides without periodicity.
- The vertices that are periodic images of each other are one unknown. The script finds them in `all_pairs`.
- A mesh without a zero value is periodic in every direction and has no obstacle or step. The Laplace matrix is then singular. The script adds a lumped mass matrix.

## The five checks

The script builds the prolongation matrix `P` from `fine_vertex_parents`. Each fine vertex gets the weight 0.5 from each of its two parents. A fine vertex that is also a coarse vertex has the same parent twice.

| Check | What must be true | Limit |
|---|---|---|
| 1. Linear functions | `P` copies a linear function from a level to the next finer level. Each row of `P` adds up to 1. | Error below 1e-12, row sums within 1e-14 of 1 |
| 2. Periodic images (periodic meshes only) | A periodic function is still periodic after `P`. | Jump below 1e-13 |
| 3. Galerkin product | `P' * A_fine * P` equals `A_coarse`, the stiffness matrix assembled on the coarse mesh. | Relative difference below 1e-12 |
| 4. Boundary parents | A fine vertex with a zero value has no free coarse vertex as parent. | Weight below 1e-14 |
| 5. V-cycle | A V(2,2)-cycle solves the model problem. | Factor below 0.7 |

Check 3 holds only when the coarse finite element space is inside the fine space. Thus it tests the nesting of the levels, the vertex order and the cell order together.

In check 5, the smoother is a Gauss-Seidel sweep: 2 forward sweeps before the coarse correction and 2 backward sweeps after it. Level 0 has a direct solve. The script runs 12 cycles from a zero start. The factor is the mean reduction of the residual in each of the last 10 cycles. A broken hierarchy gives a factor near 1.

## Results

These results are from v0.0.100. The run took 5 min 25 s on 2 CPU cores. All checks passed. The row `extruded_layers` is later. It comes from a run of that hierarchy alone, with all checks passed, and the table above the factors does not include it.

| Check | Largest value on all levels of all hierarchies |
|---|---|
| 1. Error of a linear function | 8.9e-16 |
| 1. Row sums, distance from 1 | 0 |
| 2. Jump between periodic images | 0 |
| 3. Relative difference of the Galerkin product | 1.1e-14 |
| 4. Weight of a free coarse parent | 0 |

The V-cycle factors are in the next table. The column heading is the number of levels finer than level 0. "Periodic" gives the periodic directions.

| Hierarchy | Dim. | Periodic | Finest cells | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|---|---|
| `triangle_circle` | 2 | none | 23552 | 0.08 | 0.11 | 0.12 | 0.15 |
| `triangle_step` | 2 | none | 13056 | 0.08 | 0.12 | 0.15 | |
| `triangle_periodic` | 2 | x, y | 9344 | 0.10 | 0.15 | 0.18 | |
| `gridsplit_step` | 2 | none | 3584 | 0.10 | 0.14 | 0.16 | |
| `gridsplit_stretched` | 2 | none | 6144 | 0.13 | 0.25 | 0.29 | 0.34 |
| `gridsplit_periodic_x` | 2 | x | 6144 | 0.08 | 0.10 | 0.11 | 0.12 |
| `kuhn_box` | 3 | none | 24576 | 0.06 | 0.16 | 0.21 | |
| `kuhn_step` | 3 | z | 21504 | 0.16 | 0.22 | | |
| `kuhn_periodic` | 3 | x, z | 24576 | 0.10 | 0.13 | 0.17 | |
| `kuhn_fully_periodic` | 3 | x, y, z | 24576 | 0.10 | 0.13 | 0.18 | |
| `tetra_sphere` | 3 | none | 368128 | 0.27 | 0.40 | 0.50 | |
| `tetra_periodic` | 3 | y, z | 64064 | 0.45 | 0.59 | | |
| `tetra_step` | 3 | none | 25088 | 0.13 | 0.24 | | |
| `tetra_step_periodic` | 3 | z | 26432 | 0.16 | 0.27 | | |
| `triangle_layers` | 2 | x | 33152 | 0.30 | 0.42 | 0.50 | |
| `triangle_step_layers` | 2 | none | 3872 | 0.38 | 0.55 | | |
| `tetra_layers` | 3 | x, z | 151808 | 0.38 | 0.56 | | |
| `tetra_step_layers` | 3 | z | 70784 | 0.42 | 0.66 | | |
| `extruded_layers` | 3 | x, z | 173568 | 0.44 | 0.55 | | |

## Limits of the V-cycle

The Gauss-Seidel sweep is a point smoother. Its factor depends on the mesh quality, and it can grow with the number of levels on unstructured 3-D meshes.

The last 5 hierarchies of the table have boundary layers. The aspect ratio of the layer cells does not change from one level to the next, and a point smoother converges more slowly when the aspect ratio is high. In an earlier test, `triangle_step_layers` had a first height of 0.02 on level 0. It gave the factor 0.73 with 3 levels, which is a failure. The config now uses 0.06. A solver for thin layers needs a line smoother or semi-coarsening.

## In the test suite

`test_writer.jl` runs the script on 11 of the hierarchies: `kuhn_box`, `gridsplit_stretched`, `gridsplit_step`, `kuhn_step`, `triangle_step`, `tetra_step`, `tetra_step_periodic`, `kuhn_periodic`, `triangle_periodic`, `kuhn_fully_periodic` and `extruded_layers`. The last one is an [extruded mesh](../README.md#extrusion-of-a-2-d-mesh) with boundary layers.
