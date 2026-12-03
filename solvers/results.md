# Results of the test solvers

This file holds the measured numbers of the tests in `solver_test_plan.md`. The raw data of the cluster runs are in `solvers/results/`.

- Date of the runs: 2026-12-03.
- Writer versions: v0.0.55 (the sphere fix) for all numbers below.
- Sandbox: Julia 1.10.11, CPU. The tests T01 to T15 run there.
- Cluster node: `krakenngpu01`, one NVIDIA A30 (23.6 GB), 32 CPU threads, 251 GB memory, Julia 1.11.9.
- Test count: `test_solvers.jl` has 167 checks and `test_flow.jl` has 34 checks. All pass.

## How the runs were made

Pipeline jobs have 1 CPU, 8 GB and 15 minutes. The big runs need more. For these, a pipeline job started a second job with `sbatch` from inside the node (nested `sbatch`). The scripts are `batch_launch.jl` and `batch_collect.jl`. The second jobs ran with 64 GB, 4 CPUs and up to 4 hours.

The mesh program runs on the node. No mesh file travels from the sandbox to the node.

## Tests with an exact answer

| Test | What it checks | Result |
|---|---|---|
| T01 | Patch test, Dirichlet data, 14 meshes (2-D and 3-D, grids with stretching, step, layers) | Largest nodal error 1.4e-12. Limit 1e-8. |
| T02 | Patch test with Neumann data on a body or on box sides, 16 cases | Largest nodal error 4.8e-12. |
| T03 | Divergence theorem, lumped mass, vertex markers, 10 meshes | Largest error 3.1e-15. Limit 1e-12. |
| T04 | Periodic patch test, 3 meshes with layers | Nodal error 2.2e-11 at most. The periodic pair values differ by 0 (the 3-D sphere has a spread of 7.3e-12 between images). |
| T09 | Galerkin product `P' A_fine P = A_coarse`, 13 level pairs | Largest difference 5.7e-15. Limit 1e-12. |
| T10 | Stretched grids | Covered by T01 (patch test on `gridsplit` and `kuhn` with grading) and by T05 (order on `hier_gridsplit_stretched`). |
| T15 | Flux through the boundary against the integral of the divergence, 7 meshes | Difference 1.4e-17 to 1.7e-16 on the CPU. On the GPU 2.8e-17 and 5.6e-17 for two meshes. |
| T17 | First vertex row at the first height. See T07 below. | Passes. |

## Measurements

### T05: manufactured solution

Order of the L2 error from level to level. The expected value is 2.

| Hierarchy | Orders |
|---|---|
| `hier_triangle_circle` | 1.93, 1.98 |
| `hier_gridsplit_stretched` | 1.65, 1.87, 1.96 |
| `hier_kuhn` | 0.81, 1.63 |
| `hier_tetra_sphere` | 2.05, 2.04 |

The coarse levels of `hier_kuhn` have 27 and 125 vertices. Their order is pre-asymptotic. The test requires a falling error on every pair and an order of 1.6 or more on the finest pair.

### T06: wall distance from a Poisson solution

| Mesh | Median difference | Near the wall (distance < 0.15) |
|---|---|---|
| `lh_channel` | 0.46 % | 0.7 % (relative) |
| `layers_channel` | 0.68 % | 1.3 % (relative) |
| `lh_cylinder` | 8.3 % | 0.035 (absolute) |

The formula is exact for parallel plates. On the cylinder, the frozen polygon differs from the true circle. This is a property of the geometry, not an error of `wall_distance`.

### T07 and T17: layer data and y+

| Mesh (finest level) | First height | First vertex row at | Mean centroid distance / first height | y+ of the first row |
|---|---|---|---|---|
| `lh_channel` | 0.020 | 0.0200 | 0.50 | 3.60 |
| `lh_cylinder` | 0.020 | 0.0019 | 0.38 | 2.40 |
| `lh_tetra` | 0.050 | 0.0500 | 0.50 | 18.00 |

On the cylinder the first row is at 0.0019 and not at 0.020. The hierarchy rule gives level 0 the value 2^(levels-1) times the first height, and the wall of the curved body is a polygon. The check on the cylinder uses the centroid ratio only.

### T08: multigrid on layers with growing aspect ratio

Chebyshev multigrid as a preconditioner for conjugate gradients. The point smoother is weak on thin cells.

| Mesh | First height | Aspect ratio | Iterations | Factor |
|---|---|---|---|---|
| `lh_channel` | 0.050 | 2.2 | 8 | 0.048 |
| `lh_channel` | 0.025 | 8.1 | 18 | 0.263 |
| `lh_channel` | 0.013 | 16 | 21 | 0.328 |
| `lh_channel` | 0.005 | 40 | 29 | 0.434 |
| `lh_channel` | 0.003 | 80 | 32 | 0.486 |
| `lh_tetra` | 0.080 | 3.6 | 9 | 0.072 |
| `lh_tetra` | 0.050 | 5.1 | 10 | 0.081 |
| `lh_tetra` | 0.025 | 10 | 11 | 0.114 |
| `lh_tetra` | 0.013 | 20 | 12 | 0.141 |

The cycle always converges. The iteration count rises with the aspect ratio.

## T18: large Poisson solve on the A30

Hierarchy of a sphere in a box, with layers. Smooth-solution error against the interpolated exact solution.

| Run | Levels | Finest vertices | Finest cells | Mesh time | Setup | Solve (iterations) | One V-cycle | Peak host memory | GPU memory |
|---|---|---|---|---|---|---|---|---|---|
| `t18_s` | 4 | 674 862 | 3.95 M | 52 s | 24 s | 1.1 s (14) | 15 ms | 3.3 GB | 1.4 GB |
| `t18_m` | 5 | 11 334 146 | 67.3 M | 480 s | 38 s | 5.0 s (16) | 120 ms | 32.7 GB | 18.9 GB |

The mesh file of `t18_m` is 3.64 GB. Loading it takes 135 s. The convergence factor is 0.22 per cycle. The run fits in the memory of the A30.

## T19: mesh program on the node

The node ran 13 mesh programs of the gallery and of `solvers/cases`. The digests (counts, cell volume, point sum, cell checksum) equal the digests of the sandbox for all 13. The two machines use Julia 1.11.9 and 1.10.11. The first run of the sphere differed because of the random number generator. The writer now uses its own generator (SplitMix64), and the digests are equal.

## T20: GPU parity

Diffusion solver, CPU against GPU, relative difference of the solution:

| Case | Difference |
|---|---|
| 6 hierarchies (`hier_*`, `lh_*`) | 1.2e-15 to 3.5e-15 |
| 7 patch cases | 6e-17 to 2.6e-15 |
| Galerkin product on the GPU | 5e-16 to 4e-15 |

The iteration counts are equal on both backends in every case. The limit in the plan is 1e-10.

Flow solver, CPU against GPU, relative difference after a fixed number of steps:

| Case | Steps | Pressure | ux | uy |
|---|---|---|---|---|
| `flow_poiseuille2d_layers` level 0 | 20 | 7.5e-15 | 3.5e-16 | 1.8e-14 |
| level 1 | 20 | 3.9e-11 | 4.2e-14 | 1.2e-11 |
| level 2 | 20 | 2.6e-10 | 6.1e-14 | 3.6e-11 |
| `flow_poiseuille3d_layers` level 0 | 10 | 7.7e-15 | 7.9e-16 | 8.6e-15 |
| level 1 | 10 | 2.8e-14 | 1.2e-15 | 1.9e-14 |

The iteration counts of the momentum and pressure solves are equal on both backends. The differences grow with the iteration count because the dot products sum in a different order.

## T11 and T12: Poiseuille flow

The channel is periodic in x (and in z in 3-D). A body force drives it. Exact solution: u = f y (1 - y) / (2 nu).

| Case | Level | Vertices | Error of ux | Wall shear / exact | Force balance |
|---|---|---|---|---|---|
| 2-D, layers | 0 | 75 | 2.1e-2 | 1.00002 | 3.7e-5 |
| 2-D, layers | 1 | 266 | 6.6e-3 | 1.00000 | 1.6e-6 |
| 2-D, layers | 2 | 999 | 2.0e-3 | 0.99999 | 5.7e-6 |
| 2-D, plain | 0 | 63 | 2.3e-2 | 0.99887 | 6.3e-4 |
| 2-D, plain | 1 | 221 | 7.3e-3 | 0.99952 | 3.0e-4 |
| 2-D, plain | 2 | 825 | 2.1e-3 | 0.99973 | 1.8e-4 |
| 3-D, layers | 0 | 145 | 1.7e-1 | 0.99933 | 5.5e-4 |
| 3-D, layers | 1 | 821 | 5.5e-2 | 0.99973 | 2.3e-4 |
| 3-D, plain | 0 | 178 | 7.0e-2 | 0.99830 | 2.2e-3 |
| 3-D, plain | 1 | 1069 | 2.4e-2 | 0.99980 | 2.2e-4 |

The force balance column is the relative difference between the wall shear force and the body force. The error of the velocity falls by a factor of about 3 for each level (order about 1.6 in the mesh size). The wall shear is exact to 2e-3 or better. In 2-D, the layer meshes give a wall shear error of 2e-5 or less. The plain meshes give 1e-3 to 3e-4. In 3-D, the layer mesh has a larger velocity error than the plain mesh with the same level count (1.7e-1 and 5.5e-2 against 7.0e-2 and 2.4e-2). The cause was not analyzed.

## T13: flow around a cylinder (DFG 2D-1, Re = 20)

The reference values (Schaefer and Turek, 1996, Table 3) are c_D 5.57 to 5.59, c_L 0.0104 to 0.0110 and pressure difference 0.1172 to 0.1176. The run on the A30 uses `flow_dfg5` with 5 levels. The first heights of the finest level are 0.0015 and 0.001.

| Level | Vertices | Steps | Time | c_D | c_L | Pressure difference |
|---|---|---|---|---|---|---|
| 0 | 440 | 78 | 2 s | 6.3616 | -0.0239 | 0.11280 |
| 1 | 1 650 | 175 | 35 s | 5.9509 | -0.0046 | 0.11590 |
| 2 | 6 380 | 255 | 66 s | 5.6801 | 0.0083 | 0.11628 |
| 3 | 25 080 | 363 | 137 s | 5.5804 | 0.0136 | 0.11647 |
| 4 | 99 440 | 425 | 289 s | 5.5487 | 0.0149 | 0.11652 |

- c_D is inside the published range at level 3 (5.5804). Level 4 is 0.4 % below the lower value of the range.
- The pressure difference rises toward the published range. At level 4 it is 0.6 % to 0.9 % below it.
- c_L converges from below to a value that is above the published range (0.0149 against 0.0104 to 0.0110). The lift is a small difference of two large forces.
- The scheme uses P1 for velocity and pressure with SUPG and a pressure stabilization. The result is a plan-rule pass ("in the range, or converging toward it") for c_D and for the pressure difference. For c_L the error is 0.004 at level 4. This is not a pass of the plan rule. It is a finding.
- On the CPU, levels 0 and 1 give the same numbers as the GPU (differences 1e-15 relative).
- The sandbox test uses `flow_dfg` (3 levels, other first heights). The error of c_D falls on every level (11.1 %, 5.3 %, 1.2 %).

## T14: self-convergence

Richardson order from the last three levels. The drag of the 2-D step is not defined (no obstacle).

| Case | Levels (vertices) | Functional | Values | Order |
|---|---|---|---|---|
| `flow_step2d` | 286 / 1 073 / 4 153 / 16 337 | kinetic energy | 1.3876, 1.4631, 1.4830, 1.4880 | 1.98 |
| | | inlet pressure | -0.03017, -0.03276, -0.03388, -0.03408 | 2.44 |
| `flow_sphere_duct` | 1 085 / 7 695 / 57 464 | kinetic energy | 0.03950, 0.04660, 0.04932 | 1.38 |
| | | drag | 0.10169, 0.09848, 0.09731 | 1.46 |
| | | inlet pressure | 2.3366, 2.2210, 2.2218 | not defined |
| `flow_step3d` | 2 095 / 14 125 / 102 797 | not yet measured (the job was still running) | | |

On the sphere, the inlet pressure changes sign between the last two differences (-0.116, then +0.0007). The Richardson ratio is meaningless there. The difference between the two finest levels is small (0.03 %), so the functional has converged.

The order is about 2 for the smooth functionals of the 2-D step. The orders on the sphere are 1.4 and 1.5. The curved boundary can be the cause. This was not tested.

## Findings

1. **Multigrid and layers.** The point smoother needs more iterations as the aspect ratio rises. The count goes from 8 at ratio 2 to 32 at ratio 80 (T08). A line smoother or semi-coarsening is the next step if a solver needs it. This is a solver finding. It does not point to an error of the writer.
2. **Momentum solve on layers.** BiCGStab with Jacobi preconditioner needs 113 and 106 iterations for the two momentum solves of one step on level 2 of `flow_poiseuille2d_layers`. It needs 23 on level 0.
3. **Slow tail of the flow scheme.** The pressure drifts slowly in the pressure-correction scheme. The change per step is about 1e-6 for hundreds of steps. The tests stop at a change of 1e-6 (2e-5 for the Poiseuille cases with dt = 2).
4. **GPU speed of the flow solver.** The 2-D step takes 247 s and 337 s on levels 1 and 2 (1 073 and 4 153 vertices) on the A30. The sandbox takes 38 s and 181 s with one CPU thread. The cause was not analyzed. The diffusion solver is fast on the A30: one V-cycle takes 15 ms for 675 000 vertices. The DFG run with 99 440 vertices takes 289 s.
5. **Sphere random numbers (fixed in v0.0.55).** The jitter of the sphere surface used `MersenneTwister`. Its stream differs between Julia 1.10 and 1.11, so the same config gave different meshes on the sandbox and on the node. T19 found this. The writer now uses SplitMix64.
6. **Size guard.** The writer limit `max_cells` and the memory estimate work as designed. The estimate for 1 million cells is 1.6 GiB. For 100 million cells it is 107.6 GiB.
7. **Gallery images of the sphere.** The PNG files `hier_tetra_sphere_L*.png` and `layers_tetra_sphere.png` come from the sphere mesh before the fix. The sphere surface is different now. A new rendering needs ParaView on the cluster. This is not done.
8. **First height in hierarchies.** `first_height` is the value of the finest level. Level 0 has 2^(levels-1) times this value. A hierarchy with many levels can give layers that are too thick for the box or the body. The first heights of `flow_dfg5` are 0.0015 and 0.001 for this reason.
9. **Periodic directions need cells.** A periodic direction with one cell on level 0 gives an edge that joins a dof to itself. `build_adjacency` stops with an error. The 3-D step case first failed for this reason, and the config now uses `mesh_size` 0.2.

## Reproduce

Sandbox (Julia 1.10.11):

```bash
julia --project=. solvers/test_solvers.jl     # T01 to T09 and T17, 167 checks
julia --project=. solvers/test_flow.jl        # T11 to T15, 34 checks, 10 to 15 minutes
```

Cluster:

```bash
julia --project=. solvers/make_cluster_inputs.jl NAME [NAME ...]    # mesh programs and configs
python3 solvers/make_job.py --main solvers/batch_launch.jl ...      # see the header of make_job.py
```

The main files are `gpu_main.jl` (T20), `t18_main.jl` (T18), `digests.jl` (T19) and `flow_main.jl` (T13, T14, flow parity).
