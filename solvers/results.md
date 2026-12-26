# Results of the test solvers

This file holds the measured numbers of the tests in `solver_test_plan.md`. The raw data of the cluster runs are in `solvers/results/`.

- Date of the runs: 2026-12-03.
- Writer versions: v0.0.62 (column order of the layer prisms by search, finding 9). The cylinder meshes of T13 are the same as with v0.0.60 (curved refinement, finding 11). The runs before this fix used v0.0.55 (the sphere fix), except the cylinder experiments of T13, which used v0.0.59. Solver code: v0.0.66 (cases `flow_sphere_duct4` and `flow_sphere_duct4p`). Before that v0.0.65 (Smagorinsky model, bulk control and the case `flow_channel3d`, see T16). `dfg_run` and `steady_case` have a tolerance ladder (finding 12). The dense coarse solve in the multigrid is from v0.0.57 (finding 4).
- Sandbox: Julia 1.10.11, CPU. The tests T01 to T15 run there.
- Cluster node: `krakenngpu01`, one NVIDIA A30 (23.6 GB), 32 CPU threads, 251 GB memory, Julia 1.11.9.
- Test count: `test_solvers.jl` has 174 checks and `test_flow.jl` has 47 checks. All pass.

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
| T09 | V-cycle with the dense coarse factor against conjugate gradients, 7 hierarchies | Largest relative difference 1.3e-15. Limit 1e-9. |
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

## T21: turbulent channel at Re_tau = 182 (2026-12-25)

This run uses the channel solver of `channel/` (see `channel/README.md`), not `flow.jl`. The box is 2 pi x 2 x pi, periodic in x and z. The reference is the DNS of Lee and Moser (2015) at Re_tau = 182.088. The limits were set before the first cluster run: friction Reynolds number and mean velocity U+ within 5 %, the peak of each Reynolds stress within 10 %. Each run goes from a disturbed start to t = 25 (in half heights over friction velocity) and takes statistics after t = 10.

| | Graded grid (route G) | Layer mesh (route L) | Graded grid, finer along x (check) |
|---|---|---|---|
| Config | `channel180_kuhn` | `channel180_layers` | `channel180_kuhn_x128` |
| Cells / unknowns | 6.19 M / 1.04 M | 3.26 M / 0.54 M | 8.26 M / 1.39 M |
| Spacing on the wall, in wall units | 11.9 (x), 6.0 (z) | about 9 | 8.9 (x), 6.0 (z) |
| Largest dihedral angle | 90 deg | 169 deg (core), 150 deg (layers) | 90 deg |
| Time step / steps | 1.0e-3 / 25 000 | 6.0e-4 / 41 667 | 8.0e-4 / 31 250 |
| Time per step on the A30 | 0.033 s | 0.019 s | 0.043 s |
| Friction Reynolds number | +1.1 % | +2.2 % | -0.1 % |
| U+, worst height | -2.4 % | -3.0 % | +1.6 % |
| Peak u'u'+ | +7.5 % | +9.0 % | +6.7 % |
| Peak v'v'+ | -4.8 % | +0.7 % | -3.7 % |
| Peak w'w'+ | **-11.4 %** | -8.1 % | **-12.2 %** |
| Peak -u'v'+ | +4.2 % | +8.1 % | +3.8 % |
| All limits met | no (w'w') | yes | no (w'w') |

Raw results: `results/channel180_*.json`. `channel/compare.py` prints the table and makes the plot from them.

- The layer mesh meets every limit. The graded grid misses the w'w' limit by 1.4 points.
- The finer spacing along x does not raise w'w'. The cause of the miss is not known. Spanwise spacing, the box size, the averaging time and the common diagonal of the Kuhn tetrahedra were not tested.
- The statistical error of the averages was not estimated.
- The layer mesh has slivers in its unstructured core. Its layer cells reach 150 deg. So this run does not test layers with the 166 to 173 deg that the extrusion trial of the plan gave.
- GPU parity: on small versions of both meshes, ten steps on the CPU and on the A30 differ by less than 1e-15 in velocity and 2e-13 in pressure.
- Three failures came before these runs. A consistent mass matrix with a lumped velocity correction made the pressure grow at every time step. The extrapolation weights (2, -1) limited the time step. The layer mesh became unbounded at a time step of 1.0e-3 and ran at 6.0e-4.

### Extruded meshes, route E (2026-12-26)

The same solver, box, limits, times and DNS, on 2-D triangle meshes with layers on both walls that the key `extrude` turned into tetrahedra. The first layer, the growth and the number of layers are those of route L. Both runs use a time step of 6.0e-4 and 41 667 steps.

| | Route E, 64 cells along z | Route E, 96 cells along z | Route L, for comparison |
|---|---|---|---|
| Config | `channel180_extruded` | `channel180_extruded_z96` | `channel180_layers` |
| Cells / unknowns | 3.12 M / 0.53 M | 4.68 M / 0.79 M | 3.26 M / 0.54 M |
| Spacing on the wall, in wall units | 9.0 (x), 8.9 (z) | 9.0 (x), 6.0 (z) | about 9 |
| Largest dihedral angle | 144 deg | 138 deg | 169 deg |
| Time per step on the A30 | 0.016 s | 0.023 s | 0.019 s |
| Friction Reynolds number | -1.2 % | -0.5 % | +2.2 % |
| U+, worst height | +4.8 % | +3.0 % | -3.0 % |
| Peak u'u'+ | **+16.2 %** | +5.7 % | +9.0 % |
| Peak v'v'+ | -6.1 % | -4.4 % | +0.7 % |
| Peak w'w'+ | **-14.0 %** | **-10.1 %** | -8.1 % |
| Peak -u'v'+ | +5.7 % | +3.4 % | +8.1 % |
| All limits met | no (u'u', w'w') | no (w'w') | yes |

- With the resolution of route L, the extruded mesh misses two limits. A finer span step brings every quantity closer to the DNS. Only w'w' stays out, by 0.1 point.
- So at equal cell count the extruded mesh is less accurate than route L in this test. A span step of 6 wall units needs 44 % more cells than route L.
- The first run was made before the second one was planned. The second run changes the number of cells along z and nothing else.
- The statistical error of the averages was not estimated. A miss of 0.1 point can be inside that error.
- The first 2-D mesh has a mean wall spacing of 9.0 wall units, with a range of 5.9 to 11.8. A finer spacing along x was not tested.
- GPU parity: on a small extruded mesh, ten steps on the CPU and on the A30 differ by less than 1e-15 in velocity and 2e-13 in pressure.
- Jobs 2142674 and 2142676.

## Periodic hill at Re = 5600 (2026-12-26)

The solver of `hill/` (see `hill/README.md`) on one extruded mesh, against the DNS of Xiao et al. (2020). The pass limits were committed before the first cluster run. The writer needed no change for the first run: the hill is a polygon that stands on the floor, with the crest moved to the middle of the box. A second run with a size box is at the end of this section, and it meets all limits.

| | |
|---|---|
| Mesh | `hill5600`: 11.54 M tetrahedra, 1.95 M unknowns, 128 cells along z, layers on floor, hill and top |
| First layer, core size, span step (in hill heights) | 0.003, 0.07, 0.035 |
| Largest dihedral angle | 142 deg |
| Time step / steps | 0.005 / 90 000, to t = 450. Statistics from t = 90, that is 40 passes of the flow |
| Time on the A30 | 0.056 s per step, 87 minutes for the job |

| Quantity | Run | Reference | Error | Limit |
|---|---|---|---|---|
| U, worst profile, root mean square | 0.041 | DNS | 0.041 | 0.05 |
| Peak u'u' | 0.131 | 0.108 | **+21 %** | 15 % |
| Peak v'v' | 0.072 | 0.056 | **+29 %** | 15 % |
| Peak w'w' | 0.077 | 0.081 | -4 % | 15 % |
| Peak -u'v' | 0.051 | 0.039 | **+31 %** | 15 % |
| Reattachment x/h | 4.50 | 4.83 (measured) | -7 % | 10 % |
| Separation x/h (not graded) | 0.29 | 0.27 (DNS) | | |

The reattachment of the DNS, found in the same way as in the run, is at 4.56. The LES of Breuer et al. (2009) gives 5.09.

- Three quantities meet their limits and three do not. The three misses are peaks in the shear layer just after the hill top.
- At x/h = 0.5, v'v' is 75 % above the DNS and -u'v' is 47 % above it. From x/h = 4 on, u'u', v'v' and -u'v' are within 7 % at each profile.
- A likely cause is the mesh there. The shear layer leaves the wall layers, which are 0.15 thick, and enters a core with a size of 0.07. The second run tests this.
- The DNS uses an immersed boundary on a Cartesian grid. On the windward side near the hill top, its velocity next to the wall is jagged, and the run gives about twice its value there. It is not known which is closer.
- The statistical error of the averages was not estimated. The mean force of the two halves of the averaging window differs by 3 %.
- GPU parity on the small mesh: ten steps differ by less than 4e-15 in velocity and 5e-13 in pressure.
- Raw result: `results/hill5600.json`. Jobs 2142684 (stopped by a call that the cluster CUDA lacks, after the parity check and one time step probe), 2142685 and 2142686.

### Second run: a size box behind the hill top

The config `hill5600_box` adds one size box (key `size_boxes`) from x/h = 0 to 2 and y = 0.55 to 1.25, with a target size of 0.035. The solver, the time step, the averaging window, the script `compare.py` and the pass limits are those of the first run. The median core edge in the box fell from 0.052 to 0.026 (2-D mesh).

| | First run | With the box |
|---|---|---|
| Tetrahedra | 11.54 M | 12.70 M (+10 %) |
| Largest dihedral angle | 142 deg | 147 deg |
| Time on the A30 | 0.056 s per step, 87 minutes | 0.061 s per step, 94 minutes |

| Quantity | Reference | First run | With the box | Limit |
|---|---|---|---|---|
| U, worst profile, root mean square | DNS | 0.041 | 0.030 | 0.05 |
| Peak u'u' | 0.108 | +21 % | +11 % | 15 % |
| Peak v'v' | 0.056 | +29 % | +14 % | 15 % |
| Peak w'w' | 0.081 | -4 % | -2 % | 15 % |
| Peak -u'v' | 0.039 | +31 % | +10 % | 15 % |
| Reattachment x/h | 4.83 (measured) | 4.50 | 4.52 | 10 % |
| Separation x/h (not graded) | 0.27 (DNS) | 0.29 | 0.27 | |

All limits are met. These facts limit what the result shows:

- The limits grade the largest value over all profiles. Some profiles are still further off. At x/h = 0.5, v'v' is 35 % above the DNS and -u'v' is 23 % above it. At x/h = 2, v'v' is 21 % and w'w' is 19 % above it.
- The peak of v'v' is 14.2 % high, so it meets its limit by a small margin. The statistical error of the averages was not estimated.
- Some profiles became worse. v'v' at x/h = 2 went from +10 % to +21 %, and w'w' at x/h = 6 to 8 rose by up to 11 %.
- This is one change on one mesh, not a grid convergence study.
- The mean force is 0.01071, 5 % above the first run. The two halves of the averaging window differ by 1 %.
- GPU parity on the small mesh: ten steps differ by less than 4e-15 in velocity and 9e-14 in pressure.
- Raw result: `results/hill5600_box.json`. Jobs 2142697 (check of the time step) and 2142715 (run). Job 2142697 ended without a result after its second time step probe. The likely cause is host memory, which was not confirmed.

## T18: large Poisson solve on the A30

Hierarchy of a sphere in a box, with layers. Smooth-solution error against the interpolated exact solution.

| Run | Levels | Finest vertices | Finest cells | Mesh time | Setup | Solve (iterations) | One V-cycle | Peak host memory | GPU memory |
|---|---|---|---|---|---|---|---|---|---|
| `t18_s` | 4 | 674 862 | 3.95 M | 52 s | 25 s | 1.4 s (14) | 8.8 ms | 3.3 GB | 1.4 GB |
| `t18_m` | 5 | 11 334 146 | 67.3 M | 479 s | 39 s | 5.3 s (16) | 116 ms | 32.7 GB | 18.7 GB |

Both runs were repeated after the dense coarse solve (finding 4). The first runs gave V-cycles of 15 ms and 120 ms. Only the small run gains, because the finest levels dominate the large run. The solve time of the small run did not fall (1.1 s before, 1.4 s after). The cause was not analyzed. The mesh file of `t18_m` is 3.64 GB. Loading it takes 135 s. The convergence factor is 0.22 per cycle. The run fits in the memory of the A30.

## T19: mesh program on the node

The node ran 13 mesh programs of the gallery and of `solvers/cases`. The digests (counts, cell volume, point sum, cell checksum) equal the digests of the sandbox for all 13. The two machines use Julia 1.11.9 and 1.10.11. The first run of the sphere differed because of the random number generator. The writer now uses its own generator (SplitMix64), and the digests are equal.

## T20: GPU parity

Diffusion solver, CPU against GPU, relative difference of the solution:

| Case | Difference |
|---|---|
| 6 hierarchies (`hier_*`, `lh_*`) | 1.4e-15 to 3.5e-15 |
| 7 patch cases | 6e-17 to 2.4e-15 |
| Galerkin product on the GPU | 5e-16 to 4e-15 |

The iteration counts are equal on both backends in every case. The limit in the plan is 1e-10.

Flow solver, CPU against GPU, relative difference after a fixed number of steps:

| Case | Steps | Pressure | ux | uy |
|---|---|---|---|---|
| `flow_poiseuille2d_layers` level 0 | 20 | 7.1e-15 | 2.7e-16 | 3.1e-14 |
| level 1 | 20 | 2.0e-11 | 2.3e-14 | 6.5e-12 |
| level 2 | 20 | 3.9e-10 | 1.6e-13 | 1.2e-10 |
| `flow_poiseuille3d_layers` level 0 | 10 | 6.2e-15 | 5.9e-16 | 7.6e-15 |
| level 1 | 10 | 3.5e-14 | 1.3e-15 | 1.9e-14 |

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
- The offset of c_L does not come from the stabilization or from the stopping rule (see the next table). It comes from the cylinder polygon (see the experiment after it).
- The scheme uses P1 for velocity and pressure with SUPG and a pressure stabilization. The result is a plan-rule pass ("in the range, or converging toward it") for c_D and for the pressure difference. For c_L the error is 0.004 at level 4. This is not a pass of the plan rule. It is a finding.
- On the CPU, levels 0 and 1 give the same numbers as the GPU (differences 1e-15 relative).
- The sandbox test uses `flow_dfg` (3 levels, other first heights). The error of c_D falls on every level (11.1 %, 5.3 %, 1.2 %).

### Experiment on c_L

Same case on the A30. One factor changes in each row. The three last columns are c_D, c_L and the pressure difference of the level.

| Variant | Level | c_D | c_L | Pressure difference |
|---|---|---|---|---|
| standard | 2 | 5.6801 | 0.00832 | 0.11628 |
| standard | 3 | 5.5804 | 0.01364 | 0.11647 |
| SUPG off | 2 | 5.6118 | 0.01157 | 0.11596 |
| SUPG off | 3 | 5.5609 | 0.01465 | 0.11637 |
| pressure stabilization off | 2 | 5.6221 | 0.01635 | 0.12174 |
| pressure stabilization off | 3 | 5.5647 | 0.01592 | 0.11823 |
| stopping change 1e-9 instead of 1e-6 | 2 | 5.6804 | 0.00834 | 0.11633 |

The tight stopping rule changes nothing on levels 0 to 2 at dt = 0.25 (agreement to 3 digits). This did not hold on the finer levels. See "Experiment on c_L: the gap and the stopping rule" below. There the slow tail is the main cause of the remaining gap. The SUPG term and the pressure stabilization change c_L by 0.001 to 0.003 on level 3, and c_L stays at 0.015 to 0.016. Both off gives no usable run: level 0 needs 5 365 steps and c_L is 0.15.

### Experiment on c_L: the cylinder polygon

The case `flow_dfg5` has a polygon with 24 vertices on the cylinder on all 5 levels. The reason is that a refined level keeps the polygon of level 0. The mesher puts the size 0.025 on the circle of the reduced domain, which has the radius 0.05 plus the layer thickness 0.0368. The area of the polygon is 1.14 % below the area of the circle. The cases `flow_dfg_b`, `_c` and `_d` have a finer polygon at level 0 and one level fewer for each halving of the size. The finest level of each case has the same size next to the cylinder as level 4 of `flow_dfg5` (0.0016), and the same layer thickness (the number of layers and the growth differ). Their far field is coarser. The cases `flow_dfg_e` and `flow_dfg_g` have a far field twice as fine. The runs are on the A30 (job `only_cl_polygon`, data in `results/cl_polygon.json` and `results/cl_polygon2.json`).

| Case | Cylinder vertices | Size in the far field | Level | Vertices | c_D | c_L | Pressure difference |
|---|---|---|---|---|---|---|---|
| `flow_dfg5` | 24 | 0.0075 | 4 | 99 440 | 5.5487 | 0.01490 | 0.11652 |
| `flow_dfg_e` | 57 | 0.0075 | 3 | 70 788 | 5.5723 | 0.01185 | 0.11651 |
| `flow_dfg_b` | 50 | 0.015 | 3 | 46 748 | 5.5710 | 0.00910 | 0.11640 |
| `flow_dfg_g` | 103 | 0.015 | 2 | 32 968 | 5.5820 | 0.00961 | 0.11639 |
| `flow_dfg_c` | 102 | 0.03 | 2 | 26 166 | 5.5843 | 0.00951 | 0.11647 |
| `flow_dfg_d` | 195 | 0.06 | 1 | 13 501 | 5.5974 | 0.00977 | 0.11621 |

- The polygon is the main cause of the c_L offset. `flow_dfg5` and `flow_dfg_e` differ in the polygon only (24 and 57 vertices, same size next to the cylinder, same far field). Their c_D differs by +0.42 %, and c_D of `flow_dfg_e` is inside the published range. Their c_L differs by -0.0031, and the pressure difference does not change.
- The P1 pair does not cause the offset. With the fine polygon, c_L of `flow_dfg_e` falls on the levels 1 to 3 (0.0278, 0.0158, 0.0118). The ratio of the last two differences is 3.0. This gives the limit 0.0099, near the lower end of the published range (0.0104 to 0.0110). The extrapolation from 3 levels is rough. The 24-gon gives the limit 0.0153 by the same method on its levels 2 to 4.
- The far field matters too. `flow_dfg_b` and `flow_dfg_e` have the same polygon class and the same size next to the cylinder. Their c_L is 0.0091 and 0.0118 when the far field is twice as coarse or as fine. So c_L needs a resolved wake, and a comparison with the published range needs both.
- For the plan rule of T13, c_D passes with the finer polygon. c_L is converging toward the published range with a limit about 5 % below it. This is not a full pass, but the earlier offset of +0.004 is gone.
- The real repair is in the writer: the midpoints of the boundary edges of a refined level move to the true circle. v0.0.60 does this with `boundary: projected` (next section).

### Experiment on c_L: curved refinement (`boundary: projected`)

The hierarchy option `boundary: projected` (v0.0.60) moves the midpoints of the refined edges of a circle onto it. Level 0 stays the same polygon. The two cases are `flow_dfg5` and `flow_dfg_e` with the option added (`flow_dfg5p` and `flow_dfg_ep`). The run is `only_cl_projected` in `solvers/flow_main.jl`, on the A30. The data are in `solvers/results/cl_projected.json`.

| Case | Level | Vertices | c_D | c_L | Pressure difference |
|---|---|---|---|---|---|
| `flow_dfg5p` (24 vertices at level 0) | 2 | 6 380 | 5.7143 | 0.00310 | 0.11694 |
| `flow_dfg5p` | 3 | 25 080 | 5.6126 | 0.00740 | 0.11670 |
| `flow_dfg5p` | 4 | 99 440 | 5.5717 | 0.00838 | 0.11631 |
| `flow_dfg_ep` (57 vertices at level 0) | 2 | 17 898 | 5.6237 | 0.01485 | 0.11700 |
| `flow_dfg_ep` | 3 | 70 788 | 5.5794 | 0.01086 | 0.11655 |

A fifth level confirms the trend. The case `flow_dfg_ep5` is `flow_dfg_ep` with 5 levels, so its finest level has 237 736 vertices and a polygon of 912 vertices. Its level 4 has the same first height as level 3 of `flow_dfg_ep`. The data are in `solvers/results/cl_projected2.json` (run `only_cl_projected2`, one A30, 5 minutes in all).

| Level | Vertices | c_D | c_L | Pressure difference | Steps |
|---|---|---|---|---|---|
| 0 | 1 021 | 6.0996 | 0.07102 | 0.11967 | 109 |
| 1 | 3 887 | 5.7715 | 0.03156 | 0.11912 | 245 |
| 2 | 15 154 | 5.6372 | 0.01665 | 0.11831 | 363 |
| 3 | 59 828 | 5.5922 | 0.01191 | 0.11717 | 260 |
| 4 | 237 736 | 5.5707 | 0.01043 | 0.11657 | 144 |

- The differences of c_L between levels are 0.0395, 0.0149, 0.0047 and 0.0015. The ratios are 2.65, 3.14 and 3.22, so the order is about 1.7 and rises slowly. The limit from the last 3 levels is 0.0098. With the ratio 4 (order 2) it is 0.0099.
- With the stopping change of 1e-6, c_L converges to about 0.0098 to 0.0099. This is 5 to 6 % below the lower end of the published range (0.0104 to 0.0110). The next subsection shows that this limit is biased low by the stopping rule. Level 4 itself (0.01043) is at the lower end. The value 0.01086 of `flow_dfg_ep` on level 3 was a point on the way down, not the limit.
- c_D converges to about 5.55 (ratio 2.1 of the last two differences). This is 0.4 % below the published range of 5.57 to 5.59. The pressure difference converges to about 0.1160, which is 1 % below 0.1172 to 0.1176.
- The three functionals converge from above to values slightly below the published ranges, with the largest relative offset in c_L. The polygon is no longer the cause. What remains is the scheme (P1 with the SUPG and pressure stabilization) and the far field. A test with a P2 pair, or a finer far field with the same wall resolution, is the next step if the plan requires c_L inside the range.

- With the fixed polygon, `flow_dfg5` gave c_L = 0.01490 and `flow_dfg_e` gave 0.01185 (table above). With the curved boundary, `flow_dfg_ep` gives c_L = 0.01086 on level 3. This is inside the published range of 0.0104 to 0.0110. Its c_D is 5.5794, inside 5.57 to 5.59. The pressure difference is 0.11655, which is 0.5 % below the published range of 0.1172 to 0.1176.
- `flow_dfg5p` has the same coarse far field as `flow_dfg5`. Its c_L is 0.00838 on level 4 and still rising (0.0031, 0.0074, 0.0084). Its c_D is 5.5717, inside the range. The coarse far field limits c_L here, as the earlier rows `flow_dfg_b` to `flow_dfg_d` show.
- The fixed polygon gave c_L above the range in both cases (0.01490 and 0.01185). The curved boundary gives 0.01086 for the fine far field on level 3 and 0.00838 for the coarse far field on level 4. The fifth level of the fine far field gives 0.01043 and an extrapolated limit of 0.0098. This agrees with the diagnosis: the polygon was the main cause of the offset, and the far field sets the rest.
- Level 0 of both cases is the same polygon as before, so the coarse levels of the multigrid are not more accurate. Only the fine levels follow the circle.
- Capture of the obstacle area in the 2-D test with a circle of radius 0.3 (222 cells at level 0): 94.03, 98.49, 99.62 and 99.90 percent at the levels 0 to 3. The error falls by 4 at each level. A sphere with boundary layers gives 96.6, 99.1 and 99.8 percent. A sphere without layers keeps the vertices that the mesher put inside the sphere at level 0, and gives 87.3, 90.3 and 91.0 percent.

### Experiment on c_L: the gap and the stopping rule

The finest level of `flow_dfg_ep5` gave c_L = 0.01043, and the limit of the levels 2 to 4 was 0.0098. Both are below the published range. The runs of this subsection look for the cause. All use `flow_dfg_ep5` on the A30 unless the table says otherwise. The data are in `solvers/results/cl_gap.json` (the runs `only_cl_*`) and `solvers/results/cl_converged.json` (the runs `only_conv_*`).

**Time step and stopping change.** The solver stops when the largest change of the velocity in one step is below `tol`. The change is not divided by dt. A smaller dt stops the run earlier, further from the steady state. The tail of the march is slow: the change falls by a factor of 10 in 1 000 to 2 000 steps.

| dt | Stopping change | Level | Steps | c_D | c_L | Pressure difference |
|---|---|---|---|---|---|---|
| 0.25 | 1e-6 | 3 | 260 | 5.5922 | 0.01191 | 0.11717 |
| 0.1 | 1e-6 | 3 | 197 | 5.5940 | 0.01209 | 0.11751 |
| 0.05 | 1e-6 | 3 | 318 | 5.5949 | 0.01223 | 0.11796 |
| 0.25 | 1e-9 | 3 | 7 096 | 5.5950 | 0.01225 | 0.11815 |
| 0.1 | 1e-9 | 3 | 3 462 | 5.5950 | 0.01225 | 0.11815 |
| 0.25 | 1e-6 | 4 | 144 | 5.5707 | 0.01043 | 0.11657 |
| 0.1 | 1e-6 | 4 | 174 | 5.5794 | 0.01070 | 0.11707 |
| 0.05 | 1e-6 | 4 | 318 | 5.5828 | 0.01094 | 0.11746 |
| 0.1 | 1e-9 | 4 | 6 727 | 5.5835 | 0.01104 | 0.11785 |

- The runs with the stopping change 1e-9 give the same numbers at dt = 0.25 and dt = 0.1 on level 3 (four digits). The runs with 1e-6 stop before the steady state. The stop at 1e-6 moves c_L by 1.3 % on level 3 and by 3 % on level 4 at dt = 0.1. It moves it by 3 % and 6 % at dt = 0.25.
- The steady state itself depends on dt on the coarse levels, because tau holds the term (2/dt)^2. The c_L of level 0 is 0.07197, 0.07110 and 0.07053 for dt = 0.1, 0.25 and 1. On level 1 it is 0.03154, 0.03159 and 0.03160 for the same dt. On level 2 it is 0.01671 (dt = 0.1) and 0.01672 (dt = 1). The dependence is gone on level 3. All tables below use dt = 0.1 on every level.
- The older statement that the tight rule changes nothing came from the levels 0 to 2 at dt = 0.25. There the run is near the steady state when the change falls below 1e-6.

**Tolerance ladder.** One run records the values at the first step below each stopping change (dt = 0.1, `flow_dfg_ep5`). The last row of each level is the run end.

| Level | Stopping change | Steps | c_D | c_L | Pressure difference |
|---|---|---|---|---|---|
| 3 | 1e-6 | 197 | 5.5940 | 0.01209 | 0.11751 |
| 3 | 1e-7 | 769 | 5.5949 | 0.01224 | 0.11802 |
| 3 | 1e-8 | 1 939 | 5.5950 | 0.01225 | 0.11814 |
| 3 | 1e-9 | 3 462 | 5.5950 | 0.01225 | 0.11815 |
| 4 | 1e-6 | 174 | 5.5794 | 0.01070 | 0.11707 |
| 4 | 1e-7 | 548 | 5.5826 | 0.01091 | 0.11742 |
| 4 | 1e-8 | 2 181 | 5.5834 | 0.01103 | 0.11774 |
| 4 | 1e-9 | 6 727 | 5.5835 | 0.01104 | 0.11785 |

- On level 4 the stop at 1e-7 leaves c_L 1.2 % low and the pressure difference 0.4 % low. The stop at 1e-8 leaves 0.1 % and 0.1 %. It needs one third of the steps of 1e-9. The runs below stop at 1e-9, and the far-field runs on level 4 of the fine far field stop at 1e-8.
- The fixed polygon (`flow_dfg5`) gives the same picture on level 4: c_L is 0.01521, 0.01567, 0.01573 for 1e-6, 1e-7, 1e-8.

**Converged values on all levels** (dt = 0.1, stopping change 1e-9).

| Level | Vertices | c_D | c_L | Pressure difference | Steps |
|---|---|---|---|---|---|
| 0 | 1 021 | 6.0991 | 0.07197 | 0.12011 | 293 |
| 1 | 3 887 | 5.7705 | 0.03154 | 0.11919 | 475 |
| 2 | 15 154 | 5.6373 | 0.01671 | 0.11867 | 1 410 |
| 3 | 59 828 | 5.5950 | 0.01225 | 0.11815 | 3 462 |
| 4 | 237 736 | 5.5835 | 0.01104 | 0.11785 | 6 727 |

- The differences of c_L are 0.0404, 0.0148, 0.0045 and 0.0012. The ratios are 2.7, 3.3 and 3.7. The limit from the last ratio is 0.0106, and from the ratio 4 it is 0.0106 too. This is inside the published range of 0.0104 to 0.0110. Level 4 itself (0.01104) is 0.4 % above the upper end.
- c_D converges to 5.579 (ratios 2.5, 3.2, 3.7), inside the range of 5.57 to 5.59.
- The differences of the pressure difference are -0.0009, -0.0005, -0.0005 and -0.0003. The limit is about 0.1174 to 0.1177. Level 4 (0.11785) is 0.2 % above the upper end of 0.1172 to 0.1176. This functional is not yet in its asymptotic range.
- So the gap of c_L of 5 to 6 % came from the stopping rule, not from the scheme. All three functionals converge into or at the published ranges.

**The polygon at converged state.** The same runs for the cylinder with the fixed 24-gon (`flow_dfg5`, coarse far field) and with the projected boundary (`flow_dfg5p`, same mesh at level 0).

| Level | `flow_dfg5` c_D | c_L | Pressure difference | `flow_dfg5p` c_D | c_L | Pressure difference |
|---|---|---|---|---|---|---|
| 0 | 6.3406 | -0.02033 | 0.11427 | 6.3406 | -0.02033 | 0.11427 |
| 1 | 5.9428 | -0.00409 | 0.11592 | 5.9721 | -0.00791 | 0.11647 |
| 2 | 5.6798 | 0.00836 | 0.11633 | 5.7139 | 0.00317 | 0.11699 |
| 3 | 5.5821 | 0.01400 | 0.11682 | 5.6170 | 0.00846 | 0.11718 |
| 4 | 5.5540 | 0.01573 | 0.11723 | 5.5892 | 0.01007 | 0.11732 |

- The fixed polygon converges to c_L about 0.0165 (ratio 3.3 of the last two differences). This is 50 % above the published range. So the polygon offset is real, and the earlier finding holds at converged state.
- The projected boundary rises from below (0.0032, 0.0085, 0.0101) and its far field is coarse. The values on level 3 of the 57-gon cases are 0.01280 (`flow_dfg_e`, fixed) and 0.01186 (`flow_dfg_ep`, projected). The coarser far fields give 0.01024 (`flow_dfg_b`, 50-gon, fixed) on level 3.

**Stabilization at converged state** (`flow_dfg_ep5`, stopping change 1e-9).

| Variant | Level | c_D | c_L | Pressure difference |
|---|---|---|---|---|
| standard | 3 | 5.5950 | 0.01225 | 0.11815 |
| SUPG off | 3 | 5.5858 | 0.01180 | 0.11809 |
| standard | 4 | 5.5835 | 0.01104 | 0.11785 |
| SUPG off | 4 | 5.5811 | 0.01092 | 0.11784 |

- SUPG changes c_L by 3.7 % on level 3 and by 1.1 % on level 4. It does not change the pressure difference. It is not the cause of the gap.
- With the pressure stabilization off, the run does not reach the steady state. After 20 000 steps on level 3 the change is 1e-8, c_L is 0.01174 and the pressure difference is 0.126, which is 7 % above the converged value. The pressure keeps drifting. The run on level 4 was cancelled. At the stopping change 1e-6 the same variant gave a pressure difference of 0.11749 (the table of the earlier run), so that value only shows an early stop.
- The earlier table with the stopping change 1e-6 (SUPG and pressure stabilization at 0.5, 0.25 and 0) changed c_L by 1.5 % or less on level 4. The converged runs agree with that for SUPG.

**Far field at converged state** (dt = 0.1). The far-field size of level 0 is 0.12 (`flow_dfg_ep5c`), 0.06 (`flow_dfg_ep5`) and 0.03 (`flow_dfg_ep5f`). The runs of the fine far field stop at 1e-8, the others at 1e-9.

| Level | Far field | Vertices | c_D | c_L | Pressure difference |
|---|---|---|---|---|---|
| 2 | coarse | 9 902 | 5.6420 | 0.00926 | 0.11791 |
| 2 | standard | 15 154 | 5.6373 | 0.01671 | 0.11867 |
| 2 | fine | 32 674 | 5.6393 | 0.01165 | 0.11877 |
| 3 | coarse | 39 052 | 5.5966 | 0.01017 | 0.11769 |
| 3 | standard | 59 828 | 5.5950 | 0.01225 | 0.11815 |
| 3 | fine | 129 588 | 5.5955 | 0.01087 | 0.11817 |
| 4 | coarse | 155 096 | 5.5839 | 0.01050 | 0.11759 |
| 4 | standard | 237 736 | 5.5835 | 0.01104 | 0.11785 |
| 4 | fine | 516 136 | 5.5836 | 0.01067 | 0.11775 |

- On level 4 the c_L of the coarse and the fine far field is 4.9 % and 3.4 % below the standard one. The c_D agrees to 0.01 %, and the pressure difference to 0.2 %. The three values are 0.0105 to 0.0110, so all are inside or at the published range.
- The effect has no direction: the standard far field gives the highest c_L on levels 2, 3 and 4. So it is not a resolution effect of the wake. The three meshes differ in the grading between the far field and the cylinder, and so in the cell sizes near it. The effect falls from 30 % to 45 % on level 2 to 11 % to 17 % on level 3 and 3 % to 5 % on level 4. It is a discretization error of the same size as the difference between the levels.

**An extrapolation rule failed (v0.0.63, removed in v0.0.64).** v0.0.63 added an option to `run_to_steady!` that stops when the estimated sum of the later changes is small. It estimates the rate of fall from the last 20 steps. On the fine levels a slow mode hides under the fast decay during the first 200 steps. The estimate then sees only the fast mode, and the run stopped after 174 to 183 steps with the same errors as the stop at 1e-6. The test on level 0 and the run on level 3 did not show this (the slow mode shows there). A check of the rate over two windows did not help, because the slow mode has no effect on the history before it shows. The option is removed. The tolerance ladder replaces it as the way to see how far a stopped run is from the steady state.

**Cluster use.** The jobs `only_cl_steady`, `_steady_fine`, `_steady_coarse` and `_steady_stab` were cancelled after 1.5 hours, when level 4 with the change 1e-9 was complete (v0.0.63). The ladder jobs `only_conv_a`, `_b`, `_ep5`, `_far_coarse`, `_far_fine`, `_supg0` and `_pstab0` ran to the end, except `only_conv_pstab0`, which was cancelled on level 4.

## T14: self-convergence

Richardson order from the last three levels. The drag of the 2-D step is not defined (no obstacle).

| Case | Levels (vertices) | Functional | Values | Order |
|---|---|---|---|---|
| `flow_step2d` | 286 / 1 073 / 4 153 / 16 337 | kinetic energy | 1.3876, 1.4631, 1.4830, 1.4880 | 1.98 |
| | | inlet pressure | -0.03017, -0.03276, -0.03388, -0.03408 | 2.44 |
| `flow_sphere_duct` | 1 085 / 7 695 / 57 464 | kinetic energy | 0.03950, 0.04660, 0.04932 | 1.38 |
| | | drag | 0.10169, 0.09848, 0.09731 | 1.46 |
| | | inlet pressure | 2.3366, 2.2210, 2.2218 | not defined |
| `flow_step3d` | 2 218 / 14 994 / 109 195 | kinetic energy | 0.14857, 0.16132, 0.16491 | 1.83 |
| | | inlet pressure | 0.50484, 0.51359, 0.51596 | 1.88 |

On the sphere, the inlet pressure changes sign between the last two differences (-0.116, then +0.0007). The Richardson ratio is meaningless there. The difference between the two finest levels was small (0.03 %) on three levels. A fourth level shows that the inlet pressure still changes (see "T14: the sphere on 4 levels").

The order is about 2 for the smooth functionals of the 2-D step. The orders on the sphere are 1.4 and 1.5 on three levels. They are 1.8 and 1.9 on the last three of four levels (see "T14: the sphere on 4 levels").
 
### T14 at converged state

The T14 runs stop at a change of 1e-6 with dt = 0.1. The c_L gap of T13 came from this stop, so the three cases ran again with the change 1e-9. The ladder records the values at 1e-6, 1e-7 and 1e-8 in the same run. The data are in `solvers/results/t14_t16_converged.json`.

| Case | Level | Vertices | Steps to 1e-9 | Kinetic energy (1e-6 / 1e-9) | Inlet pressure (1e-6 / 1e-9) | Drag (1e-6 / 1e-9) |
|---|---|---|---|---|---|---|
| `flow_step2d` | 3 | 16 337 | 1 460 | 1.488018 / 1.488020 | -0.034081 / -0.034082 | |
| `flow_step3d` | 2 | 109 195 | 3 265 | 0.164910 / 0.164911 | 0.515963 / 0.515974 | |
| `flow_sphere_duct` | 2 | 57 464 | 3 135 | 0.049322 / 0.049322 | 2.221756 / 2.221779 | 0.097315 / 0.097321 |

- The stop at 1e-6 changes the functionals on the finest levels by 2e-5 or less (relative). It changes the drag of the sphere by 6e-5. The coarser levels agree to 5 digits or better.
- The Richardson orders do not change: 1.98 and 2.44 (2-D step), 1.83 and 1.88 (3-D step), 1.38 and 1.46 (sphere). The inlet pressure of the sphere still changes sign between the last differences.
- So the table of T14 holds. The kinetic energy, the inlet pressure and the drag are global values that the slow tail changes little. The lift of the cylinder is a small difference of forces, and the slow tail changes it by 1 % to 6 %.
- The orders of 1.4 to 1.5 on the sphere are not an effect of the stop. They are not an effect of the curved boundary either. A fourth level gives 1.8 to 1.9 for both the fixed and the projected sphere (next subsection).
- Poiseuille (T11 and T12): runs with the change 1e-9 (600 steps at most) give errors of ux that differ by 2 % or less from the table above (for example 2.02e-2 against 2.05e-2 on level 0 in 2-D, 5.52e-2 against 5.52e-2 on level 1 in 3-D). The conclusions hold.

### T14: the sphere on 4 levels

The sphere in the duct (`flow_sphere_duct`) gave the orders 1.4 and 1.5 on three levels. The orders on the last three of four levels tell whether the first levels were not yet in the asymptotic range, or whether the fixed polyhedral sphere is the cause. The cases `flow_sphere_duct4` (`boundary: frozen`) and `flow_sphere_duct4p` (`boundary: projected`) have 4 hierarchy levels with the first height 0.005 on the finest level. Levels 0 to 2 are the same meshes as in `flow_sphere_duct` (1 085, 7 695 and 57 464 vertices). Level 3 has 442 974 vertices. The march uses dt = 0.1 and stops at the change 1e-8. The data are in `solvers/results/t14_sphere4.json`.

| Level | Vertices | Kinetic energy, frozen | Kinetic energy, projected | Drag, frozen | Drag, projected | Inlet pressure, frozen | Inlet pressure, projected |
|---|---|---|---|---|---|---|---|
| 0 | 1 085 | 0.039498 | 0.039498 | 0.101692 | 0.101692 | 2.33656 | 2.33656 |
| 1 | 7 695 | 0.046598 | 0.046608 | 0.098485 | 0.100225 | 2.22105 | 2.23330 |
| 2 | 57 464 | 0.049322 | 0.049337 | 0.097321 | 0.099569 | 2.22178 | 2.23767 |
| 3 | 442 974 | 0.050097 | 0.050115 | 0.097005 | 0.099394 | 2.22618 | 2.24308 |
| Steps on level 3 / seconds | | 6 162 / 9 451 | 5 011 / 7 526 | | | | |

- **Orders.** On the levels 1 to 3 the order of the kinetic energy is 1.81 for both variants (ratio 3.51). The order of the drag is 1.88 (frozen, ratio 3.69) and 1.91 (projected, ratio 3.76). On the levels 0 to 2 they were 1.38 and 1.46 (frozen). So the low orders came from the coarse levels, which are not yet in the asymptotic range. The projected boundary does not change the order.
- **Limits.** The Richardson limits of the kinetic energy are 0.05041 (frozen) and 0.05042 (projected), which differ by 0.04 %. The limits of the drag are 0.09689 (frozen) and 0.09933 (projected), which differ by 2.5 %.
- **Why the drag differs.** The fixed sphere keeps the polyhedron of level 0 on all levels (96.6 % of the sphere volume). The runs on finer meshes then converge to the flow around that polyhedron, with a lower drag. The projected sphere approaches the round sphere (96.6, 99.1 and 99.8 % of the volume on the levels 0 to 2 of the sphere test case of the README). The finest level of the fixed sphere is 2.4 % below the finest level of the projected one in the drag, and the Richardson step does not remove this gap. This is the same effect as the lift of the cylinder in T13 (finding 11).
- **Inlet pressure.** The mean pressure at the inlet does not converge in either variant. The differences between the levels 1 to 3 grow: +0.0007 and +0.0044 (frozen), +0.0044 and +0.0054 (projected). The cause is not known. The kinetic energy and the drag converge in the same runs. The pressure at the inlet is a boundary mean of a P1 field from the pressure correction, and it could depend on the outflow condition. This was not tested.
- **Cost.** Level 3 took 2.6 hours (frozen) and 2.1 hours (projected) on one A30 each. The job of the frozen sphere took about 3 hours in all.

## T45: half ellipses on the walls of a 2-D box with a step, with layers (v0.0.95)

The case `flow_wall2d_ellipse` has a box of 6.0 by 3.0 with a step of length 2.0 and height 1.0. A half ellipse (radii 0.45 and 0.25) stands on the step floor. A half ellipse (radii 0.15 and 0.25) stands on the step face. A half ellipse (radii 0.5 and 0.25) with the angle 25 degrees stands on the bottom behind the step. The bottom, the two step walls and the three bodies are in one record with 4 layers, the first height 0.004 and the growth 1.25. The top side has its own record. The hierarchy has 3 levels with a projected boundary. The job (2140105) ran on an A30 (node krakenngpu01, Julia 1.11.9). The meshes have 3614, 14456 and 57824 cells. Every boundary edge of every level has a marker (checked in the sandbox). The fluid area is 15.570364 on all levels, because a half ellipse keeps the polygon of level 0. The exact value is 15.568031.

| Level | Cells | CPU and GPU, largest relative difference after 20 steps | Momentum iterations (CPU / GPU) | Pressure iterations (CPU / GPU) |
|---|---|---|---|---|
| 0 | 3614 | 1.7e-12 (pressure) | 32, 35 / 32, 35 | 392 / 392 |
| 1 | 14456 | 5.1e-11 (pressure) | 85, 78 / 86, 85 | 32 / 32 |
| 2 | 57824 | 1.3e-10 (velocity y) | 197, 169 / 197, 190 | 39 / 39 |

The pressure iteration counts are equal on the CPU and on the GPU. The momentum counts are equal on level 0 only. On levels 1 and 2 they differ, by 21 iterations in one solve of level 2, and the fields still agree. The finite checks pass. The march of 60 steps on the finest level gives the kinetic energy 0.56690, the largest speed 0.46841 and the change 2.0e-3. The flow is not steady after 60 steps. The march took 13.8 s.

## T44: bodies on the step floor and step face of a 2-D box, with layers (v0.0.94)

The case `flow_wall2d_step` has a box of 6.0 by 3.0 with a step of length 2.0 and height 1.0. A half disk (radius 0.4) stands on the step floor. A rectangle (0.4 by 0.4) stands on the step face. A half disk (radius 0.3) stands on the bottom behind the step. The bottom, the two step walls and the three bodies are in one record with 4 layers, the first height 0.004 and the growth 1.25. The top side has its own record. The hierarchy has 3 levels with a projected boundary. The job (2139607) ran on an A30 (node krakenngpu01, Julia 1.11.9). The meshes have 3344, 13376 and 53504 cells. Every boundary edge of every level has a marker. The fluid areas are 15.449522, 15.447858 and 15.447440, and the exact value is 15.447301.

| Level | Cells | CPU and GPU, largest relative difference after 20 steps | Momentum iterations (CPU / GPU) | Pressure iterations (CPU / GPU) |
|---|---|---|---|---|
| 0 | 3344 | 2.3e-12 (pressure) | 26, 26 / 26, 26 | 385 / 385 |
| 1 | 13376 | 1.1e-12 (pressure) | 63, 65 / 63, 65 | 30 / 30 |
| 2 | 53504 | 2.6e-11 (velocity y) | 153, 145 / 153, 154 | 38 / 38 |

The iteration counts are equal on levels 0 and 1. On level 2 they differ in one momentum solve. The finite checks pass. The march of 60 steps on the finest level gives the kinetic energy 0.59980, the largest speed 0.54708 and the change 2.4e-3. The flow is not steady after 60 steps. The march took 12.5 s.

## T43: bodies on the faces of a box with a step, with layers (v0.0.93)

The case `flow_wall3d_step` has a box of 5.0 by 2.4 by 2.0 with a step of length 1.5 and height 0.9. A half sphere (radius 0.3) stands on the step floor. A cylinder (radius 0.15, length 0.5) stands on the step face. A box stands on the bottom behind the step. The bottom, the two step faces and the three bodies are in one record with 3 layers, the first height 0.01 and the growth 1.3. The hierarchy has 2 levels with a projected boundary. The job (2139532) ran on an A30 (node krakenngpu01, Julia 1.11.9). The meshes have 46676 and 373408 cells.

| Level | Cells | CPU and GPU, largest relative difference after 10 steps | Momentum iterations (CPU / GPU) | Pressure iterations (CPU / GPU) |
|---|---|---|---|---|
| 0 | 46676 | 6.9e-12 (velocity z) | 20, 21, 21 / 20, 21, 21 | 320 / 320 |
| 1 | 373408 | 3.3e-10 (velocity y) | 58, 58, 51 / 58, 62, 51 | 48 / 46 |

The iteration counts are equal on level 0. On level 1 they differ in one momentum solve and in the pressure solve. The finite checks pass. The march of 60 steps on the finest level gives the kinetic energy 0.60341, the largest speed 0.47017 and the change 1.3e-3. The flow is not steady after 60 steps. The march took 53.0 s.

## T42: three round bodies on a floor without layers (v0.0.92)

The case `flow_wall3d_rim` has a box of 5.0 by 2.4 by 2.0. A half sphere (radius 0.4), a cylinder (radius 0.35, length 0.6) and a half ellipsoid (radii 0.5, 0.4, 0.35) stand on the floor. No face has layers. The hierarchy has 2 levels with a projected boundary, so the new vertices of the three rims lie on the true circles and ellipse. The job (2139299) ran on an A30 (node krakenngpu01, Julia 1.11.9). The meshes have 24477 and 195816 cells. Their fluid volumes are 23.5053 and 23.4992, and the exact value is 23.4884.

| Level | Cells | CPU and GPU, largest relative difference after 10 steps | Momentum iterations (CPU and GPU) | Pressure iterations (CPU / GPU) |
|---|---|---|---|---|
| 0 | 24477 | 3.0e-11 (pressure) | 14, 14, 14 | 196 / 195 |
| 1 | 195816 | 1.5e-13 (pressure) | 33, 32, 33 | 16 / 16 |

The momentum iteration counts are equal on the CPU and on the GPU. The pressure solve of level 0 took one iteration less on the GPU. The finite checks pass. The march of 60 steps on the finest level gives the kinetic energy 1.16106, the largest speed 0.55350 and the change 3.3e-4. It took 20.2 s.

## T41: a half ellipsoid on a floor with layers (v0.0.91)

The case `flow_wall3d_halfelllay` has a box of 5.0 by 2.4 by 2.0. A half ellipsoid (radii 0.5, 0.4, 0.35) stands on the floor. A free ellipsoid (radii 0.4, 0.3, 0.3) is above the floor. The floor and both bodies are in one record with 3 layers, the first height 0.03 and the growth 1.3. The hierarchy has 2 levels with a projected boundary. The job (2138953) ran on an A30 (node krakenngpu01, Julia 1.11.9). The meshes have 31930 and 255440 cells.

| Level | Cells | CPU and GPU, largest relative difference after 10 steps | Momentum iterations (CPU and GPU) | Pressure iterations (CPU and GPU) |
|---|---|---|---|---|
| 0 | 31930 | 6.0e-13 (pressure) | 16, 17, 15 | 206 |
| 1 | 255440 | 2.3e-14 (pressure) | 35, 37, 39 | 18 |

The iteration counts are equal on the CPU and on the GPU, and the finite checks pass. The march of 60 steps on the finest level gives the kinetic energy 1.08943, the largest speed 0.51676 and the change 2.4e-4. It took 21.0 s.

## T40: a half sphere and a cylinder on a floor with layers (v0.0.90)

The case `flow_wall3d_halfsphlay` has a box of 5.0 by 2.4 by 2.0. A half sphere (radius 0.45) and a cylinder (radius 0.3, length 0.8) stand on the floor. The floor and both bodies are in one record with 3 layers, the first height 0.03 and the growth 1.3. The hierarchy has 2 levels with a projected boundary. The job (2138914) ran on an A30 (node krakenngpu01, Julia 1.11.9). The meshes have 29749 and 237992 cells.

| Level | Cells | CPU and GPU, largest relative difference after 10 steps | Momentum iterations (CPU and GPU) | Pressure iterations (CPU and GPU) |
|---|---|---|---|---|
| 0 | 29749 | 2.5e-12 (pressure) | 21, 22, 23 | 218 |
| 1 | 237992 | 4.3e-14 (pressure) | 46, 48, 48 | 19 |

The iteration counts are equal on the CPU and on the GPU, and the finite checks pass. The march of 60 steps on the finest level gives the kinetic energy 1.16451, the largest speed 0.56570 and the change 2.9e-4. It took 23.8 s.

A first try (job 2138911) stopped when it built the mesh. The box was 4.0 by 2.0 by 2.0. Level 0 has twice the first height of the finest level, so the grown bodies overlapped. The case now has a larger box and a larger gap between the bodies.

## T39: a cylinder and a box on a floor with layers (v0.0.89)

The case `flow_wall3d_facelay` has a box of 4.0 by 2.0 by 2.0. A cylinder (radius 0.35, length 0.8) and a box (half sides 0.35, 0.3, 0.3) stand on the floor. The floor and both bodies are in one record with 3 layers, the first height 0.03 and the growth 1.3. The hierarchy has 2 levels with a projected boundary. The job (2138155) ran on an A30 (node krakenngpu01, Julia 1.11.9). The meshes have 25548 and 204384 cells.

| Level | Cells | CPU and GPU, largest relative difference after 10 steps | Momentum iterations (CPU and GPU) | Pressure iterations (CPU and GPU) |
|---|---|---|---|---|
| 0 | 25548 | 2.9e-12 (pressure) | 20, 20, 20 | 216 |
| 1 | 204384 | 4.0e-12 (velocity y) | 49, 52, 53 | 23 |

The iteration counts are equal on the CPU and on the GPU, and the finite checks pass. The march of 60 steps on the finest level gives the kinetic energy 0.835582, the largest speed 0.59702 and the change 1.4e-4. It took 26.9 s.

The mitre columns at the junction of the floor and the bodies make no special case for the solver.

## T38: a cylinder and an ellipsoid with layers, projected hierarchy (v0.0.88)

The case `flow_projbodies` has a box of 4.0 by 2.0 by 2.0 with a free cylinder (radius 0.35, length 0.8, axis z) and a free ellipsoid (radii 0.4, 0.3, 0.25). Both have 3 layers with the first height 0.03 and the growth 1.3. The hierarchy has 2 levels with `boundary: projected`. The job (2138154) ran on an A30 (node krakenngpu01, Julia 1.11.9). The meshes have 33444 and 267552 cells.

| Level | Cells | CPU and GPU, largest relative difference after 10 steps | Momentum iterations (CPU and GPU) | Pressure iterations (CPU and GPU) |
|---|---|---|---|---|
| 0 | 33444 | 5.4e-12 (pressure) | 15, 16, 16 | 191 |
| 1 | 267552 | 3.3e-15 (velocity y) | 37, 36, 35 | 11 |

The iteration counts are equal on the CPU and on the GPU, and the finite checks pass. The march of 60 steps on the finest level gives the kinetic energy 0.723440, the largest speed 0.50602 and the change 4.3e-5. It took 14.1 s. The level 1 mesh has its wall vertices on the true cylinder and ellipsoid, so the solver sees the curved wall without the facet error of `frozen`.

## T37: 2 ellipsoids with layers in a 3-D channel (v0.0.87)

The case `flow_wall3d_elllay` has a box of 4.0 by 2.0 by 2.0 with two free ellipsoids (radii 0.5, 0.35, 0.3 and 0.4, 0.3, 0.25). Both have 3 layers with the first height 0.03 and the growth 1.3. The hierarchy has 2 levels with a frozen boundary. The job (2138088) ran on an A30 (node krakenngpu01, Julia 1.11.9). The meshes have 24608 and 196864 cells.

| Level | Cells | CPU and GPU, largest relative difference after 10 steps | Momentum iterations (CPU and GPU) | Pressure iterations (CPU and GPU) |
|---|---|---|---|---|
| 0 | 24608 | 2.6e-12 (pressure) | 16, 15, 15 | 165 |
| 1 | 196864 | 1.5e-14 (pressure) | 34, 33, 33 | 10 |

The iteration counts are equal on the CPU and on the GPU. The march of 60 steps on the finest level gives the kinetic energy 0.692820, the largest speed 0.46715 and the change 2.9e-5. It took 32.9 s.

The solver treats the mesh as any other tetrahedral mesh with layers. The new wall (an ellipsoid) needs nothing in the solver ports.

## T36: the case of T35 with STADE 0.10.1 (v0.0.84)

The case `flow_wall3d_cyllay` of T35 runs again on an A30 (job 2137471, node krakenngpu01). The only change is the package STADE. The Manifest holds STADE 0.10.1 and the CUDA file `core_kernels_cuda.jl` was made again from it (93540 bytes, 91055 bytes with the older STADE). The kernel text differs, for example by the helper `__stade_wa_xor`.

| Level | Cells | CPU and GPU, largest relative difference after 10 steps | Same value in T35 |
|---|---|---|---|
| 0 | 28087 | 1.3e-11 | 5.5e-12 |
| 1 | 224696 | 1.1e-14 | 1.4e-14 |

The finite checks pass. The numbers of momentum iterations and of pressure iterations are equal on the CPU and on the GPU at both levels, and equal to those of T35. The march of 60 steps on the finest level gives the kinetic energy 0.728060, the largest speed 0.5634 and the change 8.7e-5. These values agree with T35 to 15 digits. The march took 14.0 s (13.8 s in T35).

The difference at level 0 is 2.3 times the value of T35. It is in the pressure, which needs 187 iterations on that level. The iteration counts do not change, so the cause is most likely another order of the sums in the generated reductions. The size stays at the level of rounding.

## T35: 2 cylinders with layers in a 3-D channel (v0.0.82)

The case `flow_wall3d_cyllay` has a channel (4 by 2 by 2) with a cylinder that stands on the floor (radius 0.3, length 0.6, axis z) and a free cylinder (radius 0.25, length 0.8, axis y). One record gives 3 layers to both bodies (first height 0.03, growth 1.3). The floor has no layers. The hierarchy has 2 levels with `boundary: frozen`. The job ran on an A30 node (job 2136594, nested sbatch).

| Level | Cells | CPU and GPU, largest relative difference after 10 steps |
|---|---|---|
| 0 | 28087 | 5.5e-12 |
| 1 | 224696 | 1.4e-14 |

The finite checks pass. The numbers of momentum iterations and of pressure iterations are equal on the CPU and on the GPU at both levels. The march of 60 steps on the finest level gives the kinetic energy 0.728060, the largest speed 0.5634 and the change 8.7e-5 in the last step. It took 13.8 s.

## T34: a box and a half sphere with layers on the floor of a 3-D channel (v0.0.81)

The case `flow_wall3d_hslay` has a channel (4 by 2 by 2) with a box (half sides 0.3) and a half sphere (radius 0.4) on the floor. One record gives 3 layers to both bodies (first height 0.03, growth 1.3). The floor has no layers. The hierarchy has 2 levels with `boundary: frozen`. The job ran on an A30 node (job 2136486, nested sbatch).

| Level | Cells | CPU and GPU, largest relative difference after 10 steps |
|---|---|---|
| 0 | 20747 | 2.3e-12 |
| 1 | 165976 | 2.9e-13 |

The finite checks pass. The numbers of momentum iterations and of pressure iterations are equal on the CPU and on the GPU at both levels. The march of 60 steps on the finest level gives the kinetic energy 0.790438, the largest speed 0.5653 and the change 1.5e-4 in the last step. It took 20.4 s.

## T33: 2 polygon bodies on a layered floor of a 2-D channel (v0.0.80)

The case `flow_wall2d_polylay` has a channel (4 by 1) with a trapezoid and a body that leans over the floor. One record gives layers to the floor and to both bodies (first height 0.005, growth 1.25, 5 layers on the coarsest level). A second record gives 4 layers to the top side (first height 0.01). The mesh has 3 levels (1828, 7312 and 29248 cells) with projected boundary points. The job ran on one A30 (Slurm job 2135931, node `krakenngpu01`, a nested `sbatch` job).

| Level | Cells | CPU and GPU, largest relative difference after 20 steps |
|---|---|---|
| 0 | 1828 | 5e-14 |
| 1 | 7312 | 1.4e-11 |
| 2 | 29248 | 5.6e-11 |

The finite checks pass. The numbers of momentum iterations differ by 3 at level 2 (one of the 2 solves) and are equal at levels 0 and 1. The march of 60 steps on the finest level gives the kinetic energy 0.262379, the largest speed 0.6327 and the change 1.8e-4 in the last step. I did not run the CPU march in the sandbox.

## T32: 2 polygon bodies on the floor with layers in a 2-D channel (v0.0.79)

The case `flow_wall2d_poly` has a channel (4 by 1) with a trapezoid and a triangle on the floor. One record gives 5 layers to both bodies (first height 0.005, growth 1.25). A second record gives 4 layers to the top side (first height 0.01). The floor has no layers. The mesh has 3 levels (1751, 7004 and 28016 cells) with projected boundary points. The job ran on one A30 (Slurm job 2135925, node `krakenngpu01`, a nested `sbatch` job).

| Level | Cells | CPU and GPU, largest relative difference after 20 steps |
|---|---|---|
| 0 | 1751 | 2.5e-14 |
| 1 | 7004 | 6.4e-13 |
| 2 | 28016 | 7.5e-11 |

The finite checks pass. The numbers of momentum iterations differ by 2 at level 2 (one of the 2 solves) and are equal at levels 0 and 1. The march of 60 steps on the finest level gives the kinetic energy 0.234440, the largest speed 0.6086 and the change 9.8e-5 in the last step. I did not run the CPU march in the sandbox.

## T31: a half disk and a block on a layered floor of a 2-D channel (v0.0.78)

The case `flow_wall2d_hdisk` has a channel (4 by 1) with a half disk (radius 0.25) and a block on the floor. One record gives 5 layers to the floor and to both bodies (first height 0.005, growth 1.25). A second record gives 4 layers to the top side (first height 0.01). The mesh has 3 levels (1647, 6588 and 26352 cells) with projected boundary points. The job ran on one A30 (Slurm job 2135910, node `krakenngpu01`, a nested `sbatch` job).

| Level | Cells | CPU and GPU, largest relative difference after 20 steps |
|---|---|---|
| 0 | 1647 | 6e-13 |
| 1 | 6588 | 5e-12 |
| 2 | 26352 | 1.3e-10 |

The finite checks pass. The numbers of momentum iterations differ by 1 to 3 at level 2 and are equal at levels 0 and 1. The march of 60 steps on the finest level gives the kinetic energy 0.245119, the largest speed 0.6201 and the change 1.8e-4 in the last step. I did not run the CPU march in the sandbox.

## T30: a half sphere on the floor of a 3-D channel (v0.0.77)

The case `flow_wall3d_hs` is the case of T29 with a half sphere in place of the cylinder. The sphere has the radius 0.4 and its center is on the floor at (1.2, 1.0, 0.0). The mesh has 2 levels (4441 and 35528 cells). The job ran on one A30 (Slurm job 2135893, node `krakenngpu01`, a nested `sbatch` job).

| Level | Cells | CPU and GPU, largest relative difference after 10 steps |
|---|---|---|
| 0 | 4441 | 1.6e-12 |
| 1 | 35528 | 3.2e-15 |

The finite checks pass, and the numbers of iterations are equal on both backends. The march of 60 steps on the finest level gives the kinetic energy 0.686137, the largest speed 0.5235 and the change 9.2e-5 in the last step. I did not run the CPU march in the sandbox.

## T29: a cylinder on the floor of a 3-D channel (v0.0.76)

The case `flow_wall3d_cyl` is the case of T25 with a cylinder in place of the cube. The cylinder has the radius 0.3 and the length 0.8, its axis is z and its bottom end is on the floor. The mesh has 2 levels (5452 and 43616 cells). The job ran on one A30 (Slurm job 2135507, node `krakenngpu01`, a nested `sbatch` job).

| Level | Cells | CPU and GPU, largest relative difference after 10 steps |
|---|---|---|
| 0 | 5452 | 6e-13 |
| 1 | 43616 | 2e-14 |

The finite checks pass, and the numbers of iterations are equal on both backends. The march of 60 steps on the finest level gives the kinetic energy 0.716564, the largest speed 0.5308 and the change 2.0e-4 in the last step. I did not run the CPU march in the sandbox.

## T28: 2 blocks on a floor with layers in a 2-D channel (v0.0.75)

The case `flow_wall2d_corner` has a channel (4 by 1) with 2 blocks on the floor. One record gives 5 layers to the floor and to both blocks (first height 0.005, growth 1.25). A second record gives 4 layers to the top side (first height 0.01). The mesh has 3 levels (1969, 7876 and 31504 cells) with projected boundary points. The job ran on one A30 (Slurm job 2135498, node `krakenngpu01`, a nested `sbatch` job).

| Level | Cells | CPU and GPU, largest relative difference after 20 steps |
|---|---|---|
| 0 | 1969 | 6e-13 (p), 2e-13 (ux, uy) |
| 1 | 7876 | 2e-11 |
| 2 | 31504 | 5e-11 |

The finite checks pass. The numbers of momentum iterations differ by 2 or 3 at level 2 and are equal at levels 0 and 1. The march of 60 steps on the finest level gives the kinetic energy 0.272862, the largest speed 0.7319 and the change 2.1e-4 in the last step. I did not run the CPU march in the sandbox.

## T27: layers on a block and a half disk on the floor of a 2-D channel (v0.0.74)

The case `flow_wall2d_layers` is the case of T24 with layers: 5 layers on the block and on the half disk (first height 0.005, growth 1.25) and 4 layers on the top side (first height 0.01). The floor has none. The mesh has 3 levels (1820, 7280 and 29120 cells) with projected boundary points. The job ran on one A30 (Slurm job 2135494, node `krakenngpu01`, a nested `sbatch` job).

| Level | Cells | CPU and GPU, largest relative difference after 20 steps |
|---|---|---|
| 0 | 1820 | 1e-12 (p), 6e-13 (ux, uy) |
| 1 | 7280 | 1e-11 |
| 2 | 29120 | 3e-11 |

The finite checks pass. The numbers of momentum iterations differ by 4 at level 1 and are equal at the other levels. The march of 60 steps on the finest level gives the kinetic energy 0.258545, the largest speed 0.7166 and the change 2.0e-4 in the last step. I did not run the CPU march in the sandbox.

## T26: a NACA 0012 airfoil with boundary layers in a channel (v0.0.73)

The case `flow_naca_layers` has the channel and the airfoil of T22 (chord 0.2, 5 degrees). It has 4 layers on the box sides 1 and 3 (first height 0.004, growth 1.25) and 5 layers on the airfoil (first height 0.002, growth 1.25). The mesh has 3 levels (1877, 7508 and 30032 cells). The job ran on one A30 (Slurm job 2135467, node `krakenngpu01`, a nested `sbatch` job).

| Level | Cells | CPU and GPU, relative difference after 20 steps | c_D (chord) | c_L (chord) |
|---|---|---|---|---|
| 0 | 1877 | 1e-14 (p 7e-14) | 1.4013 | 0.6106 |
| 1 | 7508 | 1e-11 | 1.4521 | 0.6633 |
| 2 | 30032 | 2e-10 | 1.4598 | 0.6790 |

The finite checks pass on all levels. The numbers of iterations of the momentum solve are the same on both backends at levels 0 and 1. At level 2 they differ (323 and 371 on the CPU, 342 and 361 on the GPU), so the 2e-10 is the effect of different rounding in the iterative solver. The march of 400 steps with dt = 1 ends with a change near 1e-5 at each level, so the coefficients are not at the steady state. The coefficients with layers at level 2 differ from T22 (1.4683 and 0.6755) by 0.6 and 0.5 percent. The run is a smoke test of the mesh with layers on a polygon body. I did not run the CPU march in the sandbox.

## T25: a cube on the floor of a 3-D channel (v0.0.72)

The case `flow_wall3d` has a channel 4 by 2 by 2. A cube of side 0.6 stands on the floor at (1.2, 1). The mesh has 2 levels (4941 and 39528 cells). The job ran on one A30 (Slurm job 2135099, node `krakenngpu01`).

| Level | Cells | CPU and GPU, largest relative difference after 10 steps |
|---|---|---|
| 0 | 4941 | 4e-14 (p), 2e-14 (ux, uy, uz) |
| 1 | 39528 | 2e-14 (p), 1e-15 (ux, uy, uz) |

The numbers of iterations are the same on both backends. The march of 60 steps on the finest level gives the kinetic energy 0.722908, the largest speed 0.5418 and the change 2.0e-4 in the last step. The CPU run in the sandbox gives the same kinetic energy to 13 digits.

## T24: a block and a half disk on the floor of a 2-D channel (v0.0.71)

The case `flow_wall2d` has a channel 4 by 1. A rectangle (half extents 0.2 and 0.2) stands on the floor at x = 1.2. A half disk (radius 0.3) stands on the floor at x = 2.6. The mesh has 3 levels (769, 3076 and 12304 cells) with `boundary: projected`. The job ran on one A30 (Slurm job 2135098, node `krakenngpu01`).

| Level | Cells | CPU and GPU, largest relative difference after 20 steps |
|---|---|---|
| 0 | 769 | 6e-13 (p), 8e-14 (ux, uy) |
| 1 | 3076 | 4e-15 (p), 7e-16 (ux, uy) |
| 2 | 12304 | 2e-12 (p), 6e-12 (ux), 4e-12 (uy) |

The march of 60 steps on the finest level gives the kinetic energy 0.246906, the largest speed 0.7003 and the change 1.2e-4 in the last step. The CPU run in the sandbox gives the same kinetic energy to the digits shown. The numbers of iterations are the same on both backends, except one count of the momentum solve on level 2 (86 and 87).

## T23: a cylinder and an ellipsoid in a 3-D channel (v0.0.69)

The case `flow_bodies3d` has a channel 4 by 2 by 2. A cylinder (radius 0.35, length 0.9, axis z) is at (1.2, 1, 1). An ellipsoid (radii 0.6, 0.45, 0.4) is at (2.7, 1, 1). The mesh has 2 levels (9570 and 76560 cells) and no boundary layers. The inflow at the marker 1 is a plug of speed 0.3. The walls and the bodies have no slip, and the viscosity is 1e-2. The script is `bodies3d_main.jl`. The raw data are in `results/t23_bodies3d.json`. The run used the A30 of the node `krakenngpu01`, Julia 1.11.9 and Writer v0.0.69. The job took 130 seconds.

| Level | Cells | CPU and GPU, largest relative difference after 10 steps |
|---|---|---|
| 0 | 9570 | 8e-13 (p), 2e-13 (ux, uy, uz) |
| 1 | 76560 | 4e-15 (p), 1e-15 (ux, uy, uz) |

The numbers of iterations are the same on both backends. The march of 60 steps on the finest level gives the kinetic energy 0.708916, the largest speed 0.5190 and the change 1.1e-5 in the last step. The GPU run and the CPU run in the sandbox agree to 15 digits for the kinetic energy. The march takes 3.7 seconds on the GPU and 92 seconds on the CPU of the sandbox.

## T22: a NACA 0012 airfoil in a channel (v0.0.67)

The case `flow_naca` has a channel 2.2 by 0.41 and a NACA 0012 airfoil with the chord 0.2 at 5 degrees. The quarter chord is at (0.45, 0.205). The mesh has 3 levels (678, 2712 and 10848 cells) and no boundary layers, because `boundary_layers` do not work with a polygon body yet. The flow is the inflow of T13 with the viscosity 1e-3, so the Reynolds number of the chord is 40. The script is `airfoil_main.jl`. The raw data are in `results/t22_naca.json`. The run used the A30 of the node `krakenngpu06`, Julia 1.11.9 and Writer v0.0.67.

| Level | Cells | CPU and GPU, relative difference after 20 steps | c_D (chord) | c_L (chord) |
|---|---|---|---|---|
| 0 | 678 | 6e-13 | 1.4185 | 0.5633 |
| 1 | 2712 | 1e-14 | 1.4644 | 0.6450 |
| 2 | 10848 | 3e-11 | 1.4683 | 0.6755 |

The fields on the GPU agree with the fields on the CPU to 3e-11. The coefficients from the GPU run agree with the CPU run in the sandbox to all digits shown. The march of 400 steps with dt = 1 stops with a change near 1e-5, so the coefficients are not at the steady state. The run is a smoke test of the polygon bodies and not a benchmark. c_D changes by 0.3 percent from level 1 to level 2. c_L changes by 5 percent.

## T16: smoke run of a 3-D channel with a subgrid model (S5)

**Setup.** The case `flow_channel3d` is a `tetra` box 3 by 1 by 1.5, periodic in x and z, with walls at y = 0 and y = 1 (markers 3 and 4). It has 4 layers on each wall with the first height 0.006 on the finest level and growth 1.3. The hierarchy has 3 levels (1 003, 6 428 and 45 511 vertices). The viscosity is 1/3000, so the bulk Reynolds number is 3 000. The start is the laminar profile 6 y (1 - y) with a smooth perturbation of the three components, 20 % of the bulk velocity. The time step is 0.02. The run has 1 000 steps (20 time units).

**Model.** `Flow` has the option `smag`. With `smag = cs > 0` each cell gets the Smagorinsky viscosity nut = (cs h)^2 |S|, where h is the cell measure to the power 1/3 and S the symmetric part of the velocity gradient (`smagorinsky_kernel`). The viscous term of nut has the form div(nut grad u) and enters the right side of the momentum step with the value of the start of the step (`eddy_scatter_kernel`). The matrix holds only the molecular viscosity. A proportional control keeps the bulk velocity at 1 (`bulk_control!`). The constant is 0.1.

| Level | Vertices | `smag` | Seconds (A30) | Kinetic energy, min to max | Largest speed | Bulk velocity at the end | Largest nut at the end |
|---|---|---|---|---|---|---|---|
| 1 | 6 428 | 0 | 53 | 2.609 to 2.694 | 1.74 | 0.99998 | 0 |
| 1 | 6 428 | 0.1 | 45 | 2.609 to 2.694 | 1.74 | 0.99992 | 3.4e-4 |
| 2 | 45 511 | 0 | 99 | 2.480 to 2.714 | 1.71 | 0.99981 | 0 |
| 2 | 45 511 | 0.1 | 95 | 2.513 to 2.713 | 1.71 | 0.99982 | 1.5e-4 |

- All 4 runs complete. No value is NaN or infinite. The kinetic energy stays below the laminar value 2.70 plus 0.5 %. The bulk velocity stays within 2e-4 of the target after the first steps.
- The perturbation decays: the largest speed falls from 1.70 to 1.73 at step 10 to 1.49 to 1.55 at step 1 000 (the laminar peak is 1.5). On level 2 the energy falls from 2.71 to 2.48 (`smag` 0) and to 2.51 (`smag` 0.1) and is still falling at the end. The run does not show transition, and the test does not look for it.
- The eddy viscosity is of the size of the molecular viscosity (3.3e-4) on level 1 and half of it on level 2. The model changes the energy by 1.5 % or less in 20 time units.
- The test on the CPU (level 0, 40 steps, `test_flow.jl` group T16) has 10 checks: the eddy viscosity of a shear is (cs h)^2 times the shear rate, the eddy term of a linear field sums to zero, the term is positive, and for both `smag` values the run has no NaN, bounded energy, bulk velocity within 1 % and (for the model) a positive eddy viscosity.

**Limits.** The Smagorinsky viscosity has no damping at the wall. The wall layer has cells with a high aspect ratio, and h is the cube root of the cell volume, so nut is small there. The explicit treatment of nut limits dt: the ratio nut dt / h^2 is about cs^2 |S| dt, which is 0.01 or less in these runs. The viscous term has the Laplacian form, not the form with the transposed gradient. The runs do not test the model for accuracy. They test that the mesh and the solver run stably with it.

## Findings

1. **Multigrid and layers.** The point smoother needs more iterations as the aspect ratio rises. The count goes from 8 at ratio 2 to 32 at ratio 80 (T08). A line smoother or semi-coarsening is the next step if a solver needs it. This is a solver finding. It does not point to an error of the writer.
2. **Momentum solve on layers.** BiCGStab with Jacobi preconditioner needs 113 and 106 iterations for the two momentum solves of one step on level 2 of `flow_poiseuille2d_layers`. It needs 23 on level 0.
3. **Slow tail of the flow scheme.** The pressure drifts slowly in the pressure-correction scheme. The change per step is about 1e-6 for hundreds of steps. The tests stop at a change of 1e-6 (2e-5 for the Poiseuille cases with dt = 2). On the fine levels of the cylinder case this stop is too early. The change falls by a factor of 10 in 1 000 to 2 000 steps. The stop at 1e-6 leaves c_L 1.3 % low on level 3 and 3 % low on level 4 at dt = 0.1. A stop at 1e-8 leaves 0.1 % (T13, finding 12). An extrapolation of the change does not detect the slow mode early enough.
4. **GPU speed of the flow solver (fixed in v0.0.57).** The first runs of the 2-D step were slower on the A30 than on one CPU thread (337 s against 181 s at 4 153 vertices). `profile_main.jl` showed the cause: the pressure solve took 300 to 415 ms of each step of 340 to 440 ms. Each V-cycle ran 200 conjugate gradient steps on the coarsest level, and each step waits for the host (about 16 ms for each V-cycle, for every mesh size). The coarsest matrix is now factored once (dense Cholesky, up to 4 000 dofs) and each V-cycle solves with the factor. The results on the CPU are the same to 6 digits. The time of one step changes as follows:

   | Case | Vertices | Step before | Step after | CPU step |
   |---|---|---|---|---|
   | `flow_step2d` level 1 | 1 073 | 0.338 s | 0.022 s | 0.029 s |
   | `flow_step2d` level 2 | 4 153 | 0.439 s | 0.042 s | 0.121 s |
   | `flow_dfg5` level 2 | 6 380 | 0.360 s | 0.074 s | 0.474 s |
   | `flow_dfg5` level 3 | 25 080 | 0.474 s | 0.168 s | 4.18 s |

   The first version of the factor took 23.7 s for 943 dofs on the node. The node limits the job to the CPUs that it grants, and BLAS started 16 threads. One BLAS thread takes 0.04 s, so the factor now uses one thread. Section T20 holds the parity numbers after the change.
5. **Sphere random numbers (fixed in v0.0.55).** The jitter of the sphere surface used `MersenneTwister`. Its stream differs between Julia 1.10 and 1.11, so the same config gave different meshes on the sandbox and on the node. T19 found this. The writer now uses SplitMix64.
6. **Size guard.** The writer limit `max_cells` and the memory estimate work as designed. The estimate for 1 million cells is 1.6 GiB. For 100 million cells it is 107.6 GiB.
7. **Gallery images of the sphere (done).** The PNG files `hier_tetra_sphere_L*.png` and `layers_tetra_sphere.png` came from the sphere mesh before the fix. ParaView 6.1 on the node drew them again with `render.py` (`solvers/render_main.jl`). Start `pvbatch` with a clean environment (`env -i`). With the environment of Julia and SLURM it stops with an MPI error.
8. **First height in hierarchies.** `first_height` is the value of the finest level. Level 0 has 2^(levels-1) times this value. A hierarchy with many levels can give layers that are too thick for the box or the body. The first heights of `flow_dfg5` are 0.0015 and 0.001 for this reason.
9. **Writer defect: zero-volume cells at the corner of a 3-D step (fixed in v0.0.58, found by the flow solver).** The config `flow_step3d` (layers on the walls 3, 4, 7 and 8, a hierarchy with 3 levels, z periodic) gave 6 tetrahedra of volume 0 on level 0, 12 on level 1 and 72 on level 2. The cells were flat slivers at the convex corner of the step. The time-step code of the solver took the logarithm of the volume, so the velocity became NaN at step 1. The first run of the 3-D step on the A30 lost 2 hours on this.
   - **Cause.** The writer cuts each prism of a layer into 3 tetrahedra. The cut uses the column numbers. At the step corner the columns of a fan start in the same corner point and share one foot vertex, but the numbers of these columns were not consecutive. A column with a number between them made a flat tetrahedron that the writer needed for matching faces. Removing it left 2494 boundary faces of area 12.54 instead of 2470 of area 12.5.
   - **Fix.** Columns that share a foot vertex get consecutive numbers (`_layer_cut_numbers`). The repro (first height 0.01, 2 layers) now has no zero cell on the 3 levels, with 2470, 9880 and 39520 boundary faces of area 12.5. A second repair handles a top face whose 3 feet lie on one edge line: the writer drops the flat cell and cuts each cell around the long edge at the middle foot (`_split_collinear_layer_cells`).
   - **Guards.** The writer stops with a message when a layer cell has no volume (`_check_layer_cells`, 2-D and 3-D), and when the 3 tetrahedra of a prism overlap (`layer_prism_check_kernel`). The overlap was not visible before. The orientation fix made every volume positive. For `mesh_size` 0.3 with first height 0.01 the sum of the volumes was 3.1e-6 above the exact volume of 1.875, and the old writer gave this number too.
   - **Limit (v0.0.58).** A sweep of 13 variants of the step (mesh size 0.15 to 0.35, first height 0.003 to 0.01, 2 to 4 layers) gave 7 clean meshes. In the other 6 a top face lies inside the fan strip of the step edge (the strip has the width of the thickness, here 0.02 to 0.09 against `mesh_size_obstacle` 0.12). The cut of the wedge then cannot match the neighbors, and the writer stops with the message. The thickness alone does not decide: 0.0214 passed at mesh size 0.35 and failed at 0.15 and 0.25.
   - **Repair of the column order (v0.0.60).** The validity of a cut depends on the lowest column of the prism only. The writer now tests the 3 choices for every prism with columns that are not parallel (`_layer_cut_flags`). It puts the groups of columns in an order where the lowest column of each prism is a valid one (`_order_layer_units`, a greedy pass that keeps the order of the class numbers where that is valid). A second repair cuts the cells around a long edge when a foot lies inside it, also when no top face has 3 feet on one line (`_feet_inside_edges!`). The 13 variants and 3 more now give clean meshes on all 3 levels: the sum of the volumes equals 1.875 to 1e-10, the boundary area is 12.5, and no face is shared by 3 cells. The meshes without such prisms are unchanged.
   - **Remaining limit.** A scan of 24 step configurations (mesh size 0.1, 0.2 and 0.4, obstacle size 0.06 and 0.2, 2 to 5 layers, growth 1.2 to 1.5) stopped in 17 cases with v0.0.59 and stops in 8 now. The 8 are mostly cases with a fine obstacle size in a coarse mesh. There the prisms of neighbor top faces ask for opposite orders of the same two groups of columns. No order of whole groups serves both. A search over the order of each pair of groups found no better result. A different cut or one more vertex at the edge would be needed. The writer stops with the message, and no cell that overlaps is written.
   - **Checked.** The 28 existing layer meshes of the gallery, the solver cases and the tests are bit-identical to the output of v0.0.57. The new tests in `test_writer.jl` fail on v0.0.57 with 12 failed checks and pass now. `flow_step3d` keeps its first height of 0.005 with 2 layers (no zero cell, no overlap).
10. **Periodic directions need cells.** A periodic direction with one cell on level 0 gives an edge that joins a dof to itself. `build_adjacency` stops with an error. The 3-D step case first failed for this reason, and the config now uses `mesh_size` 0.2.
11. **Curved refinement of obstacles (v0.0.60).** The hierarchy option `boundary: projected` moves the midpoint of each refined edge near a circle or a sphere to the mean radius of its two ends, with a weight that is 1 up to the layer thickness and falls to 0 over one radius. The writer compares the sign of every fine cell with the sign of the straight child, and stops when one flips. The default stays `frozen`, so the existing outputs do not change. The captured area of a circle approaches the exact value with order 2 (table in T13). The DFG case with the fine far field gave c_L = 0.0098 (5 levels, stopping change 1e-6). Finding 12 shows that this limit was too low because of the stopping rule (the converged limit is 0.0106). The 57-gon with the fixed polygon extrapolated to 0.0099 as well, so the polygon error of 57 vertices is small. The 24-gon of `flow_dfg5` gave 0.0149, and that was the offset.

12. **The gap of c_L came from the stopping rule (found in v0.0.63, data in v0.0.64).** With the stopping change 1e-9 and dt = 0.1 the five levels of `flow_dfg_ep5` give c_L = 0.0720, 0.0315, 0.0167, 0.01225 and 0.01104. The limit is about 0.0106, inside the published range of 0.0104 to 0.0110. c_D (limit 5.579) is inside its range. The pressure difference (limit 0.1174 to 0.1177) is at the range. The stop at 1e-6 is early by 1.3 % to 3 % of c_L on levels 3 and 4, because the change of one step is not divided by dt and the tail is slow. SUPG changes c_L by 1.1 % on level 4. The pressure stabilization cannot be taken off, because the pressure then keeps drifting. The far field changes c_L by 5 % or less on level 4, with no direction. The steady state depends on dt on the coarse levels (2 % on level 0) and not on level 3. The fixed 24-gon still gives c_L = 0.0157 on level 4 with a limit near 0.0165, so the polygon offset of finding 11 holds at converged state. The older tables of T13 used the change 1e-6. Their trends hold, and their values on the fine levels are low.
13. **Which tables the stopping change reaches (found in v0.0.65).** The stop at 1e-6 matters for c_L of the cylinder (1 % to 6 %). It does not matter for the global functionals of T14 (2e-5 or less, drag of the sphere 6e-5) or for the Poiseuille cases (2 % of the discretization error at most). T18 to T20 do not march in time. The tolerance ladder of `dfg_run` and `steady_case` shows the effect in one run.
14. **Smoke run of the channel (S5, v0.0.65).** The channel `flow_channel3d` with layers runs 1 000 steps on the levels 1 and 2 with and without the Smagorinsky model. The energy is bounded, no value is NaN, the bulk velocity holds. A control that adds to the force in each step makes the bulk velocity swing with a period of about 10 steps and no decay. A proportional control does not.
15. **The sphere on 4 levels (v0.0.66).** The orders of the kinetic energy and the drag are 1.8 to 1.9 on the last three of four levels, for the fixed and for the projected sphere. The orders of 1.4 to 1.5 on three levels came from the coarse levels. The fixed sphere converges to a drag that is 2.5 % below that of the projected sphere, because its polyhedron keeps 96.6 % of the volume. The mean pressure at the inlet does not converge on these four levels, and the cause is open.
16. **Polygon bodies on the GPU (v0.0.67).** The flow solver runs on the meshes of a NACA 0012 airfoil with a hierarchy of 3 levels. The GPU and the CPU agree to 3e-11 (T22). The boundary layers on such a body are not available yet.
17. **3-D cylinder and ellipsoid on the GPU (v0.0.69).** The flow solver runs on the tetrahedral meshes of a cylinder and an ellipsoid with a hierarchy of 2 levels. The GPU and the CPU agree to 8e-13 or better (T23). The boundary layers on these bodies are not available yet.
18. **Bodies on a wall in 2-D on the GPU (v0.0.71).** The flow solver runs on the meshes of a block and a half disk on the floor, with a hierarchy of 3 levels and projected boundary points. The GPU and the CPU agree to 6e-12 or better (T24).
19. **A cube on the floor in 3-D on the GPU (v0.0.72).** The flow solver runs on the tetrahedral meshes of a cube on the floor, with a hierarchy of 2 levels. The GPU and the CPU agree to 4e-14 or better (T25).
20. **Layers on a polygon body on the GPU (v0.0.73).** The flow solver runs on the meshes of a NACA 0012 airfoil with boundary layers and a hierarchy of 3 levels. The GPU and the CPU agree to 2e-10 or better (T26).
21. **Layers on bodies on a wall on the GPU (v0.0.74).** The flow solver runs on the meshes of a block and a half disk on the floor with layers and a hierarchy of 3 levels. The GPU and the CPU agree to 3e-11 or better (T27).
22. **Layers where a block meets its layered floor on the GPU (v0.0.75).** The flow solver runs on the meshes of 2 blocks on a floor with layers and a hierarchy of 3 levels. The GPU and the CPU agree to 5e-11 or better (T28).
23. **A cylinder on the floor on the GPU (v0.0.76).** The flow solver runs on the meshes of a cylinder on the floor of a 3-D channel with a hierarchy of 2 levels. The GPU and the CPU agree to 6e-13 or better (T29).
24. **A half sphere on the floor on the GPU (v0.0.77).** The flow solver runs on the meshes of a half sphere on the floor of a 3-D channel with a hierarchy of 2 levels. The GPU and the CPU agree to 1.6e-12 or better (T30).
25. **A half disk on a layered floor on the GPU (v0.0.78).** The flow solver runs on the meshes of a half disk and a block on a floor with layers, in a 2-D channel with a hierarchy of 3 levels. The GPU and the CPU agree to 1.3e-10 or better (T31).
26. **Polygon bodies with layers on the floor on the GPU (v0.0.79).** The flow solver runs on the meshes of a trapezoid and a triangle on the floor with layers, in a 2-D channel with a hierarchy of 3 levels. The GPU and the CPU agree to 7.5e-11 or better (T32).
27. **Polygon bodies on a layered floor on the GPU (v0.0.80).** The flow solver runs on the meshes of 2 polygon bodies on a floor with layers, in a 2-D channel with a hierarchy of 3 levels. The GPU and the CPU agree to 5.6e-11 or better (T33).

28. **Layers on bodies on the floor on the GPU (v0.0.81).** The flow solver runs on the meshes of a box and a half sphere with layers on the floor of a 3-D channel, with a hierarchy of 2 levels. The GPU and the CPU agree to 2.3e-12 or better (T34).

29. **Layers on 3-D cylinders on the GPU (v0.0.82).** The flow solver runs on the meshes of a cylinder on the floor and a free cylinder with layers, in a 3-D channel with a hierarchy of 2 levels. The GPU and the CPU agree to 5.5e-12 or better (T35).

30. **STADE 0.10.1 on the GPU (v0.0.84).** The generated CUDA kernels of STADE 0.10.1 give the same flow as the older ones. The GPU and the CPU agree to 1.3e-11 or better, with equal iteration counts, and the march equals the march of T35 (T36).

31. **Ellipsoid layers on the GPU (v0.0.87).** A mesh with layers on two ellipsoids runs on the A30. The GPU and the CPU agree to 2.6e-12 or better, with equal iteration counts (T37). The columns are not all T long here. The ratio of the length to T is 0.976 to 1.0 for the first ellipsoid and 0.98 to 1.0 for the second, and the solver does not need the same height in all columns.

32. **Projected hierarchy with layers on the GPU (v0.0.88).** A projected hierarchy of a cylinder and an ellipsoid with layers runs on the A30. The GPU and the CPU agree to 5.4e-12 or better, with equal iteration counts (T38). The solver does not see the difference between a frozen and a projected level.
33. **Bodies on a face with layers on the GPU (v0.0.89).** A cylinder and a box that stand on a floor with layers run on the A30, with a projected hierarchy. The GPU and the CPU agree to 4.0e-12 or better, with equal iteration counts (T39). The mitre columns at the junction are ordinary columns for the solver.

34. **A half sphere on a face with layers on the GPU (v0.0.90).** A half sphere and a cylinder that stand on a floor with layers run on the A30, with a projected hierarchy. The GPU and the CPU agree to 2.5e-12 or better, with equal iteration counts (T40).

35. **A half ellipsoid on a face with layers on the GPU (v0.0.91).** A half ellipsoid on a floor with layers and a free ellipsoid run on the A30, with a projected hierarchy. The GPU and the CPU agree to 6.0e-13 or better, with equal iteration counts (T41).

36. **Round bodies on a face without layers on the GPU (v0.0.92).** A half sphere, a cylinder and a half ellipsoid stand on a floor, with a projected hierarchy and rims on the true curves. The GPU and the CPU agree to 3.0e-11 or better. The iteration counts are equal, except for one pressure iteration on level 0 (T42).

37. **Bodies on the faces of a step on the GPU (v0.0.93).** A box with a step, with bodies on the step floor, on the step face and on the bottom, all with layers, runs on the A30. The GPU and the CPU agree to 3.3e-10 or better. On level 1 the iteration counts differ by a few iterations (T43).

38. **2-D bodies on the step walls on the GPU (v0.0.94).** A box with a step, with bodies on the step floor, on the step face and on the bottom, all with layers, works with the flow solver. The solver reads the markers of the step walls and of the bodies with no change. The CPU and the GPU agree on all three levels (T44).

39. **2-D half ellipses on walls on the GPU (v0.0.95).** Half ellipses with layers on the step floor, on the step face and on the bottom work with the flow solver. The CPU and the GPU fields agree on all three levels, although the momentum iteration counts differ on levels 1 and 2 (T45).

## Reproduce

Sandbox (Julia 1.10.11):

```bash
julia --project=. solvers/test_solvers.jl     # T01 to T09 and T17, 174 checks
julia --project=. solvers/test_flow.jl        # T11 to T16, 47 checks, 10 to 15 minutes
```

Cluster:

```bash
julia --project=. solvers/make_cluster_inputs.jl NAME [NAME ...]    # mesh programs and configs
python3 solvers/make_job.py --main solvers/batch_launch.jl ...      # see the header of make_job.py
```

The main files are `gpu_main.jl` (T20), `t18_main.jl` (T18), `digests.jl` (T19) and `flow_main.jl` (T13, T14, flow parity). `profile_main.jl` times the phases of a flow step. `render_main.jl` draws the sphere gallery images with ParaView.
