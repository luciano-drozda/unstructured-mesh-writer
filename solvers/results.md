# Results of the test solvers

This file holds the measured numbers of the tests in `solver_test_plan.md`. The raw data of the cluster runs are in `solvers/results/`.

- Date of the runs: 2026-12-03.
- Writer versions: v0.0.62 (column order of the layer prisms by search, finding 9). The cylinder meshes of T13 are the same as with v0.0.60 (curved refinement, finding 11). The runs before this fix used v0.0.55 (the sphere fix), except the cylinder experiments of T13, which used v0.0.59. Solver code: v0.0.63 (stopping rule on the remaining change, see finding 12). The dense coarse solve in the multigrid is from v0.0.57 (finding 4).
- Sandbox: Julia 1.10.11, CPU. The tests T01 to T15 run there.
- Cluster node: `krakenngpu01`, one NVIDIA A30 (23.6 GB), 32 CPU threads, 251 GB memory, Julia 1.11.9.
- Test count: `test_solvers.jl` has 174 checks and `test_flow.jl` has 38 checks. All pass.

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

The tight stopping rule changes nothing on levels 0 to 2 at dt = 0.25 (agreement to 3 digits). This did not hold on the finer levels, see "Experiment on c_L: the gap and the stopping rule" below. There the slow tail is the main cause of the remaining gap. The SUPG term and the pressure stabilization change c_L by 0.001 to 0.003 on level 3, and c_L stays at 0.015 to 0.016. Both off gives no usable run: level 0 needs 5 365 steps and c_L is 0.15.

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

The finest level of `flow_dfg_ep5` gave c_L = 0.01043, and the limit of the levels 2 to 4 was 0.0098. Both are below the published range. The runs of this subsection look for the cause. All use `flow_dfg_ep5` on the A30 unless the table says otherwise. The data are in `solvers/results/cl_gap.json` (runs `only_cl_dt`, `_supg`, `_pstab`, `_tol_a`, `_tol_b`, `_steady`, `_steady_fine`, `_steady_coarse`, `_far_fine` and `_far_coarse`).

**Time step and stopping change.** The solver stops when the largest change of the velocity in one step is below `tol`. The change is not divided by dt. A smaller dt stops the run earlier, further from the steady state. The tail of the march is slow: the change falls by a factor of 10 in about 1 100 steps.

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

- The runs with the stopping change 1e-9 give the same numbers at dt = 0.25 and dt = 0.1 (level 3: four digits). So the steady state does not depend on dt, and the runs with 1e-6 stop before it. The value of the stopping change 1e-6 moves c_L by 3 % on level 3 and by 6 % on level 4.
- The older statement that the tight rule changes nothing came from the levels 0 to 2 at dt = 0.25. There the run reaches the steady state before the change falls below 1e-6.
- The run on level 4 with 1e-9 took 6 727 steps and 4 908 s.

**Converged values on all levels.** The runs of this table stop at the change 1e-9 (levels 0 to 2 with dt = 1, levels 3 and 4 from the table above).

| Level | Vertices | c_D | c_L | Pressure difference |
|---|---|---|---|---|
| 0 | 1 021 | 6.0986 | 0.07053 | 0.11959 |
| 1 | 3 887 | 5.7718 | 0.03160 | 0.11917 |
| 2 | 15 154 | 5.6374 | 0.01672 | 0.11867 |
| 3 | 59 828 | 5.5950 | 0.01225 | 0.11815 |
| 4 | 237 736 | 5.5835 | 0.01104 | 0.11785 |

- The differences of c_L are 0.0389, 0.0149, 0.0045 and 0.0012. The ratios are 2.6, 3.3 and 3.7. The limit from the last ratio is 0.0106. With the ratio 4 it is 0.0106 too. This is inside the published range of 0.0104 to 0.0110. Level 4 itself (0.01104) is 0.4 % above the upper end.
- c_D converges to 5.579 (ratios 2.4, 3.2, 3.7), inside the range of 5.57 to 5.59.
- The pressure difference falls on every level and its last difference is smaller (ratio 1.7). The limit is about 0.1174 to 0.1177. Level 4 (0.11785) is 0.2 % above the upper end of 0.1172 to 0.1176. The sequence is not yet in its asymptotic range for this functional.
- So the gap of c_L of 5 to 6 % came from the stopping rule, not from the scheme or the polygon. All three functionals converge into or at the published ranges.

**Stabilization at the stopping change 1e-6.** One factor changes in each row. These runs stop early, so they show the effect on the stopped state.

| Variant | Level 3 c_L | Level 4 c_L | Level 4 c_D | Level 4 pressure difference |
|---|---|---|---|---|
| standard | 0.01191 | 0.01043 | 5.5707 | 0.11657 |
| SUPG 0.5 | 0.01168 | 0.01038 | 5.5695 | 0.11656 |
| SUPG 0.25 | 0.01157 | 0.01035 | 5.5689 | 0.11656 |
| SUPG 0 | 0.01146 | 0.01032 | 5.5683 | 0.11656 |
| pressure stabilization 0.5 | 0.01161 | 0.01036 | 5.5700 | 0.11660 |
| pressure stabilization 0.25 | 0.01146 | 0.01031 | 5.5697 | 0.11662 |
| pressure stabilization 0 | 0.01131 | 0.01028 | 5.5693 | 0.11663 |

The two terms change c_L by 1.5 % or less on level 4 (5 % on level 3). They are not the cause of the gap. The runs with both terms at converged state were stopped (the job was cancelled, see below), so this result holds for the stopped state only.

**Far field.** At the stopping change 1e-6 on level 4, c_L is 0.00981, 0.01043 and 0.00996 for the far-field sizes 0.12 (`flow_dfg_ep5c`), 0.06 (`flow_dfg_ep5`) and 0.03 (`flow_dfg_ep5f`). c_D and the pressure difference are nearly equal. On level 3 the fine far field gives 0.01047 (standard 0.01191). At converged state (dt = 1, change 1e-9) only level 2 exists: c_L is 0.00925, 0.01672 and 0.01165, and the pressure difference is 0.11791, 0.11867 and 0.11876. The values do not change in one direction with the far-field size. A converged comparison on levels 3 and 4 needs hours for the fine far field (level 2 took 2 936 s with 9 820 steps) and was not made. So the effect of the far field at converged state is open. The data do not show a gap that needs it.

**Stopping rule in the solver (v0.0.63).** `run_to_steady!` has a new option `remaining = true`. It stops when the estimated sum of the later changes is below `tol`. The estimate is `change * rho / (1 - rho)`, where `rho` is the mean change ratio of the last 20 steps (`remaining_change`). `dfg_run` passes the option. On level 0 of `flow_dfg_ep5` (dt = 1) the results are:

| Rule | Steps | c_D | c_L | Pressure difference |
|---|---|---|---|---|
| change below 1e-6 | 314 | 6.0990 | 0.07023 | 0.11948 |
| remaining below 1e-4 | 290 | 6.0991 | 0.07014 | 0.11944 |
| remaining below 1e-5 | 522 | 6.0986 | 0.07050 | 0.11959 |
| change below 1e-9 | 1 042 | 6.0986 | 0.07053 | 0.11959 |

The rule with 1e-5 reaches the converged values to 4 digits with half the steps. The default of `run_to_steady!` does not change. The option was not run on the finer levels. `test_flow.jl` has 4 new checks of `remaining_change`.

**Cluster use.** The jobs `only_cl_steady`, `_steady_fine`, `_steady_coarse` and `_steady_stab` were cancelled after 1.5 hours, when level 4 with the change 1e-9 was complete. Their levels 3 and 4 were not needed for the result. `only_cl_steady_stab` (both stabilization terms off at converged state) has no result.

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

On the sphere, the inlet pressure changes sign between the last two differences (-0.116, then +0.0007). The Richardson ratio is meaningless there. The difference between the two finest levels is small (0.03 %), so the functional has converged.

The order is about 2 for the smooth functionals of the 2-D step. The orders on the sphere are 1.4 and 1.5. The curved boundary can be the cause. This was not tested.

## Findings

1. **Multigrid and layers.** The point smoother needs more iterations as the aspect ratio rises. The count goes from 8 at ratio 2 to 32 at ratio 80 (T08). A line smoother or semi-coarsening is the next step if a solver needs it. This is a solver finding. It does not point to an error of the writer.
2. **Momentum solve on layers.** BiCGStab with Jacobi preconditioner needs 113 and 106 iterations for the two momentum solves of one step on level 2 of `flow_poiseuille2d_layers`. It needs 23 on level 0.
3. **Slow tail of the flow scheme.** The pressure drifts slowly in the pressure-correction scheme. The change per step is about 1e-6 for hundreds of steps. The tests stop at a change of 1e-6 (2e-5 for the Poiseuille cases with dt = 2). On the fine levels of the cylinder case this stop is too early: the change falls by a factor of 10 in about 1 100 steps, so a change of 1e-6 leaves a remaining change of about 5e-4. It moves c_L by 3 % on level 3 and 6 % on level 4 (T13, finding 12). The option `remaining = true` of `run_to_steady!` uses the estimated remaining change.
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
11. **Curved refinement of obstacles (v0.0.60).** The hierarchy option `boundary: projected` moves the midpoint of each refined edge near a circle or a sphere to the mean radius of its two ends, with a weight that is 1 up to the layer thickness and falls to 0 over one radius. The writer compares the sign of every fine cell with the sign of the straight child, and stops when one flips. The default stays `frozen`, so the existing outputs do not change. The captured area of a circle approaches the exact value with order 2 (table in T13). The DFG case with the fine far field gave c_L = 0.0098 (5 levels, stopping change 1e-6). Finding 12 shows that this limit was too low because of the stopping rule. The 57-gon with the fixed polygon extrapolated to 0.0099 as well, so the polygon error of 57 vertices is small. The 24-gon of `flow_dfg5` gave 0.0149, and that was the offset.

12. **The gap of c_L came from the stopping rule (found in v0.0.63).** With the stopping change 1e-9 the five levels of `flow_dfg_ep5` give c_L = 0.0705, 0.0316, 0.0167, 0.01225 and 0.01104. The limit is about 0.0106, inside the published range of 0.0104 to 0.0110. c_D (limit 5.579) is inside its range. The pressure difference (limit 0.1174 to 0.1177) is at the range. The run with the change 1e-6 stops 3 % early on level 3 and 6 % early on level 4, because the change of one step is not divided by dt and the tail is slow. SUPG and the pressure stabilization change c_L by 1.5 % or less on level 4. The effect of the far field at converged state is open. The solver has the option `remaining = true` (stop on the estimated remaining change). The older table of T13 for `flow_dfg5` and the polygon experiments used the change 1e-6. Their trends hold, and their values on the fine levels are low.

## Reproduce

Sandbox (Julia 1.10.11):

```bash
julia --project=. solvers/test_solvers.jl     # T01 to T09 and T17, 174 checks
julia --project=. solvers/test_flow.jl        # T11 to T15, 34 checks, 10 to 15 minutes
```

Cluster:

```bash
julia --project=. solvers/make_cluster_inputs.jl NAME [NAME ...]    # mesh programs and configs
python3 solvers/make_job.py --main solvers/batch_launch.jl ...      # see the header of make_job.py
```

The main files are `gpu_main.jl` (T20), `t18_main.jl` (T18), `digests.jl` (T19) and `flow_main.jl` (T13, T14, flow parity). `profile_main.jl` times the phases of a flow step. `render_main.jl` draws the sphere gallery images with ParaView.
