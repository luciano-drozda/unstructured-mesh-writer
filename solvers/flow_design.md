# Design note: laminar flow solver (package S4)

This note describes the flow solver before the code. The solver exists to test the mesh writer. It is not a production solver.

## 1. Equations

The solver solves the incompressible Navier-Stokes equations with constant density 1:

du/dt + (u . grad) u - nu Laplace(u) + grad p = f,   div u = 0.

The unknowns are the velocity u (2 or 3 components) and the pressure p. Both live on the vertices of the mesh (P1 and P1).

## 2. Time scheme

The solver uses the incremental pressure-correction scheme with backward Euler in time. One step has three parts.

1. **Momentum.** Solve (M/dt + C(u^n) + nu K) u* = M u^n / dt + M f - G p^n for each component. The matrix is the same for all components.
2. **Pressure.** Solve K phi = - D u* / dt. The solver uses the diffusion solver of S2 (multigrid and conjugate gradients).
3. **Update.** u^(n+1) = u* - dt ML^-1 G phi, and p^(n+1) = p^n + phi.

M is the consistent mass matrix and ML is the lumped mass matrix. K is the stiffness matrix of S2. G is the discrete gradient and D is the discrete divergence. For P1 elements, G and D have closed forms in the area vectors that the writer stores (`cell_vertex_normal`).

The scheme is first order in time. A steady flow is the fixed point of the scheme, so the steady cases (T11, T12, T13) run as a time march with a large time step.

## 3. Why equal-order elements work here

P1/P1 does not satisfy the inf-sup condition for a coupled Stokes system. The pressure-correction scheme does not form the coupled system. The pressure step uses K, not D ML^-1 G, and this is the usual way to stabilize the equal-order pair. The pressure can show small oscillations at the boundary layer. T11 and T12 measure this. The tests also record the error of the pressure.

## 4. Convection and SUPG

The convective velocity is constant in each cell. It is the mean of the vertex velocities of the last step. For a P1 cell K the integrals have closed forms:

- convection: C_ab = |K| / (d+1) * (c . grad phi_b), with c the cell velocity and d the dimension.
- SUPG term: tau |K| (c . grad phi_a)(c . grad phi_b), and the time term tau |K| / (d+1) / dt * (c . grad phi_a).
- tau = ( (2/dt)^2 + (2 |c| / h)^2 + (4 nu / h^2)^2 )^(-1/2), with h the diameter of the cell in the direction of c.

The matrix is not symmetric. The solver stores two coefficients for each edge, one for each direction. The solver uses BiCGStab with a Jacobi preconditioner. The mass term makes the matrix diagonally dominant for the time steps of the tests.

## 5. Boundary conditions

| Marker use | Velocity | Pressure step |
|---|---|---|
| Wall, obstacle | u = 0 (Dirichlet) | Neumann (natural) |
| Inlet | u given (Dirichlet) | Neumann |
| Outlet | natural (do-nothing) | phi = 0 (Dirichlet) |
| Periodic pair | one unknown for both images | one unknown for both images |

A case without an outlet has a singular pressure step. The solver then fixes phi at one vertex. The data are compatible, so this does not change the solution.

## 6. Forces and the wall shear stress

The force on a marked boundary is the sum of the residual of the momentum equation over the vertices with that marker:

F = - sum over marked vertices a of (M f - A u - G p)_a.

The test function that is 1 on the marked vertices and 0 elsewhere gives the weak form of the integral of the traction over the boundary. This form has second-order accuracy and needs only the vertex markers of the writer. The drag coefficient is c_D = 2 F_x / (U^2 D), with the mean velocity U and the diameter D. The wall shear stress of T11 and T12 uses the same sum on the wall markers.

## 7. Kernels (house style)

New kernels, all with one thread for each cell or each row, and with STADE ports:

| Kernel | Purpose |
|---|---|
| `cell_velocity_kernel` | cell-mean velocity and the stabilization parameter tau |
| `conv_edge_kernel` | convection and SUPG entries for each edge, both directions |
| `conv_diag_kernel` | diagonal entries |
| `nonsym_matvec_kernel` | matrix-vector product with two coefficients for each edge |
| `gradient_kernel`, `divergence_kernel` | G p and D u for P1 cells (scatter-accumulate) |
| `lumped_mass_kernel` | row sums of the mass matrix |

The vector kernels of S1 and S2 are reused.

## 8. Changes against the plan

- **T15.** The plan asks for a mass balance up to the solver tolerance. A pressure-correction scheme gives a discrete velocity with a small divergence, so the net flux is not zero to 1e-8. T15 has two parts. The first part is an identity: the boundary flux of any P1 velocity field equals the integral of its divergence, to 1e-12. This checks the face areas, the normals and the markers. The second part is a measurement: the net flux of the solution, divided by the inlet flux, over the levels of a hierarchy.
- **Time scheme.** The plan names the incremental pressure correction. The note keeps it. A fully coupled solver is out of scope.
- **Reference values.** The benchmark values for T13 come from the paper of Schaefer and Turek. The run reads them from the primary source and does not take them from memory.

## 9. Subgrid model (package S5)

- **Model.** The Smagorinsky model adds an eddy viscosity nut = (cs h)^2 |S| to each cell. The velocity is P1, so S is constant in the cell. The length h is the cell measure to the power 1/dim. The kernel is `smagorinsky_kernel`.
- **Viscous term.** The term div(nut grad u) is the Laplacian form. It enters the right side of the momentum step with the nut of the start of the step (`eddy_scatter_kernel`). The matrix, its diagonal and the Jacobi preconditioner keep only the molecular viscosity. This keeps the matrix symmetric and constant, so S4 needs no change. The explicit term limits the time step to about cs^2 |S| dt below 1.
- **Bulk velocity.** `bulk_control!` sets the body force to base + relax (target - bulk) / dt. This is a proportional control. A control that adds to the force in each step is an integral, and it swings with a period of about 10 steps.
- **Not done.** No damping at the wall, no dynamic constant, no transposed-gradient term. The runs of T16 are a smoke test, and the plan does not ask for turbulence statistics.
