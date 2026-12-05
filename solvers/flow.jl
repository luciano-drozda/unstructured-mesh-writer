# Laminar flow solver for the mesh writer tests (package S4 of solver_test_plan.md).
# The design is in solvers/flow_design.md. The file needs core.jl and diffusion.jl.
#
# Incremental pressure correction with backward Euler, P1 velocity and P1 pressure, SUPG for the
# convection, and a pressure stabilization that the cell parameter tau scales. The file has two parts.
#   1. The kernels, between the two banner lines. They follow the skill-stade house style.
#   2. The driver: the Flow structure, the time step, the forces and the fluxes.
#
# Every dof vector holds one value for each dof. Periodic images share a dof.

using Printf

# computing kernels

# cell_velocity_kernel(cells, vdof, ux, uy, uz, nc, nloc, cvel)
#
# Mean velocity of each cell. The convective velocity of the cell is this mean.
#
# cells: vertex numbers of each cell, nc by nloc
# vdof: dof of each vertex
# ux: first velocity component of each dof
# uy: second velocity component of each dof
# uz: third velocity component of each dof (zero in 2-D)
# nc: number of cells
# nloc: number of vertices of a cell
# cvel: output, nc by 3
function cell_velocity_kernel(cells, vdof, ux, uy, uz, nc, nloc, cvel)
    for c = 1:nc
        sx = 0.0
        sy = 0.0
        sz = 0.0
        # running sums over the vertices of the cell
        for a = 1:nloc
            va = cells[c, a]
            d = vdof[va]
            sx += ux[d]
            sy += uy[d]
            sz += uz[d]
        end
        cvel[c, 1] = sx / nloc
        cvel[c, 2] = sy / nloc
        cvel[c, 3] = sz / nloc
    end
    return nothing
end

# cell_tau_kernel(cvel, cvn, vol, nc, nloc, dim, nu, dt, tau)
#
# Stabilization parameter of each cell. It is the inverse square root of three squares added.
# Term 1 is (2/dt)^2. Term 2 is the square of the sum of |c . grad phi_a|, with c the cell velocity.
# Term 3 is (4 nu / h^2)^2.
# The length h of the viscous term is the cell measure to the power 1/dim.
#
# cvel: velocity of each cell, nc by 3
# cvn: area vectors of the faces opposite each vertex, nc by 3 * nloc
# vol: measure of each cell
# nc: number of cells
# nloc: number of vertices of a cell
# dim: dimension, 2 or 3
# nu: kinematic viscosity
# dt: time step
# tau: output, one entry for each cell
function cell_tau_kernel(cvel, cvn, vol, nc, nloc, dim, nu, dt, tau)
    for c = 1:nc
        f = 1.0 / (dim * vol[c])
        s = 0.0
        # running sum over the vertices of the cell
        for a = 1:nloc
            w = 0.0
            for k = 1:3
                w += cvel[c, k] * cvn[c, 3 * (a - 1) + k]
            end
            s += abs(w) * f
        end
        hd = exp(log(vol[c]) / dim)
        tau[c] = 1.0 / sqrt(4.0 / (dt * dt) + s * s + 16.0 * nu * nu / (hd * hd * hd * hd))
    end
    return nothing
end

# conv_apply_kernel(cells, vdof, cvn, vol, cvel, tau, x, rdt, nc, nloc, dim, y)
#
# Add the convection with SUPG of a dof vector x to y. The cell has the velocity c and the weights w_a = c . grad phi_a.
# The entry of the vertex a is |K| ((1/(dim+1) + tau w_a) sum_b w_b x_b + tau w_a rdt mean(x)).
# The last term is the SUPG term of the time derivative. The caller passes rdt = 0 to leave it out.
#
# cells: vertex numbers of each cell, nc by nloc
# vdof: dof of each vertex
# cvn: area vectors of the faces opposite each vertex, nc by 3 * nloc
# vol: measure of each cell
# cvel: velocity of each cell, nc by 3
# tau: stabilization parameter of each cell
# x: input dof vector
# rdt: 1 / dt, or 0
# nc: number of cells
# nloc: number of vertices of a cell
# dim: dimension, 2 or 3
# y: output dof vector. The kernel adds to it.
function conv_apply_kernel(cells, vdof, cvn, vol, cvel, tau, x, rdt, nc, nloc, dim, y)
    # one thread for each cell and local vertex. The sums into a dof do not depend on the order.
    for idx = 1:nc * nloc
        c = div(idx - 1, nloc) + 1
        a = mod(idx - 1, nloc) + 1
        f = 1.0 / (dim * vol[c])
        g = 0.0
        xs = 0.0
        # running sums over the vertices of the cell: the derivative of x along c and the sum of x
        for b = 1:nloc
            wb = 0.0
            for k = 1:3
                wb -= f * cvel[c, k] * cvn[c, 3 * (b - 1) + k]
            end
            vb = cells[c, b]
            dofb = vdof[vb]
            xval = x[dofb]
            g += wb * xval
            xs += xval
        end
        wa = 0.0
        for k = 1:3
            wa -= f * cvel[c, k] * cvn[c, 3 * (a - 1) + k]
        end
        va = cells[c, a]
        d = vdof[va]
        y[d] = y[d] + vol[c] * ((1.0 / (dim + 1) + tau[c] * wa) * g + tau[c] * wa * xs * rdt / (dim + 1))
    end
    return nothing
end

# conv_diag_kernel(cells, vdof, cvn, vol, cvel, tau, rdt, nc, nloc, dim, diag)
#
# Add the diagonal entries of the convection with SUPG to diag. Same terms as conv_apply_kernel, for x = e_a.
#
# cells: vertex numbers of each cell, nc by nloc
# vdof: dof of each vertex
# cvn: area vectors of the faces opposite each vertex, nc by 3 * nloc
# vol: measure of each cell
# cvel: velocity of each cell, nc by 3
# tau: stabilization parameter of each cell
# rdt: 1 / dt
# nc: number of cells
# nloc: number of vertices of a cell
# dim: dimension, 2 or 3
# diag: output dof vector. The kernel adds to it.
function conv_diag_kernel(cells, vdof, cvn, vol, cvel, tau, rdt, nc, nloc, dim, diag)
    for idx = 1:nc * nloc
        c = div(idx - 1, nloc) + 1
        a = mod(idx - 1, nloc) + 1
        f = 1.0 / (dim * vol[c])
        wa = 0.0
        for k = 1:3
            wa -= f * cvel[c, k] * cvn[c, 3 * (a - 1) + k]
        end
        va = cells[c, a]
        d = vdof[va]
        diag[d] = diag[d] + vol[c] * ((1.0 / (dim + 1) + tau[c] * wa) * wa + tau[c] * wa * rdt / (dim + 1))
    end
    return nothing
end

# grad_scatter_kernel(cells, vdof, cvn, vol, p, comp, nc, nloc, dim, out)
#
# Add the gradient load (grad p, phi_a) for one velocity component to out. The gradient of p is constant in a cell.
#
# cells: vertex numbers of each cell, nc by nloc
# vdof: dof of each vertex
# cvn: area vectors of the faces opposite each vertex, nc by 3 * nloc
# vol: measure of each cell
# p: pressure dof vector
# comp: component, 1 to 3
# nc: number of cells
# nloc: number of vertices of a cell
# dim: dimension, 2 or 3
# out: output dof vector. The kernel adds to it.
function grad_scatter_kernel(cells, vdof, cvn, vol, p, comp, nc, nloc, dim, out)
    for idx = 1:nc * nloc
        c = div(idx - 1, nloc) + 1
        a = mod(idx - 1, nloc) + 1
        gk = 0.0
        for b = 1:nloc
            vb = cells[c, b]
            dofb = vdof[vb]
            gk -= p[dofb] * cvn[c, 3 * (b - 1) + comp]
        end
        va = cells[c, a]
        d = vdof[va]
        out[d] = out[d] + gk / (dim * (dim + 1))
    end
    return nothing
end

# pforce_scatter_kernel(cells, vdof, cvn, p, comp, nc, nloc, dim, out)
#
# Add the pressure term of the weak form with the divergence of the test function, -(p, d phi_a / dx_k), to out.
# In a cell it is the mean pressure times the area vector component, divided by dim. The force on a boundary uses it.
#
# cells: vertex numbers of each cell, nc by nloc
# vdof: dof of each vertex
# cvn: area vectors of the faces opposite each vertex, nc by 3 * nloc
# p: pressure dof vector
# comp: component, 1 to 3
# nc: number of cells
# nloc: number of vertices of a cell
# dim: dimension, 2 or 3
# out: output dof vector. The kernel adds to it.
function pforce_scatter_kernel(cells, vdof, cvn, p, comp, nc, nloc, dim, out)
    for idx = 1:nc * nloc
        c = div(idx - 1, nloc) + 1
        a = mod(idx - 1, nloc) + 1
        ps = 0.0
        for b = 1:nloc
            vb = cells[c, b]
            dofb = vdof[vb]
            ps += p[dofb]
        end
        va = cells[c, a]
        d = vdof[va]
        out[d] = out[d] + ps / nloc * cvn[c, 3 * (a - 1) + comp] / dim
    end
    return nothing
end

# div_scatter_kernel(cells, vdof, cvn, ux, uy, uz, nc, nloc, dim, out)
#
# Add the divergence load (div u, phi_a) to out. In a cell, div u is constant, and every vertex gets |K| div u / (dim + 1).
#
# cells: vertex numbers of each cell, nc by nloc
# vdof: dof of each vertex
# cvn: area vectors of the faces opposite each vertex, nc by 3 * nloc
# ux: first velocity component of each dof
# uy: second velocity component of each dof
# uz: third velocity component of each dof
# nc: number of cells
# nloc: number of vertices of a cell
# dim: dimension, 2 or 3
# out: output dof vector. The kernel adds to it.
function div_scatter_kernel(cells, vdof, cvn, ux, uy, uz, nc, nloc, dim, out)
    for idx = 1:nc * nloc
        c = div(idx - 1, nloc) + 1
        a = mod(idx - 1, nloc) + 1
        s = 0.0
        for b = 1:nloc
            vb = cells[c, b]
            d = vdof[vb]
            s -= ux[d] * cvn[c, 3 * (b - 1) + 1] + uy[d] * cvn[c, 3 * (b - 1) + 2] + uz[d] * cvn[c, 3 * (b - 1) + 3]
        end
        va = cells[c, a]
        da = vdof[va]
        out[da] = out[da] + s / (dim * (dim + 1))
    end
    return nothing
end

# pstab_scatter_kernel(cells, vdof, cvn, vol, tau, p, nc, nloc, dim, out)
#
# Add the pressure stabilization (tau grad p, grad phi_a) to out. It is the stiffness matrix with the weight tau in each cell.
#
# cells: vertex numbers of each cell, nc by nloc
# vdof: dof of each vertex
# cvn: area vectors of the faces opposite each vertex, nc by 3 * nloc
# vol: measure of each cell
# tau: stabilization parameter of each cell
# p: pressure dof vector
# nc: number of cells
# nloc: number of vertices of a cell
# dim: dimension, 2 or 3
# out: output dof vector. The kernel adds to it.
function pstab_scatter_kernel(cells, vdof, cvn, vol, tau, p, nc, nloc, dim, out)
    for idx = 1:nc * nloc
        c = div(idx - 1, nloc) + 1
        a = mod(idx - 1, nloc) + 1
        s = 0.0
        # the product of the two gradients: sum over components of n_a,k times sum over b of p_b n_b,k
        for k = 1:3
            gk = 0.0
            for b = 1:nloc
                vb = cells[c, b]
                dofb = vdof[vb]
                gk += p[dofb] * cvn[c, 3 * (b - 1) + k]
            end
            s += cvn[c, 3 * (a - 1) + k] * gk
        end
        va = cells[c, a]
        d = vdof[va]
        out[d] = out[d] + tau[c] * s / (dim * dim * vol[c])
    end
    return nothing
end

# lumped_mass_kernel(vol, cells, vdof, nc, nloc, dim, out)
#
# Add the lumped mass to out. Each vertex of a cell gets the cell measure divided by (dim + 1).
#
# vol: measure of each cell
# cells: vertex numbers of each cell, nc by nloc
# vdof: dof of each vertex
# nc: number of cells
# nloc: number of vertices of a cell
# dim: dimension, 2 or 3
# out: output dof vector. The kernel adds to it.
function lumped_mass_kernel(vol, cells, vdof, nc, nloc, dim, out)
    for idx = 1:nc * nloc
        c = div(idx - 1, nloc) + 1
        a = mod(idx - 1, nloc) + 1
        va = cells[c, a]
        d = vdof[va]
        out[d] = out[d] + vol[c] / (dim + 1)
    end
    return nothing
end

# facet_flux_kernel(fv, vdof, area, nrm, ux, uy, uz, nf, nfv, flux)
#
# Flux of the velocity through each boundary facet. The velocity is linear on the facet, so the integral
# is the facet measure times the normal component of the mean of the vertex values.
#
# fv: vertex numbers of each facet, nf by nfv
# vdof: dof of each vertex
# area: measure of each facet
# nrm: outward unit normal of each facet, nf by 3
# ux: first velocity component of each dof
# uy: second velocity component of each dof
# uz: third velocity component of each dof
# nf: number of facets
# nfv: number of vertices of a facet
# flux: output, one entry for each facet
function facet_flux_kernel(fv, vdof, area, nrm, ux, uy, uz, nf, nfv, flux)
    for f = 1:nf
        sx = 0.0
        sy = 0.0
        sz = 0.0
        # running sums over the vertices of the facet
        for a = 1:nfv
            va = fv[f, a]
            d = vdof[va]
            sx += ux[d]
            sy += uy[d]
            sz += uz[d]
        end
        flux[f] = area[f] * (sx * nrm[f, 1] + sy * nrm[f, 2] + sz * nrm[f, 3]) / nfv
    end
    return nothing
end

# smagorinsky_kernel(cells, vdof, cvn, vol, ux, uy, uz, nc, nloc, dim, cs, nut)
#
# Eddy viscosity of the Smagorinsky model in each cell: nut = (cs h)^2 |S|. The velocity is P1, so its gradient is constant in the cell.
# The length h is the cell measure to the power 1/dim. The norm |S| is sqrt(2 S_ij S_ij) of the symmetric part S of the gradient.
#
# cells: vertex numbers of each cell, nc by nloc
# vdof: dof of each vertex
# cvn: area vectors of the faces opposite each vertex, nc by 3 * nloc
# vol: measure of each cell
# ux: first velocity component of each dof
# uy: second velocity component of each dof
# uz: third velocity component of each dof (zero in 2-D)
# nc: number of cells
# nloc: number of vertices of a cell
# dim: dimension, 2 or 3
# cs: Smagorinsky constant
# nut: output, one entry for each cell
function smagorinsky_kernel(cells, vdof, cvn, vol, ux, uy, uz, nc, nloc, dim, cs, nut)
    for c = 1:nc
        f = 1.0 / (dim * vol[c])
        g11 = 0.0
        g12 = 0.0
        g13 = 0.0
        g21 = 0.0
        g22 = 0.0
        g23 = 0.0
        g31 = 0.0
        g32 = 0.0
        g33 = 0.0
        # running sums over the vertices: g_ij = d u_i / d x_j, with grad phi_a = -f * (area vector of the opposite face)
        for a = 1:nloc
            va = cells[c, a]
            d = vdof[va]
            w1 = -f * cvn[c, 3 * (a - 1) + 1]
            w2 = -f * cvn[c, 3 * (a - 1) + 2]
            w3 = -f * cvn[c, 3 * (a - 1) + 3]
            g11 += ux[d] * w1
            g12 += ux[d] * w2
            g13 += ux[d] * w3
            g21 += uy[d] * w1
            g22 += uy[d] * w2
            g23 += uy[d] * w3
            g31 += uz[d] * w1
            g32 += uz[d] * w2
            g33 += uz[d] * w3
        end
        s2 = 2.0 * (g11 * g11 + g22 * g22 + g33 * g33) + (g12 + g21) * (g12 + g21) + (g13 + g31) * (g13 + g31) + (g23 + g32) * (g23 + g32)
        hd = exp(log(vol[c]) / dim)
        nut[c] = cs * cs * hd * hd * sqrt(s2)
    end
    return nothing
end

# eddy_scatter_kernel(cells, vdof, cvn, vol, nut, x, nc, nloc, dim, y)
#
# Add the viscous term of the eddy viscosity of a dof vector x to y: y_a = sum over cells of |K| nut grad phi_a . grad x.
# The gradient of x is constant in the cell.
#
# cells: vertex numbers of each cell, nc by nloc
# vdof: dof of each vertex
# cvn: area vectors of the faces opposite each vertex, nc by 3 * nloc
# vol: measure of each cell
# nut: eddy viscosity of each cell
# x: input dof vector
# nc: number of cells
# nloc: number of vertices of a cell
# dim: dimension, 2 or 3
# y: output dof vector. The kernel adds to it.
function eddy_scatter_kernel(cells, vdof, cvn, vol, nut, x, nc, nloc, dim, y)
    # one thread for each cell and local vertex. The sums into a dof do not depend on the order.
    for idx = 1:nc * nloc
        c = div(idx - 1, nloc) + 1
        a = mod(idx - 1, nloc) + 1
        f = 1.0 / (dim * vol[c])
        s = 0.0
        # running sum over the vertices b of the cell: x_b (n_a . n_b), with n the area vectors
        for b = 1:nloc
            vb = cells[c, b]
            dofb = vdof[vb]
            dot = 0.0
            for k = 1:3
                dot += cvn[c, 3 * (a - 1) + k] * cvn[c, 3 * (b - 1) + k]
            end
            s += x[dofb] * dot
        end
        va = cells[c, a]
        d = vdof[va]
        y[d] = y[d] + vol[c] * nut[c] * f * f * s
    end
    return nothing
end

# end of computing kernels

# ── The solver ───────────────────────────────────────────────────────────

# The data of a flow problem on the finest level of a mesh list.
mutable struct Flow
    be::Backend
    dim::Int
    nu::Float64
    dt::Float64
    force::Vector{Float64}   # constant body force
    Lv::Level                # the level of the velocity: matrices M and K, and the mask of the velocity
    mgP::Multigrid           # the multigrid of the pressure
    ux::Any
    uy::Any
    uz::Any
    p::Any
    cvel::Any
    tau::Any
    tau0::Any                # zeros: SUPG off in the force residual
    dA::Any                  # diagonal of the matrix of the momentum step
    eA::Any                  # edge entries of M / dt + nu K
    mlump::Any
    mlinv::Any               # mask / lumped mass
    dinvA::Any
    pstab::Float64           # factor of the pressure stabilization
    work::Vector{Any}        # work vectors
    supg::Float64            # factor of the SUPG parameter of the convection (1 = standard, 0 = off)
    tauc::Any                # supg * tau, for each cell
    smag::Float64            # Smagorinsky constant (0 = no subgrid model)
    nut::Any                 # eddy viscosity of each cell
end

# Return the dofs of the level L that lie on the boundary facets with a marker in markers.
function marker_dofs(L::Level, markers::Vector{Int})
    return findall(x -> x == 0.0, dirichlet_mask(L, L.facets, markers))
end

# Make a flow problem. velMarkers are the markers where the velocity is fixed. outMarkers are the markers where the
# pressure is fixed (the outlet). The multigrid of the pressure uses all the meshes of the hierarchy.
function Flow(be::Backend, meshes::Vector; nu::Float64, dt::Float64, velMarkers::Vector{Int}, outMarkers::Vector{Int},
              force::Vector{Float64} = [0.0, 0.0, 0.0], pstab::Float64 = 1.0, supg::Float64 = 1.0, smag::Float64 = 0.0)
    m = meshes[end]
    mgP = Multigrid(be, meshes, outMarkers; pin = isempty(outMarkers))
    Lv = Level(be, m)
    Lv.facets = boundary_facets(m)
    set_mask!(Lv, dirichlet_mask(Lv, Lv.facets, velMarkers))
    n = Lv.nd
    work = Any[newvec(Lv) for _ in 1:10]
    F = Flow(be, m.dim, nu, dt, force, Lv, mgP, newvec(Lv), newvec(Lv), newvec(Lv), newvec(mgP.levels[end]),
             be.alloc(Float64, Lv.nc, 3), be.alloc(Float64, Lv.nc), be.alloc(Float64, Lv.nc),
             newvec(Lv), be.alloc(Float64, size(m.edges, 1)), newvec(Lv), newvec(Lv), newvec(Lv), pstab, work, supg, be.alloc(Float64, Lv.nc), smag, be.alloc(Float64, Lv.nc))
    # the matrix M / dt + nu K of the momentum step
    kcall(be, vec_axpy_kernel, 1.0 / dt, Lv.d_mdiag, F.dA, n)
    kcall(be, vec_axpy_kernel, nu, Lv.d_diag, F.dA, n)
    kcall(be, vec_axpy_kernel, 1.0 / dt, Lv.d_medge, F.eA, size(m.edges, 1))
    kcall(be, vec_axpy_kernel, nu, Lv.d_edge, F.eA, size(m.edges, 1))
    kcall(be, lumped_mass_kernel, Lv.d_vol, Lv.d_cells, Lv.d_vdof, Lv.nc, Lv.nloc, Lv.dim, F.mlump)
    mlHost = be.host(F.mlump)
    F.mlinv = be.dev([Lv.mask[i] / mlHost[i] for i in 1:n])
    return F
end

# Set the velocity at the dofs of the markers to fn(x), a vector of 3 numbers. A later call overwrites the earlier
# values at a dof that belongs to both sets of markers.
function set_velocity!(F::Flow, markers::Vector{Int}, fn::Function)
    Lv = F.Lv
    be = F.be
    ux = be.host(F.ux); uy = be.host(F.uy); uz = be.host(F.uz)
    for d in marker_dofs(Lv, markers)
        v = fn(Lv.m.pts[Lv.rep[d], :])
        ux[d] = v[1]; uy[d] = v[2]; uz[d] = v[3]
    end
    F.ux = be.dev(ux); F.uy = be.dev(uy); F.uz = be.dev(uz)
    return F
end

# Set the interior velocity everywhere to fn(x), then call set_velocity! to fix the boundary values.
function set_initial!(F::Flow, fn::Function)
    Lv = F.Lv
    be = F.be
    ux = zeros(Lv.nd); uy = zeros(Lv.nd); uz = zeros(Lv.nd)
    for d in 1:Lv.nd
        v = fn(Lv.m.pts[Lv.rep[d], :])
        ux[d] = v[1]; uy[d] = v[2]; uz[d] = v[3]
    end
    F.ux = be.dev(ux); F.uy = be.dev(uy); F.uz = be.dev(uz)
    return F
end

# Update the velocity of the cells and the stabilization parameter from the current velocity.
function update_cells!(F::Flow)
    Lv = F.Lv
    be = F.be
    kcall(be, cell_velocity_kernel, Lv.d_cells, Lv.d_vdof, F.ux, F.uy, F.uz, Lv.nc, Lv.nloc, F.cvel)
    kcall(be, cell_tau_kernel, F.cvel, Lv.d_cvn, Lv.d_vol, Lv.nc, Lv.nloc, Lv.dim, F.nu, F.dt, F.tau)
    kcall(be, vec_zero_kernel, F.tauc, Lv.nc)
    kcall(be, vec_axpy_kernel, F.supg, F.tau, F.tauc, Lv.nc)
    F.smag > 0.0 && kcall(be, smagorinsky_kernel, Lv.d_cells, Lv.d_vdof, Lv.d_cvn, Lv.d_vol, F.ux, F.uy, F.uz, Lv.nc, Lv.nloc, Lv.dim, F.smag, F.nut)
    # the diagonal of the momentum matrix, for the Jacobi preconditioner
    d = newvec(Lv)
    kcall(be, vec_copy_kernel, F.dA, d, Lv.nd)
    kcall(be, conv_diag_kernel, Lv.d_cells, Lv.d_vdof, Lv.d_cvn, Lv.d_vol, F.cvel, F.tauc, 1.0 / F.dt, Lv.nc, Lv.nloc, Lv.dim, d)
    dh = be.host(d)
    F.dinvA = be.dev([Lv.mask[i] / dh[i] for i in 1:Lv.nd])
    return F
end

# y = A x for the momentum step, with the Dirichlet rows replaced by the identity.
function momentum_apply!(F::Flow, x, y)
    Lv = F.Lv
    be = F.be
    n = Lv.nd
    kcall(be, sym_matvec_kernel, F.dA, F.eA, Lv.d_adjOff, Lv.d_adjEdge, Lv.d_adjOther, Lv.d_mask, x, n, y)
    xm = F.work[9]; yc = F.work[10]
    kcall(be, vec_mul_kernel, Lv.d_mask, x, n, xm)
    kcall(be, vec_zero_kernel, yc, n)
    kcall(be, conv_apply_kernel, Lv.d_cells, Lv.d_vdof, Lv.d_cvn, Lv.d_vol, F.cvel, F.tauc, xm, 1.0 / F.dt, Lv.nc, Lv.nloc, Lv.dim, yc)
    kcall(be, vec_mul_kernel, Lv.d_mask, yc, n, yc)
    kcall(be, vec_axpy_kernel, 1.0, yc, y, n)
    return y
end

# Solve A x = b with BiCGStab and the Jacobi preconditioner. Return the number of iterations.
function bicgstab!(F::Flow, x, b; tol::Float64 = 1e-10, maxit::Int = 400)
    Lv = F.Lv
    be = F.be
    n = Lv.nd
    r, r0, p, v, s, t, ph, sh = F.work[1:8]
    kcall(be, vec_zero_kernel, x, n)
    kcall(be, vec_copy_kernel, b, r, n)
    kcall(be, vec_copy_kernel, b, r0, n)
    kcall(be, vec_zero_kernel, p, n)
    kcall(be, vec_zero_kernel, v, n)
    bnorm = sqrt(vdot(Lv, b, b))
    bnorm == 0.0 && return 0
    rho = 1.0; alpha = 1.0; omega = 1.0
    for it in 1:maxit
        rho1 = vdot(Lv, r0, r)
        beta = (rho1 / rho) * (alpha / omega)
        # p = r + beta (p - omega v)
        kcall(be, vec_axpy_kernel, -omega, v, p, n)
        kcall(be, vec_xpay_kernel, r, beta, p, n)
        kcall(be, vec_mul_kernel, F.dinvA, p, n, ph)
        momentum_apply!(F, ph, v)
        alpha = rho1 / vdot(Lv, r0, v)
        kcall(be, vec_copy_kernel, r, s, n)
        kcall(be, vec_axpy_kernel, -alpha, v, s, n)
        if sqrt(vdot(Lv, s, s)) < tol * bnorm
            kcall(be, vec_axpy_kernel, alpha, ph, x, n)
            return it
        end
        kcall(be, vec_mul_kernel, F.dinvA, s, n, sh)
        momentum_apply!(F, sh, t)
        omega = vdot(Lv, t, s) / vdot(Lv, t, t)
        kcall(be, vec_axpy_kernel, alpha, ph, x, n)
        kcall(be, vec_axpy_kernel, omega, sh, x, n)
        kcall(be, vec_copy_kernel, s, r, n)
        kcall(be, vec_axpy_kernel, -omega, t, r, n)
        rho = rho1
        sqrt(vdot(Lv, r, r)) < tol * bnorm && return it
    end
    return maxit
end

# Return the vector of component k of the velocity.
velocity_component(F::Flow, k::Int) = k == 1 ? F.ux : k == 2 ? F.uy : F.uz

# Return the residual of the momentum equation of component k, without the time derivative: M f - G p - (C + nu K) u.
# With full = false, the pressure term has the non-integrated form of the time step.
# With full = true, the pressure term has the divergence form of the test function, and the convection has no SUPG term.
# The sum of the full residual over the dofs of a boundary marker is the force of the fluid on that boundary (the drag).
function momentum_residual!(F::Flow, k::Int, r; full::Bool = false)
    Lv = F.Lv
    be = F.be
    n = Lv.nd
    u = velocity_component(F, k)
    kcall(be, vec_zero_kernel, r, n)
    kcall(be, vec_axpy_kernel, F.force[k], F.mlump, r, n)
    t = F.work[9]
    # viscous term, the stiffness without the mask
    kcall(be, vec_zero_kernel, t, n)
    apply!(Lv, u, t; masked = false)
    kcall(be, vec_axpy_kernel, -F.nu, t, r, n)
    # eddy viscosity of the subgrid model, with the value of the start of the step (it is not in the matrix)
    if F.smag > 0.0
        kcall(be, vec_zero_kernel, t, n)
        kcall(be, eddy_scatter_kernel, Lv.d_cells, Lv.d_vdof, Lv.d_cvn, Lv.d_vol, F.nut, u, Lv.nc, Lv.nloc, Lv.dim, t)
        kcall(be, vec_axpy_kernel, -1.0, t, r, n)
    end
    # convection
    kcall(be, vec_zero_kernel, t, n)
    kcall(be, conv_apply_kernel, Lv.d_cells, Lv.d_vdof, Lv.d_cvn, Lv.d_vol, F.cvel, full ? F.tau0 : F.tauc, u, 0.0, Lv.nc, Lv.nloc, Lv.dim, t)
    kcall(be, vec_axpy_kernel, -1.0, t, r, n)
    # pressure
    pl = F.mgP.levels[end]
    kcall(be, vec_zero_kernel, t, n)
    if full
        # the kernel gives -(p, d phi_a / dx_k). The residual has the opposite sign.
        kcall(be, pforce_scatter_kernel, Lv.d_cells, Lv.d_vdof, Lv.d_cvn, F.p, k, Lv.nc, Lv.nloc, Lv.dim, t)
        kcall(be, vec_axpy_kernel, -1.0, t, r, n)
    else
        kcall(be, grad_scatter_kernel, Lv.d_cells, Lv.d_vdof, Lv.d_cvn, Lv.d_vol, F.p, k, Lv.nc, Lv.nloc, Lv.dim, t)
        kcall(be, vec_axpy_kernel, -1.0, t, r, n)
    end
    return r
end

# One time step. Return a named tuple with the iteration counts and the change of the velocity.
function step!(F::Flow; tol::Float64 = 1e-10, ptol::Float64 = 1e-10)
    Lv = F.Lv
    be = F.be
    n = Lv.nd
    dim = Lv.dim
    update_cells!(F)
    # momentum: solve for the increment of each component, which is zero at the fixed dofs
    its = Int[]
    delta = [newvec(Lv) for _ in 1:3]
    rhs = newvec(Lv)
    for k in 1:dim
        momentum_residual!(F, k, rhs)
        kcall(be, vec_mul_kernel, Lv.d_mask, rhs, n, rhs)
        push!(its, bicgstab!(F, delta[k], rhs; tol = tol))
    end
    change = 0.0
    uOld = [be.host(velocity_component(F, k)) for k in 1:3]
    for k in 1:dim
        kcall(be, vec_axpy_kernel, 1.0, delta[k], velocity_component(F, k), n)
    end
    # pressure: K phi = -(D u* + K_tau p) / dt, with phi = 0 at the outlet
    pl = F.mgP.levels[end]
    r = newvec(pl)
    t = newvec(pl)
    kcall(be, div_scatter_kernel, Lv.d_cells, Lv.d_vdof, Lv.d_cvn, F.ux, F.uy, F.uz, Lv.nc, Lv.nloc, Lv.dim, t)
    kcall(be, vec_axpy_kernel, -1.0 / F.dt, t, r, n)
    if F.pstab != 0.0
        kcall(be, vec_zero_kernel, t, n)
        kcall(be, pstab_scatter_kernel, Lv.d_cells, Lv.d_vdof, Lv.d_cvn, Lv.d_vol, F.tau, F.p, Lv.nc, Lv.nloc, Lv.dim, t)
        kcall(be, vec_axpy_kernel, -F.pstab / F.dt, t, r, n)
    end
    kcall(be, vec_mul_kernel, pl.d_mask, r, n, r)
    phi = newvec(pl)
    pits = 0
    if length(F.mgP.levels) == 1
        pre! = (z, rr) -> kcall(be, vec_mul_kernel, pl.d_dinv, rr, n, z)
        pits = pcg!(pl, phi, r, pre!; tol = ptol, maxit = 4000)[1]
    else
        pits = mg_pcg!(F.mgP, phi, r; tol = ptol, maxit = 100)[1]
    end
    # update: u = u* - dt G phi / M_L, p = p + phi
    for k in 1:dim
        kcall(be, vec_zero_kernel, t, n)
        kcall(be, grad_scatter_kernel, Lv.d_cells, Lv.d_vdof, Lv.d_cvn, Lv.d_vol, phi, k, Lv.nc, Lv.nloc, Lv.dim, t)
        kcall(be, vec_mul_kernel, F.mlinv, t, n, t)
        kcall(be, vec_axpy_kernel, -F.dt, t, velocity_component(F, k), n)
    end
    kcall(be, vec_axpy_kernel, 1.0, phi, F.p, n)
    for k in 1:dim
        change = max(change, maximum(abs.(be.host(velocity_component(F, k)) .- uOld[k])))
    end
    return (momentum = its, pressure = pits, change = change)
end

# Run steps until the change of the velocity in one step is below tol, or maxSteps steps. Return the list of changes.
function run_to_steady!(F::Flow; tol::Float64 = 1e-9, maxSteps::Int = 500, verbose::Bool = false)
    hist = Float64[]
    for s in 1:maxSteps
        st = step!(F)
        push!(hist, st.change)
        verbose && @printf("    step %4d  change %.3e  momentum %s  pressure %d\n", s, st.change, string(st.momentum), st.pressure)
        st.change < tol && break
    end
    return hist
end

# Return the bulk velocity of component k: the integral of the velocity over the mesh divided by the volume.
function bulk_velocity(F::Flow, k::Int)
    Lv = F.Lv
    be = F.be
    ml = be.host(F.mlump)
    u = be.host(velocity_component(F, k))
    return sum(ml .* u) / sum(ml)
end

# Set the body force of component k to base + relax (target - bulk) / dt. This is a proportional control. A step with the force
# changes the bulk velocity by dt times the force, so relax = 1 would remove the whole error in the next step. A control that adds
# to the force in each step (an integral) makes the bulk velocity swing, because the force then is the second integral of the error.
# Return the new force.
function bulk_control!(F::Flow, k::Int, target::Float64, base::Float64; relax::Float64 = 0.5)
    F.force[k] = base + relax * (target - bulk_velocity(F, k)) / F.dt
    return F.force[k]
end

# Return the force of the fluid on the boundary at the markers, one number for each component.
# It is the sum of the full residual at their dofs.
function boundary_reaction(F::Flow, markers::Vector{Int})
    be = F.be
    update_cells!(F)
    dofs = marker_dofs(F.Lv, markers)
    out = zeros(3)
    r = newvec(F.Lv)
    for k in 1:F.dim
        momentum_residual!(F, k, r; full = true)
        out[k] = sum(be.host(r)[dofs])
    end
    return out
end

# Return the flux of the velocity through the boundary facets with a marker in markers.
function boundary_flux(F::Flow, markers::Vector{Int})
    L = F.Lv
    be = F.be
    sel = [f for f in eachindex(L.facets.mark) if L.facets.mark[f] in markers]
    isempty(sel) && return 0.0
    nf = length(sel)
    d_area = be.alloc(Float64, nf)
    d_nrm = be.alloc(Float64, nf, 3)
    kcall(be, facet_area_kernel, L.d_cvn, be.dev(L.facets.cell[sel]), be.dev(L.facets.opp[sel]), nf, d_area, d_nrm)
    d_flux = be.alloc(Float64, nf)
    kcall(be, facet_flux_kernel, be.dev(L.facets.fv[sel, :]), L.d_vdof, d_area, d_nrm, F.ux, F.uy, F.uz, nf, L.dim, d_flux)
    return sum(be.host(d_flux))
end

# Return the integral of the divergence of the velocity: the sum of the divergence load over all dofs.
function divergence_integral(F::Flow)
    L = F.Lv
    be = F.be
    t = newvec(L)
    kcall(be, div_scatter_kernel, L.d_cells, L.d_vdof, L.d_cvn, F.ux, F.uy, F.uz, L.nc, L.nloc, L.dim, t)
    return sum(be.host(t))
end
