# Diffusion solver of the test solvers (package S2 of solver_test_plan.md).
# It solves -Laplace(u) = f with Dirichlet and Neumann conditions on the marked parts of the
# boundary. The code is driver code: it calls the kernels of core.jl through a Backend.

# Return the vertex vector of a dof vector (host arrays).
function dof_to_vertex(L::Level, udof::Vector{Float64})
    be = L.be
    uv = be.alloc(Float64, L.nv)
    kcall(be, gather_dof_kernel, L.d_vdof, be.dev(udof), L.nv, uv)
    return be.host(uv)
end

# Add the Neumann load of the boundary facets with a marker in the list to the device vector b.
# The flux of a facet is the dot product of gradex at the facet center with the outward normal.
function neumann_load!(L::Level, b, markers::Vector{Int}, gradex::Function)
    be = L.be
    sel = [f for f in eachindex(L.facets.mark) if L.facets.mark[f] in markers]
    isempty(sel) && return b
    nf = length(sel)
    fv = L.facets.fv[sel, :]
    d_area = be.alloc(Float64, nf)
    d_nrm = be.alloc(Float64, nf, 3)
    kcall(be, facet_area_kernel, L.d_cvn, be.dev(L.facets.cell[sel]), be.dev(L.facets.opp[sel]), nf, d_area, d_nrm)
    nrm = be.host(d_nrm)
    flux = zeros(nf)
    for i in 1:nf
        x = zeros(3)
        for a in 1:L.dim
            x .+= L.m.pts[fv[i, a], :] ./ L.dim
        end
        gr = gradex(x)
        flux[i] = gr[1] * nrm[i, 1] + gr[2] * nrm[i, 2] + gr[3] * nrm[i, 3]
    end
    kcall(be, facet_load_kernel, be.dev(fv), L.d_vdof, d_area, be.dev(flux), nf, L.dim, b)
    return b
end

# Solve -Laplace(u) = f on the finest level of the multigrid. The Dirichlet values come from
# uex. The mesh must have at least one Dirichlet dof. Return a NamedTuple with the dof vector
# u, the vertex vector uv, the iteration count and the residual history.
# The multigrid was built with the Dirichlet markers. The Neumann markers list the facets
# that get the flux of gradex. Facets with another marker get a zero flux.
function solve_poisson(mg::Multigrid, uex::Function, f::Function, gradex::Function;
                       neumann::Vector{Int} = Int[], tol::Float64 = 1e-12, maxit::Int = 300)
    L = mg.levels[end]
    be = L.be
    n = L.nd
    pts = L.m.pts
    gdof = [uex(pts[L.rep[d], :]) for d in 1:n]
    fdof = [f(pts[L.rep[d], :]) for d in 1:n]
    gfix = [(1.0 - L.mask[d]) * gdof[d] for d in 1:n]
    # right-hand side: the load of the source, the load of the flux, and the lift of the fixed values
    b = newvec(L)
    apply!(L, be.dev(fdof), b; mass = true, masked = false)
    neumann_load!(L, b, neumann, gradex)
    t = newvec(L)
    apply!(L, be.dev(gfix), t; masked = false)
    kcall(be, vec_sub_kernel, b, t, n, b)
    kcall(be, vec_mul_kernel, b, L.d_mask, n, b)
    x = newvec(L)
    if length(mg.levels) == 1
        precond! = (z, r) -> kcall(be, vec_mul_kernel, L.d_dinv, r, n, z)
        iters, hist = pcg!(L, x, b, precond!; tol = tol, maxit = 4000)
    else
        iters, hist = mg_pcg!(mg, x, b; tol = tol, maxit = maxit)
    end
    u = be.host(x) .+ gfix
    return (u = u, uv = dof_to_vertex(L, u), iters = iters, hist = hist)
end

# Return the maximum nodal error, the L2 norm and the H1 seminorm of the error of the vertex
# vector uv against the interpolant of uex.
function error_norms(L::Level, uv::Vector{Float64}, uex::Function)
    be = L.be
    pts = L.m.pts
    e = uv .- [uex(pts[v, :]) for v in 1:L.nv]
    de = be.dev(e)
    out = be.alloc(Float64, 1)
    kcall(be, l2_cell_kernel, L.d_cells, L.d_vol, de, L.nc, L.nloc, L.dim, out)
    l2 = sqrt(be.host(out)[1])
    g = be.alloc(Float64, L.nc, 3)
    kcall(be, cell_grad_kernel, L.d_cells, L.d_cvn, L.d_vol, de, L.nc, L.nloc, L.dim, g)
    kcall(be, vec_zero_kernel, out, 1)
    kcall(be, h1_cell_kernel, g, L.d_vol, L.nc, out)
    h1 = sqrt(be.host(out)[1])
    return (max = maximum(abs.(e)), l2 = l2, h1 = h1)
end
