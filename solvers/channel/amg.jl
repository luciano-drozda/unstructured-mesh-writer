# Smoothed-aggregation multigrid for the pressure matrix. The setup runs on the CPU. The V-cycle runs on the
# backend with the CSR kernels of kernels.jl. It needs no mesh hierarchy, so both channel meshes use it.
using SparseArrays, LinearAlgebra, Random

# Return the CSR arrays (ptr, col, val) of a sparse matrix.
function csr_arrays(A::SparseMatrixCSC)
    At = sparse(transpose(A))
    return Vector{Int64}(At.colptr), Vector{Int64}(At.rowval), Vector{Float64}(At.nzval)
end

# Return for each dof its aggregate (1..na). Two dofs are strong neighbours when
# |a_ij| >= theta sqrt(a_ii a_jj). The three passes are those of Vanek, Mandel and Brezina.
function aggregate(A::SparseMatrixCSC, theta::Float64)
    n = size(A, 1)
    d = Vector(diag(A))
    rows = rowvals(A)
    vals = nonzeros(A)
    strong(i, k) = rows[k] != i && abs(vals[k]) >= theta * sqrt(abs(d[i] * d[rows[k]]))
    agg = zeros(Int, n)
    na = 0
    # pass 1: a dof whose strong neighbours are all free starts an aggregate
    for i in 1:n
        agg[i] == 0 || continue
        free = true
        any_strong = false
        for k in nzrange(A, i)
            strong(i, k) || continue
            any_strong = true
            agg[rows[k]] == 0 || (free = false; break)
        end
        (free && any_strong) || continue
        na += 1
        agg[i] = na
        for k in nzrange(A, i)
            strong(i, k) && (agg[rows[k]] = na)
        end
    end
    # pass 2: a free dof joins the aggregate of its strongest aggregated neighbour
    first_pass = copy(agg)
    for i in 1:n
        agg[i] == 0 || continue
        best = 0.0
        for k in nzrange(A, i)
            strong(i, k) && first_pass[rows[k]] > 0 || continue
            v = abs(vals[k])
            v > best && (best = v; agg[i] = first_pass[rows[k]])
        end
    end
    # pass 3: the rest form their own aggregates
    for i in 1:n
        agg[i] == 0 || continue
        na += 1
        agg[i] = na
        for k in nzrange(A, i)
            strong(i, k) && agg[rows[k]] == 0 && (agg[rows[k]] = na)
        end
    end
    return agg, na
end

# The matrix without its weak entries. Each weak a_ij is added to the diagonal of row i as a_ij B_j / B_i, so
# A_filtered B = A B for the near null vector B. A row whose diagonal would become small is not filtered.
# The result smooths the prolongation and keeps the coarse matrices sparse.
function filtered(A::SparseMatrixCSC, theta::Float64, B::Vector{Float64})
    n = size(A, 1)
    d = Vector(diag(A))
    rows = rowvals(A)
    vals = nonzeros(A)
    weak(i, j, k) = i != j && abs(vals[k]) < theta * sqrt(abs(d[i] * d[j]))
    dnew = copy(d)
    for j in 1:n, k in nzrange(A, j)
        weak(rows[k], j, k) && (dnew[rows[k]] += vals[k] * B[j] / B[rows[k]])
    end
    keep_row = [dnew[i] <= 0.1 * d[i] for i in 1:n]
    I = Int[]; J = Int[]; V = Float64[]
    for j in 1:n, k in nzrange(A, j)
        i = rows[k]
        weak(i, j, k) && !keep_row[i] && continue
        push!(I, i); push!(J, j); push!(V, i == j && !keep_row[i] ? dnew[i] : vals[k])
    end
    for i in 1:n
        keep_row[i] && (dnew[i] = d[i])
    end
    return sparse(I, J, V, n, n), dnew
end

# Estimate the largest eigenvalue of D^-1 A with the power method.
function lmax_estimate(A::SparseMatrixCSC, dinv::Vector{Float64}, iters::Int = 25)
    x = rand(Xoshiro(1), size(A, 1)) .- 0.5
    x ./= norm(x)
    lam = 1.0
    for _ in 1:iters
        y = dinv .* (A * x)
        lam = norm(y)
        x = y ./ lam
    end
    return lam
end

struct AMGLevel
    n::Int
    A::NTuple{3,Any}          # ptr, col, val on the backend
    P::Union{Nothing,NTuple{3,Any}}   # prolongation from the next coarser level
    R::Union{Nothing,NTuple{3,Any}}   # restriction to the next coarser level
    dinv::Any
    lmax::Float64
    x::Any
    b::Any
    r::Any
    d::Any
end

struct AMG
    levels::Vector{AMGLevel}
    coarse::NTuple{3,Any}     # pseudo-inverse of the coarsest matrix in CSR form
    deg::Int
end

# Build the hierarchy of the matrix A. dev moves an array to the backend. The matrix may be singular with the
# constant vector as its null space: the coarsest level uses the pseudo-inverse.
function build_amg(A::SparseMatrixCSC, dev; theta::Float64 = 0.1, coarse_max::Int = 600, deg::Int = 2,
                   maxlevels::Int = 12, verbose::Bool = false)
    mats = SparseMatrixCSC{Float64,Int}[A]
    prolong = SparseMatrixCSC{Float64,Int}[]
    lmaxs = Float64[]
    B = ones(size(A, 1))          # the near null vector: the constant on the finest level
    while size(mats[end], 1) > coarse_max && length(mats) < maxlevels
        Ak = mats[end]
        n = size(Ak, 1)
        dinv = 1.0 ./ Vector(diag(Ak))
        lmax = lmax_estimate(Ak, dinv)
        th = theta * 0.5^(length(mats) - 1)
        agg, na = aggregate(Ak, th)
        na < n || break
        # the tentative prolongation reproduces B; the norms of B in the aggregates are the next B
        Bc = zeros(na)
        for i in 1:n
            Bc[agg[i]] += B[i]^2
        end
        Bc .= sqrt.(Bc)
        P0 = sparse(1:n, agg, [B[i] / Bc[agg[i]] for i in 1:n], n, na)
        AF, dF = filtered(Ak, th, B)
        omega = 4.0 / (3.0 * 1.1 * lmax_estimate(AF, 1.0 ./ dF))
        P = P0 - spdiagm(0 => omega ./ dF) * (AF * P0)
        dropzeros!(P)
        Ac = sparse(transpose(P)) * (Ak * P)
        Ac = (Ac + sparse(transpose(Ac))) / 2
        push!(prolong, P)
        push!(mats, Ac)
        push!(lmaxs, 1.1 * lmax)
        B = Bc
    end
    levels = AMGLevel[]
    for k in eachindex(mats)
        Ak = mats[k]
        n = size(Ak, 1)
        dinv = 1.0 ./ Vector(diag(Ak))
        lmax = k <= length(lmaxs) ? lmaxs[k] : 1.1 * lmax_estimate(Ak, dinv)
        P = k <= length(prolong) ? map(dev, csr_arrays(prolong[k])) : nothing
        R = k <= length(prolong) ? map(dev, csr_arrays(sparse(transpose(prolong[k])))) : nothing
        push!(levels, AMGLevel(n, map(dev, csr_arrays(Ak)), P, R, dev(dinv), lmax,
                               dev(zeros(n)), dev(zeros(n)), dev(zeros(n)), dev(zeros(n))))
    end
    nc = size(mats[end], 1)
    E = eigen(Symmetric(Matrix(mats[end])))
    keep = E.values .> 1e-10 * maximum(E.values)
    V = E.vectors[:, keep]
    Ainv = V * Diagonal(1.0 ./ E.values[keep]) * V'
    ptr = collect(Int64, 1:nc:nc * nc + 1)
    col = Vector{Int64}(repeat(1:nc, nc))
    coarse = (dev(ptr), dev(col), dev(vec(Matrix(transpose(Ainv)))))
    if verbose
        nnzs = [nnz(M) for M in mats]
        println(stderr, "amg: levels ", [size(M, 1) for M in mats], " operator complexity ",
                round(sum(nnzs) / nnzs[1]; digits = 2), ", null vectors dropped on the coarsest level: ",
                count(.!keep))
    end
    return AMG(levels, coarse, deg)
end

# Chebyshev smoothing of degree amg.deg on level L, on the range [lmax/8, lmax]. With zeroinit, x starts at zero.
function smooth!(run, amg::AMG, L::AMGLevel, x, b; zeroinit::Bool)
    lmax = L.lmax
    lmin = lmax / 8.0
    theta = 0.5 * (lmax + lmin)
    delta = 0.5 * (lmax - lmin)
    sigma = theta / delta
    rho = 1.0 / sigma
    if zeroinit
        run(fill_kernel, 0.0, L.n, x)
        run(lincomb_kernel, 1.0, b, 0.0, b, L.n, L.r)
    else
        run(residual_kernel, L.A..., x, b, L.n, L.r)
    end
    run(fill_kernel, 0.0, L.n, L.d)
    run(cheb_kernel, L.dinv, L.r, 0.0, 1.0 / theta, L.n, L.d, x)
    for _ = 2:amg.deg
        run(residual_kernel, L.A..., x, b, L.n, L.r)
        rho_new = 1.0 / (2.0 * sigma - rho)
        run(cheb_kernel, L.dinv, L.r, rho_new * rho, 2.0 * rho_new / delta, L.n, L.d, x)
        rho = rho_new
    end
    return nothing
end

# One V-cycle for A x = b on level k, from a zero start vector. The cycle is symmetric.
function vcycle!(run, amg::AMG, k::Int, x, b)
    L = amg.levels[k]
    if k == length(amg.levels)
        run(spmv_kernel, amg.coarse..., b, L.n, x)
        return nothing
    end
    smooth!(run, amg, L, x, b; zeroinit = true)
    Lc = amg.levels[k + 1]
    run(residual_kernel, L.A..., x, b, L.n, L.r)
    run(spmv_kernel, L.R..., L.r, Lc.n, Lc.b)
    vcycle!(run, amg, k + 1, Lc.x, Lc.b)
    run(spmv_add_kernel, L.P..., Lc.x, L.n, x)
    smooth!(run, amg, L, x, b; zeroinit = false)
    return nothing
end
