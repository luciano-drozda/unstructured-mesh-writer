# Kernels of the channel solver (solvers/channel/channel.jl). make_port.jl ports the block between the two
# banner lines with STADE. Sparse matrices are in CSR form: row i holds the entries ptr[i]:ptr[i+1]-1.

# computing kernels
# spmv_kernel(ptr, col, val, x, n, y)
#
# y = A x for a sparse matrix.
#
# ptr: row pointers, length n + 1
# col: column of each entry
# val: value of each entry
# x: input vector
# n: number of rows
# y: output vector
function spmv_kernel(ptr, col, val, x, n, y)
    for i = 1:n
        s = 0.0
        k0 = ptr[i]
        k1 = ptr[i + 1] - 1
        for k = k0:k1
            j = col[k]
            s += val[k] * x[j]
        end
        y[i] = s
    end
    return nothing
end

# spmv_add_kernel(ptr, col, val, x, n, y)
#
# y = y + A x. It is the prolongation of the multigrid cycle.
#
# ptr, col, val: the sparse matrix
# x: input vector
# n: number of rows
# y: vector that receives the sum
function spmv_add_kernel(ptr, col, val, x, n, y)
    for i = 1:n
        s = 0.0
        k0 = ptr[i]
        k1 = ptr[i + 1] - 1
        for k = k0:k1
            j = col[k]
            s += val[k] * x[j]
        end
        y[i] = y[i] + s
    end
    return nothing
end

# residual_kernel(ptr, col, val, x, b, n, r)
#
# r = b - A x.
#
# ptr, col, val: the sparse matrix
# x: current vector
# b: right-hand side
# n: number of rows
# r: residual
function residual_kernel(ptr, col, val, x, b, n, r)
    for i = 1:n
        s = b[i]
        k0 = ptr[i]
        k1 = ptr[i + 1] - 1
        for k = k0:k1
            j = col[k]
            s -= val[k] * x[j]
        end
        r[i] = s
    end
    return nothing
end

# spmv3_kernel(ptr, col, val, mask, x, n, y)
#
# y = mask .* (A x) for the three velocity components.
#
# ptr, col, val: the sparse matrix, the same for each component
# mask: 0 on the wall dofs, 1 elsewhere
# x: input, (n, 3)
# n: number of rows
# y: output, (n, 3)
function spmv3_kernel(ptr, col, val, mask, x, n, y)
    for i = 1:n
        s1 = 0.0
        s2 = 0.0
        s3 = 0.0
        k0 = ptr[i]
        k1 = ptr[i + 1] - 1
        for k = k0:k1
            j = col[k]
            a = val[k]
            s1 += a * x[j, 1]
            s2 += a * x[j, 2]
            s3 += a * x[j, 3]
        end
        y[i, 1] = mask[i] * s1
        y[i, 2] = mask[i] * s2
        y[i, 3] = mask[i] * s3
    end
    return nothing
end

# divergence_kernel(ptr, col, gx, gy, gz, u, scale, n, out)
#
# out = scale * D u, with D the weak divergence: (D u)_a = integral of phi_a div(u).
#
# ptr, col: sparsity
# gx, gy, gz: entries of the integral of phi_a d(phi_b)/dx, /dy, /dz
# u: velocity, (n, 3)
# scale: factor
# n: number of dofs
# out: output vector
function divergence_kernel(ptr, col, gx, gy, gz, u, scale, n, out)
    for i = 1:n
        s = 0.0
        k0 = ptr[i]
        k1 = ptr[i + 1] - 1
        for k = k0:k1
            j = col[k]
            s += gx[k] * u[j, 1] + gy[k] * u[j, 2] + gz[k] * u[j, 3]
        end
        out[i] = scale * s
    end
    return nothing
end

# gradient_kernel(ptr, col, gx, gy, gz, p, n, g)
#
# g = G p, the weak gradient: (G p)_a = integral of phi_a grad(p).
#
# ptr, col, gx, gy, gz: as in divergence_kernel
# p: scalar field
# n: number of dofs
# g: output, (n, 3)
function gradient_kernel(ptr, col, gx, gy, gz, p, n, g)
    for i = 1:n
        s1 = 0.0
        s2 = 0.0
        s3 = 0.0
        k0 = ptr[i]
        k1 = ptr[i + 1] - 1
        for k = k0:k1
            j = col[k]
            s1 += gx[k] * p[j]
            s2 += gy[k] * p[j]
            s3 += gz[k] * p[j]
        end
        g[i, 1] = s1
        g[i, 2] = s2
        g[i, 3] = s3
    end
    return nothing
end

# convection_kernel(cells, grad, vol, u, nc, conv)
#
# Add the skew-symmetric convection term to conv:
# N_a,i = 1/2 (integral of phi_a u_j d(u_i)/dx_j - integral of d(phi_a)/dx_j u_j u_i).
# Both integrals are exact for linear u. The sum of u . N over all dofs is zero.
#
# cells: dofs of each cell, (nc, 4)
# grad: gradient of each shape function, (nc, 4, 3)
# vol: volume of each cell
# u: velocity, (n, 3)
# nc: number of cells
# conv: (n, 3), receives the sum (set it to zero before)
function convection_kernel(cells, grad, vol, u, nc, conv)
    for c = 1:nc
        i1 = cells[c, 1]
        i2 = cells[c, 2]
        i3 = cells[c, 3]
        i4 = cells[c, 4]
        u11 = u[i1, 1]
        u12 = u[i1, 2]
        u13 = u[i1, 3]
        u21 = u[i2, 1]
        u22 = u[i2, 2]
        u23 = u[i2, 3]
        u31 = u[i3, 1]
        u32 = u[i3, 2]
        u33 = u[i3, 3]
        u41 = u[i4, 1]
        u42 = u[i4, 2]
        u43 = u[i4, 3]
        # sums of the vertex values
        t1 = u11 + u21 + u31 + u41
        t2 = u12 + u22 + u32 + u42
        t3 = u13 + u23 + u33 + u43
        # velocity gradient of the cell, dij = d(u_i)/dx_j
        d11 = grad[c, 1, 1] * u11 + grad[c, 2, 1] * u21 + grad[c, 3, 1] * u31 + grad[c, 4, 1] * u41
        d12 = grad[c, 1, 2] * u11 + grad[c, 2, 2] * u21 + grad[c, 3, 2] * u31 + grad[c, 4, 2] * u41
        d13 = grad[c, 1, 3] * u11 + grad[c, 2, 3] * u21 + grad[c, 3, 3] * u31 + grad[c, 4, 3] * u41
        d21 = grad[c, 1, 1] * u12 + grad[c, 2, 1] * u22 + grad[c, 3, 1] * u32 + grad[c, 4, 1] * u42
        d22 = grad[c, 1, 2] * u12 + grad[c, 2, 2] * u22 + grad[c, 3, 2] * u32 + grad[c, 4, 2] * u42
        d23 = grad[c, 1, 3] * u12 + grad[c, 2, 3] * u22 + grad[c, 3, 3] * u32 + grad[c, 4, 3] * u42
        d31 = grad[c, 1, 1] * u13 + grad[c, 2, 1] * u23 + grad[c, 3, 1] * u33 + grad[c, 4, 1] * u43
        d32 = grad[c, 1, 2] * u13 + grad[c, 2, 2] * u23 + grad[c, 3, 2] * u33 + grad[c, 4, 2] * u43
        d33 = grad[c, 1, 3] * u13 + grad[c, 2, 3] * u23 + grad[c, 3, 3] * u33 + grad[c, 4, 3] * u43
        # second moments, exact: integral of u_i u_j = vol/20 (sum_b u_bi u_bj + t_i t_j)
        f = vol[c] / 20.0
        q11 = f * (u11 * u11 + u21 * u21 + u31 * u31 + u41 * u41 + t1 * t1)
        q22 = f * (u12 * u12 + u22 * u22 + u32 * u32 + u42 * u42 + t2 * t2)
        q33 = f * (u13 * u13 + u23 * u23 + u33 * u33 + u43 * u43 + t3 * t3)
        q12 = f * (u11 * u12 + u21 * u22 + u31 * u32 + u41 * u42 + t1 * t2)
        q13 = f * (u11 * u13 + u21 * u23 + u31 * u33 + u41 * u43 + t1 * t3)
        q23 = f * (u12 * u13 + u22 * u23 + u32 * u33 + u42 * u43 + t2 * t3)
        # vertex 1: the integral of phi_a u_j is vol/20 (t_j + u_aj)
        s1 = f * (t1 + u11)
        s2 = f * (t2 + u12)
        s3 = f * (t3 + u13)
        g1 = grad[c, 1, 1]
        g2 = grad[c, 1, 2]
        g3 = grad[c, 1, 3]
        conv[i1, 1] += 0.5 * (s1 * d11 + s2 * d12 + s3 * d13 - g1 * q11 - g2 * q12 - g3 * q13)
        conv[i1, 2] += 0.5 * (s1 * d21 + s2 * d22 + s3 * d23 - g1 * q12 - g2 * q22 - g3 * q23)
        conv[i1, 3] += 0.5 * (s1 * d31 + s2 * d32 + s3 * d33 - g1 * q13 - g2 * q23 - g3 * q33)
        # vertex 2
        s1 = f * (t1 + u21)
        s2 = f * (t2 + u22)
        s3 = f * (t3 + u23)
        g1 = grad[c, 2, 1]
        g2 = grad[c, 2, 2]
        g3 = grad[c, 2, 3]
        conv[i2, 1] += 0.5 * (s1 * d11 + s2 * d12 + s3 * d13 - g1 * q11 - g2 * q12 - g3 * q13)
        conv[i2, 2] += 0.5 * (s1 * d21 + s2 * d22 + s3 * d23 - g1 * q12 - g2 * q22 - g3 * q23)
        conv[i2, 3] += 0.5 * (s1 * d31 + s2 * d32 + s3 * d33 - g1 * q13 - g2 * q23 - g3 * q33)
        # vertex 3
        s1 = f * (t1 + u31)
        s2 = f * (t2 + u32)
        s3 = f * (t3 + u33)
        g1 = grad[c, 3, 1]
        g2 = grad[c, 3, 2]
        g3 = grad[c, 3, 3]
        conv[i3, 1] += 0.5 * (s1 * d11 + s2 * d12 + s3 * d13 - g1 * q11 - g2 * q12 - g3 * q13)
        conv[i3, 2] += 0.5 * (s1 * d21 + s2 * d22 + s3 * d23 - g1 * q12 - g2 * q22 - g3 * q23)
        conv[i3, 3] += 0.5 * (s1 * d31 + s2 * d32 + s3 * d33 - g1 * q13 - g2 * q23 - g3 * q33)
        # vertex 4
        s1 = f * (t1 + u41)
        s2 = f * (t2 + u42)
        s3 = f * (t3 + u43)
        g1 = grad[c, 4, 1]
        g2 = grad[c, 4, 2]
        g3 = grad[c, 4, 3]
        conv[i4, 1] += 0.5 * (s1 * d11 + s2 * d12 + s3 * d13 - g1 * q11 - g2 * q12 - g3 * q13)
        conv[i4, 2] += 0.5 * (s1 * d21 + s2 * d22 + s3 * d23 - g1 * q12 - g2 * q22 - g3 * q23)
        conv[i4, 3] += 0.5 * (s1 * d31 + s2 * d32 + s3 * d33 - g1 * q13 - g2 * q23 - g3 * q33)
    end
    return nothing
end

# cfl_kernel(cells, grad, vol, u, dt, nc, cfl)
#
# Add an estimate of the convective CFL number to each dof: dt times the sum over the cells of
# vol/4 |mean(u) . grad(phi_a)|. Divide by the lumped mass afterwards.
#
# cells, grad, vol, u, nc: as in convection_kernel
# dt: time step
# cfl: vector of the dofs (set it to zero before)
function cfl_kernel(cells, grad, vol, u, dt, nc, cfl)
    for c = 1:nc
        i1 = cells[c, 1]
        i2 = cells[c, 2]
        i3 = cells[c, 3]
        i4 = cells[c, 4]
        m1 = 0.25 * (u[i1, 1] + u[i2, 1] + u[i3, 1] + u[i4, 1])
        m2 = 0.25 * (u[i1, 2] + u[i2, 2] + u[i3, 2] + u[i4, 2])
        m3 = 0.25 * (u[i1, 3] + u[i2, 3] + u[i3, 3] + u[i4, 3])
        f = 0.125 * dt * vol[c]
        cfl[i1] += f * abs(m1 * grad[c, 1, 1] + m2 * grad[c, 1, 2] + m3 * grad[c, 1, 3])
        cfl[i2] += f * abs(m1 * grad[c, 2, 1] + m2 * grad[c, 2, 2] + m3 * grad[c, 2, 3])
        cfl[i3] += f * abs(m1 * grad[c, 3, 1] + m2 * grad[c, 3, 2] + m3 * grad[c, 3, 3])
        cfl[i4] += f * abs(m1 * grad[c, 4, 1] + m2 * grad[c, 4, 2] + m3 * grad[c, 4, 3])
    end
    return nothing
end

# history_kernel(u1, u0, dt, n, w)
#
# w = (4 u1 - u0) / (2 dt), the velocity history of the second-order backward difference.
#
# u1: velocity of the last step
# u0: velocity of the step before
# dt: time step
# n: number of entries
# w: output
function history_kernel(u1, u0, dt, n, w)
    for i = 1:n
        w[i] = (4.0 * u1[i] - u0[i]) / (2.0 * dt)
    end
    return nothing
end

# mass_kernel(ml, w, n, b)
#
# b = ml .* w for the three components: the product with the lumped mass matrix.
#
# ml: lumped mass
# w: input, (n, 3)
# n: number of dofs
# b: output, (n, 3)
function mass_kernel(ml, w, n, b)
    for i = 1:n
        b[i, 1] = ml[i] * w[i, 1]
        b[i, 2] = ml[i] * w[i, 2]
        b[i, 3] = ml[i] * w[i, 3]
    end
    return nothing
end

# momentum_rhs_kernel(mask, ml, conv1, conv0, convm, gp, force, n, b)
#
# Add to the mass term b: the extrapolated convection (8 conv1 - 7 conv0 + 2 convm) / 3, the pressure gradient and
# the driving force along x. Set the wall dofs to zero. These weights keep the second-order backward difference
# stable for convection up to omega dt = 0.72; the weights 2, -1 do so only up to 0.15.
#
# mask: 0 on the wall dofs
# ml: lumped mass (integral of phi_a)
# conv1, conv0, convm: convection term of the last three levels, newest first, (n, 3)
# gp: weak pressure gradient, (n, 3)
# force: body force per unit mass along x
# n: number of dofs
# b: (n, 3), holds the mass term on input and the right-hand side on output
function momentum_rhs_kernel(mask, ml, conv1, conv0, convm, gp, force, n, b)
    for i = 1:n
        m = mask[i]
        c1 = (8.0 * conv1[i, 1] - 7.0 * conv0[i, 1] + 2.0 * convm[i, 1]) / 3.0
        b[i, 1] = m * (b[i, 1] - c1 - gp[i, 1] + force * ml[i])
        c2 = (8.0 * conv1[i, 2] - 7.0 * conv0[i, 2] + 2.0 * convm[i, 2]) / 3.0
        b[i, 2] = m * (b[i, 2] - c2 - gp[i, 2])
        c3 = (8.0 * conv1[i, 3] - 7.0 * conv0[i, 3] + 2.0 * convm[i, 3]) / 3.0
        b[i, 3] = m * (b[i, 3] - c3 - gp[i, 3])
    end
    return nothing
end

# correct_kernel(mask, mli, gp, tau, n, u)
#
# u = u - tau * (G phi) / ml on the free dofs.
#
# mask: 0 on the wall dofs
# mli: inverse of the lumped mass
# gp: weak gradient of the pressure increment, (n, 3)
# tau: 2/3 of the time step
# n: number of dofs
# u: velocity, (n, 3)
function correct_kernel(mask, mli, gp, tau, n, u)
    for i = 1:n
        f = tau * mask[i] * mli[i]
        u[i, 1] = u[i, 1] - f * gp[i, 1]
        u[i, 2] = u[i, 2] - f * gp[i, 2]
        u[i, 3] = u[i, 3] - f * gp[i, 3]
    end
    return nothing
end

# lincomb_kernel(a, x, b, y, n, z)
#
# z = a x + b y. z can be x or y.
#
# a, b: factors
# x, y: input vectors
# n: number of entries
# z: output vector
function lincomb_kernel(a, x, b, y, n, z)
    for i = 1:n
        z[i] = a * x[i] + b * y[i]
    end
    return nothing
end

# shift_kernel(a, n, x)
#
# x = x + a.
#
# a: constant
# n: number of entries
# x: vector
function shift_kernel(a, n, x)
    for i = 1:n
        x[i] = x[i] + a
    end
    return nothing
end

# fill_kernel(a, n, x)
#
# x = a.
#
# a: constant
# n: number of entries
# x: vector
function fill_kernel(a, n, x)
    for i = 1:n
        x[i] = a
    end
    return nothing
end

# jacobi3_kernel(dinv, r, n, z)
#
# z = dinv .* r for the three components.
#
# dinv: inverse of the diagonal
# r: (n, 3)
# n: number of dofs
# z: (n, 3)
function jacobi3_kernel(dinv, r, n, z)
    for i = 1:n
        z[i, 1] = dinv[i] * r[i, 1]
        z[i, 2] = dinv[i] * r[i, 2]
        z[i, 3] = dinv[i] * r[i, 3]
    end
    return nothing
end

# cheb_kernel(dinv, r, c1, c2, n, d, x)
#
# One Chebyshev update: d = c1 d + c2 dinv r, then x = x + d.
#
# dinv: inverse of the diagonal
# r: residual
# c1, c2: coefficients of the step
# n: number of entries
# d: search direction
# x: iterate
function cheb_kernel(dinv, r, c1, c2, n, d, x)
    for i = 1:n
        v = c1 * d[i] + c2 * dinv[i] * r[i]
        d[i] = v
        x[i] = x[i] + v
    end
    return nothing
end

# dot_kernel(x, y, n, nb, part)
#
# Partial sums of the dot product of x and y. part[b] holds the sum of x[i] y[i] over i = b, b + nb, b + 2 nb, ...
#
# x, y: vectors
# n: number of entries
# nb: number of partial sums
# part: output, length nb
function dot_kernel(x, y, n, nb, part)
    for b = 1:nb
        s = 0.0
        m = div(n - b + nb, nb)
        for k = 1:m
            i = (k - 1) * nb + b
            s += x[i] * y[i]
        end
        part[b] = s
    end
    return nothing
end

# max_kernel(x, n, nb, part)
#
# Partial maxima of abs(x), with the same grouping as dot_kernel.
#
# x: vector
# n: number of entries
# nb: number of partial maxima
# part: output, length nb
function max_kernel(x, n, nb, part)
    for b = 1:nb
        s = 0.0
        m = div(n - b + nb, nb)
        for k = 1:m
            i = (k - 1) * nb + b
            s = max(s, abs(x[i]))
        end
        part[b] = s
    end
    return nothing
end

# moments_kernel(u, n, sums)
#
# Add the velocity and its products of one time level to the running sums of each dof.
#
# u: velocity, (n, 3)
# n: number of dofs
# sums: (n, 7): u, v, w, uu, vv, ww, uv
function moments_kernel(u, n, sums)
    for i = 1:n
        a = u[i, 1]
        b = u[i, 2]
        c = u[i, 3]
        sums[i, 1] = sums[i, 1] + a
        sums[i, 2] = sums[i, 2] + b
        sums[i, 3] = sums[i, 3] + c
        sums[i, 4] = sums[i, 4] + a * a
        sums[i, 5] = sums[i, 5] + b * b
        sums[i, 6] = sums[i, 6] + c * c
        sums[i, 7] = sums[i, 7] + a * b
    end
    return nothing
end
# end of computing kernels
