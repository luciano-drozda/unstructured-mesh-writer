# csr_matvec_kernel(rowOff, colIdx, vals, x, n, y)
#
# Product of a sparse matrix in CSR form with a vector. One thread works on one row.
#
# rowOff: start of each row in colIdx and vals, length n + 1
# colIdx: column of each entry
# vals: value of each entry
# x: input vector of length n
# n: number of rows
# y: output vector of length n
function csr_matvec_kernel(rowOff, colIdx, vals, x, n, y)
    # each row is independent, so each row can run as one thread
    for i = 1:n
        s = 0.0
        # running sum over the entries of the row, carried from one entry to the next
        for k = rowOff[i]:rowOff[i + 1] - 1
            j = colIdx[k]
            s += vals[k] * x[j]
        end
        y[i] = s
    end
    return nothing
end

# restrict_kernel(rf, p1, p2, nf, rc)
#
# Transpose of the linear interpolation. Each fine entry adds half of its value to each of its two parents.
#
# rf: fine vector of length nf
# p1: first parent of each fine entry
# p2: second parent of each fine entry
# nf: number of fine entries
# rc: coarse vector, must hold zero before the call. It receives the sums.
function restrict_kernel(rf, p1, p2, nf, rc)
    # sum into the parents, the order of the sums does not matter
    for i = 1:nf
        j1 = p1[i]
        j2 = p2[i]
        rc[j1] = rc[j1] + 0.5 * rf[i]
        rc[j2] = rc[j2] + 0.5 * rf[i]
    end
    return nothing
end

# zero_kernel(x, n)
#
# Set a vector to zero.
#
# x: vector of length n
# n: number of entries
function zero_kernel(x, n)
    for i = 1:n
        x[i] = 0.0
    end
    return nothing
end

# dot_kernel(x, y, n, out)
#
# Dot product of two vectors. The caller sets out[1] to zero before the call.
#
# x: first vector of length n
# y: second vector of length n
# n: number of entries
# out: length-1 array that receives the sum
function dot_kernel(x, y, n, out)
    # sum into one fixed entry, the order of the sums does not matter
    for i = 1:n
        out[1] = out[1] + x[i] * y[i]
    end
    return nothing
end
