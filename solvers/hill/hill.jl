# Periodic hill on top of the channel solver. Include ../channel/kernels.jl, amg.jl and channel.jl first.
#
# Units: hill height 1, bulk velocity above the crest 1, viscosity 1 / Re. The crest is at x = 4.5 of the mesh.
# The coordinate of the literature, with the crest at 0, is xf = mod(x - 4.5, 9).

const HILL_LX = 9.0
const HILL_LY = 3.036
const HILL_LZ = 4.5
const HILL_WALLS = (3, 4, 100)          # floor, top and hill in the extruded mesh

# Stations of the profiles (flow coordinate) and number of points on each profile.
const HILL_STATIONS = [0.05, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]
const HILL_NY = 48
# Height above the wall of the line that locates separation and reattachment, and its number of points.
const HILL_FLOOR_DY = 0.01
const HILL_FLOOR_NX = 180

# Height of the hill at the flow coordinate xf.
function hill_height(xf)
    pieces = ((0.0, 9.0, 28.0, 0.0, 6.775070969851e-03, -2.124527775800e-03),
              (9.0, 14.0, 25.07355893131, 0.9754803562315, -1.016116352781e-01, 1.889794677828e-03),
              (14.0, 20.0, 25.79601052357, 0.8206693007457, -9.055370274339e-02, 1.626510569859e-03),
              (20.0, 30.0, 40.46435022819, -1.379581654948, 1.945884504128e-02, -2.070318932190e-04),
              (30.0, 40.0, 17.92461334664, 0.8743920332081, -5.567361123058e-02, 6.277731764683e-04),
              (40.0, 54.0, 56.39011190988, -2.010520359035, 1.644919857549e-02, 2.674976141766e-05))
    s = mod(xf, HILL_LX)
    mm = min(s, HILL_LX - s) * 28.0
    for (lo, hi, a, b, c, d) in pieces
        lo <= mm < hi && return max(0.0, min(28.0, a + b * mm + c * mm^2 + d * mm^3)) / 28.0
    end
    return 0.0
end

mesh_x(xf) = mod(xf + 4.5, HILL_LX)
flow_x(x) = mod(x - 4.5, HILL_LX)

# The volume-mean velocity that gives a bulk velocity of 1 above the crest. The flux through each plane
# x = const is (LY - 1) * LZ, so the volume mean is flux * LX / volume.
hill_volume_mean(volume) = (HILL_LY - 1.0) * HILL_LZ * HILL_LX / volume

# The points of the profiles and of the floor line, as flow coordinates and heights.
function hill_points()
    xf = Float64[]
    y = Float64[]
    for x in HILL_STATIONS
        hw = hill_height(x)
        for j in 1:HILL_NY
            s = (j - 0.5) / HILL_NY
            push!(xf, x)
            push!(y, hw + (HILL_LY - hw) * 0.5 * (1 + tanh(2.2 * (2s - 1)) / tanh(2.2)))
        end
    end
    for i in 1:HILL_FLOOR_NX
        x = (i - 0.5) * HILL_LX / HILL_FLOOR_NX
        push!(xf, x)
        push!(y, hill_height(x) + HILL_FLOOR_DY)
    end
    return xf, y
end

# For each point (x, y) of the mesh and each of nz spanwise positions: the four dofs of the cell that holds
# it and the barycentric weights. The result has the layout of sample_planes, so plane_stats averages each
# point along z.
function sample_lines(m, xs, ys; nz::Int = 64)
    vdof, _ = channel_dofs(size(m.pts, 1), m.allPairs)
    npt = length(xs)
    zs = [(k - 1 + 0.6180) * m.boxLength[3] / nz for k in 1:nz]
    order = sortperm(xs)
    sx = xs[order]
    dofs = zeros(Int, 4, nz, npt)
    lam = zeros(4, nz, npt)
    pts, cells = m.pts, m.cells
    T = zeros(3, 3)
    for c in 1:size(cells, 1)
        v1, v2, v3, v4 = cells[c, 1], cells[c, 2], cells[c, 3], cells[c, 4]
        xlo, xhi = extrema((pts[v1, 1], pts[v2, 1], pts[v3, 1], pts[v4, 1]))
        first_pt = searchsortedfirst(sx, xlo - 1e-10)
        last_pt = searchsortedlast(sx, xhi + 1e-10)
        first_pt <= last_pt || continue
        ylo, yhi = extrema((pts[v1, 2], pts[v2, 2], pts[v3, 2], pts[v4, 2]))
        zlo, zhi = extrema((pts[v1, 3], pts[v2, 3], pts[v3, 3], pts[v4, 3]))
        Ti = nothing
        for r in first_pt:last_pt
            p = order[r]
            ylo - 1e-10 <= ys[p] <= yhi + 1e-10 || continue
            if Ti === nothing
                for d in 1:3
                    T[d, 1] = pts[v2, d] - pts[v1, d]
                    T[d, 2] = pts[v3, d] - pts[v1, d]
                    T[d, 3] = pts[v4, d] - pts[v1, d]
                end
                Ti = inv(T)
            end
            for k in searchsortedfirst(zs, zlo - 1e-10):searchsortedlast(zs, zhi + 1e-10)
                dofs[1, k, p] == 0 || continue
                dx, dy, dz = xs[p] - pts[v1, 1], ys[p] - pts[v1, 2], zs[k] - pts[v1, 3]
                l2 = Ti[1, 1] * dx + Ti[1, 2] * dy + Ti[1, 3] * dz
                l3 = Ti[2, 1] * dx + Ti[2, 2] * dy + Ti[2, 3] * dz
                l4 = Ti[3, 1] * dx + Ti[3, 2] * dy + Ti[3, 3] * dz
                l1 = 1 - l2 - l3 - l4
                min(l1, l2, l3, l4) >= -1e-8 || continue
                dofs[:, k, p] .= (vdof[v1], vdof[v2], vdof[v3], vdof[v4])
                lam[:, k, p] .= (l1, l2, l3, l4)
            end
        end
    end
    missing_points = count(==(0), view(dofs, 1, :, :))
    missing_points == 0 || error("sample_lines: $missing_points samples are in no cell")
    return (ys = collect(1:npt), dofs = dofs, lam = lam)
end

function hill_sampling(m; nz::Int = 64)
    xf, y = hill_points()
    return sample_lines(m, mesh_x.(xf), y; nz = nz)
end

# Profiles and floor line from the sums of moments_kernel.
function hill_profiles(sp, sums::Matrix{Float64}, nsum::Int)
    xf, y = hill_points()
    s = plane_stats(sp, sums, nsum)
    np = length(HILL_STATIONS) * HILL_NY
    names = ("U", "V", "W", "uu", "vv", "ww", "uv")
    out = Dict{String,Any}("x" => xf[1:np], "y" => y[1:np])
    for (k, name) in enumerate(names)
        out[name] = s[1:np, k]
    end
    out["floor_x"] = xf[np+1:end]
    out["floor_U"] = s[np+1:end, 1]
    return out
end

# Initial velocity: a flat profile with the right flux at each x, plus disturbances. The caller multiplies by
# the wall mask.
function hill_velocity(n::Int, m; seed::Int = 3)
    vdof, nd = channel_dofs(size(m.pts, 1), m.allPairs)
    nd == n || error("hill_velocity: dof count")
    rng = Xoshiro(seed)
    u = zeros(n, 3)
    done = falses(n)
    for v in 1:size(m.pts, 1)
        i = vdof[v]
        done[i] && continue
        done[i] = true
        x, y, z = m.pts[v, 1], m.pts[v, 2], m.pts[v, 3]
        hw = hill_height(flow_x(x))
        eta = min(1.0, max(0.0, (y - hw) / (HILL_LY - hw)))
        f = 1 - (2eta - 1)^6
        u[i, 1] = (HILL_LY - 1.0) / (HILL_LY - hw) * 7 / 6 * f
        ax = 2pi * x / HILL_LX
        az = 2pi * z / HILL_LZ
        u[i, 1] += 0.15 * f * sin(3az + 1.0) * cos(2ax)
        u[i, 2] += 0.10 * f * cos(4az) * (1 + 0.5sin(ax))
        u[i, 3] += 0.10 * f * sin(5az + 2.0) * cos(3ax)
        u[i, 1] += 0.3 * (rand(rng) - 0.5) * f
        u[i, 2] += 0.3 * (rand(rng) - 0.5) * f
        u[i, 3] += 0.3 * (rand(rng) - 0.5) * f
    end
    return u
end

# Set up the solver for the hill.
function HillFlow(run::Run, m; re::Float64 = 5600.0, dt::Float64 = 0.005, verbose::Bool = false)
    ch = ChannelFlow(run, m; retau = re, dt = dt, wallMarkers = HILL_WALLS, verbose = verbose)
    ch.ubulk = hill_volume_mean(ch.volume)
    return ch
end

function start_hill!(ch::ChannelFlow, m)
    u = hill_velocity(ch.n, m)
    u .*= ch.run.host(ch.mask)
    return set_velocity!(ch, u)
end
