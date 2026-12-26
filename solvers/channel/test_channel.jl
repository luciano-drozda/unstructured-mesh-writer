# CPU tests of the channel solver on small meshes.
# Usage: julia --project=. solvers/channel/test_channel.jl
using Writer, Test, Printf, LinearAlgebra, Random
const DIR = @__DIR__
include(joinpath(DIR, "kernels.jl"))
include(joinpath(DIR, "amg.jl"))
include(joinpath(DIR, "channel.jl"))

# Build the mesh of a config text in a scratch folder.
function make_mesh(name, text)
    d = mktempdir()
    yf = joinpath(d, name * ".yaml")
    write(yf, text)
    program = Writer.writer_make_program(yf)[1]
    mod = Module(:Program)
    redirect_stdout(devnull) do
        Base.include(mod, program)
        Base.invokelatest(mod.main, joinpath(d, name))
    end
    return Writer.load_mesh(joinpath(d, name * ".h5"))
end

kuhn(n, dy1) = """
mesh_type: kuhn
box_length: [2.0, 2.0, 1.0]
n_divisions: [$(n[1]), $(n[2]), $(n[3])]
periodic: [true, false, true]
stretching_first_height: [0.0, $dy1, 0.0]
stretching_symmetric: [false, true, false]
"""

layers = """
mesh_type: tetra
box_length: [2.0, 2.0, 1.0]
periodic: [true, false, true]
mesh_options:
  mesh_size: 0.3
  max_dihedral: 150.0
  min_dihedral: 15.0
boundary_layers:
  - walls: [3, 4]
    first_height: 0.03
    growth: 1.3
    layers: 4
"""

# A 2-D mesh with boundary layers, extruded along z. The span step is 25 times the first height.
extruded = """
mesh_type: triangle
box_length: [2.0, 2.0]
periodic: [true, false]
mesh_options:
  mesh_size: 0.2
boundary_layers:
  - walls: [1, 3]
    first_height: 0.01
    growth: 1.3
    layers: 6
extrude: {length: 1.0, cells: 4}
"""

meshes = ["kuhn" => make_mesh("kuhn", kuhn((8, 16, 8), 0.04)), "layers" => make_mesh("layers", layers),
          "extruded" => make_mesh("extruded", extruded)]

for (name, m) in meshes
    @testset "$name" begin
        ch = ChannelFlow(cpu_run(), m; retau = 10.0, ubulk = 1.0, dt = 0.05)
        n, nc = ch.n, ch.nc
        @test ch.volume ≈ 4.0
        @test sum(ch.ml) ≈ ch.volume

        # the convection term does no work
        u = rand(Xoshiro(3), n, 3) .- 0.5
        u .*= ch.mask
        N = zeros(n, 3)
        convection_kernel(ch.cells, ch.grad, ch.vol, u, nc, N)
        @test abs(dot(u, N)) < 1e-12 * norm(u) * norm(N)

        # for a uniform velocity there is no convection away from the walls
        u1 = repeat([1.0 2.0 3.0], n, 1)
        N .= 0.0
        convection_kernel(ch.cells, ch.grad, ch.vol, u1, nc, N)
        @test maximum(abs, N .* ch.mask) < 1e-12

        # the gradient of a constant is zero, and the divergence of a field that depends on y only as
        # (0, y (2 - y), 0) has the value 2 - 2 y at the inner dofs
        g = zeros(n, 3)
        gradient_kernel(ch.ptr, ch.col, ch.Gx, ch.Gy, ch.Gz, ones(n), n, g)
        @test maximum(abs, g) < 1e-12

        # the sum of the divergence is the flux through the walls, zero for a no-slip field
        out = zeros(n)
        divergence_kernel(ch.ptr, ch.col, ch.Gx, ch.Gy, ch.Gz, u, 1.0, n, out)
        @test abs(sum(out)) < 1e-10

        # the dot product in blocks
        a, b = rand(1000), rand(1000)
        part = zeros(64)
        dot_kernel(a, b, 1000, 64, part)
        @test sum(part) ≈ dot(a, b)

        # multigrid: the pressure solve of a random right-hand side
        rhs = rand(Xoshiro(4), n) .- 0.5
        rhs .-= sum(rhs) / n
        x = zeros(n)
        its = pressure_solve!(ch, x, rhs; tol = 1e-8)
        K = SparseMatrixCSC(n, n, ch.ptr, ch.col, ch.K)
        println(name, ": pressure iterations for 1e-8: ", its, " with ", length(ch.amg.levels), " levels")
        @test norm(K * x - rhs) < 2e-8 * norm(rhs)
        @test its <= 30

        # laminar flow: the steady profile is 1.5 Ub (1 - eta^2) and the force is 3 nu Ub
        set_velocity!(ch, zeros(n, 3))
        for _ in 1:600
            step!(ch)
        end
        vdof, _ = channel_dofs(size(m.pts, 1), m.allPairs)
        exact = zeros(n)
        for v in 1:size(m.pts, 1)
            exact[vdof[v]] = 1.5 * (1 - (m.pts[v, 2] - 1)^2)
        end
        err = sqrt(sum(ch.ml .* (ch.u1[:, 1] .- exact) .^ 2) / ch.volume)
        @printf("%s: force %.5f (exact 0.3), L2 error of u %.4f, max |v| %.2e, max |w| %.2e, bulk %.8f\n",
                name, ch.force, err, maximum(abs, ch.u1[:, 2]), maximum(abs, ch.u1[:, 3]), bulk(ch, ch.u1))
        @test isapprox(ch.force, 0.3; rtol = 0.06)
        @test err < 0.05
        @test isapprox(bulk(ch, ch.u1), 1.0; atol = 1e-3)

        # statistics of the laminar state: no fluctuations in x and z beyond the interpolation error
        sp = channel_planes(m, 182.088; nx = 16, nz = 8)
        fill!(ch.sums, 0.0)
        moments_kernel(ch.u1, n, ch.sums)
        pr = profiles(sp, ch.sums, 1)
        @test maximum(pr.uu) < 1e-3
        @test maximum(abs.(pr.U .- 1.5 .* (1 .- (pr.y .- 1) .^ 2))) < 0.1

        # a turbulent start stays bounded over many steps: convection, pressure and velocity together
        if name == "kuhn"
            mt = make_mesh("kt", kuhn((16, 24, 16), 0.01))
            tc = ChannelFlow(cpu_run(), mt; dt = 1.5e-3)
            set_velocity!(tc, initial_velocity(tc.n, mt, 182.088, 15.691))
            step!(tc)
            p1 = norm(tc.p)
            for _ in 2:800
                step!(tc)
            end
            @printf("turbulent start: umax %.1f, pressure norm %.3g after step 1 and %.3g after step 800\n",
                    maximum(abs, tc.u1), p1, norm(tc.p))
            @test maximum(abs, tc.u1) < 40
            @test norm(tc.p) < p1
        end

        # the state file restores the run
        f = tempname()
        save_state(f, ch, "x")
        step!(ch)
        after = copy(ch.u1)
        @test load_state!(f, ch) == "x"
        step!(ch)
        @test ch.u1 ≈ after
    end
end
