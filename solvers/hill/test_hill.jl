# CPU tests of the periodic hill. Run: julia --project=. solvers/hill/test_hill.jl
using Writer, Test, LinearAlgebra, Random

const SOLVERS = dirname(@__DIR__)
include(joinpath(SOLVERS, "channel", "kernels.jl"))
include(joinpath(SOLVERS, "channel", "amg.jl"))
include(joinpath(SOLVERS, "channel", "channel.jl"))
include(joinpath(@__DIR__, "hill.jl"))

function make_mesh(name, yaml)
    dir = mktempdir()
    cp(yaml, joinpath(dir, name * ".yaml"))
    program = Writer.writer_make_program(joinpath(dir, name * ".yaml"))[1]
    mod = Module(:Program)
    Base.include(mod, program)
    redirect_stdout(devnull) do
        Base.invokelatest(mod.main, joinpath(dir, name))
    end
    return Writer.load_mesh(joinpath(dir, name * ".h5"))
end

@testset "periodic hill" begin
    @test hill_height(0.0) == 1.0
    @test hill_height(9.0) == 1.0
    @test hill_height(4.5) == 0.0
    @test hill_height(1.0) ≈ hill_height(8.0)
    @test flow_x(mesh_x(1.25)) ≈ 1.25

    m = make_mesh("small", joinpath(SOLVERS, "cases", "hill5600_small.yaml"))
    ch = HillFlow(cpu_run(), m; re = 100.0, dt = 0.02)
    # the volume is the box minus the hill
    area = 9.0 * 3.036 - sum(hill_height((i - 0.5) * 9 / 90000) for i in 1:90000) * 9 / 90000
    @test ch.volume ≈ 4.5 * area rtol = 2e-3

    # the samples reproduce a field that is linear in y
    sp = hill_sampling(m; nz = 8)
    xf, y = hill_points()
    vdof, n = channel_dofs(size(m.pts, 1), m.allPairs)
    sums = zeros(n, 7)
    for v in 1:size(m.pts, 1)
        sums[vdof[v], 1] = 2.0 * m.pts[v, 2] - 1.0
        sums[vdof[v], 4] = sums[vdof[v], 1]^2
    end
    s = plane_stats(sp, sums, 1)
    @test maximum(abs, s[:, 1] .- (2.0 .* y .- 1.0)) < 1e-10
    @test maximum(abs, s[:, 4]) < 1e-10          # no variation along z

    # a few steps: the flux above the crest is 2.036, and the walls hold
    start_hill!(ch, m)
    for _ in 1:30
        step!(ch)
    end
    @test ch.force > 0
    @test bulk(ch, ch.u1) ≈ hill_volume_mean(ch.volume) rtol = 1e-3
    @test maximum(abs, ch.u1 .* (1 .- ch.mask)) == 0.0
    ch.run(moments_kernel, ch.u1, ch.n, ch.sums)
    p = hill_profiles(hill_sampling(m; nz = 16), ch.sums, 1)
    U = reshape(p["U"], HILL_NY, :)
    Y = reshape(p["y"], HILL_NY, :)
    for k in eachindex(HILL_STATIONS)
        hw = hill_height(HILL_STATIONS[k])
        ys = vcat(hw, Y[:, k], HILL_LY)
        us = vcat(0.0, U[:, k], 0.0)
        flux = sum(0.5 * (us[j] + us[j+1]) * (ys[j+1] - ys[j]) for j in 1:length(ys)-1)
        @test flux ≈ 2.036 rtol = 0.05
    end
end
