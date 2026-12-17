# The committed vdW-DF kernel reference rows (`scans/data/vdw_kernel_rows.txt`) and the script that checks
# and merges them (`scans/vdw_kernel_rows_check.jl`).

@testmodule VdWRows begin
    using PureXC
    include(joinpath(@__DIR__, "scans", "vdw_kernel_rows_check.jl"))
    const ROWS = joinpath(@__DIR__, "scans", "data", "vdw_kernel_rows.txt")
end

@testitem "vdW-DF reference rows: parser and agreement rule" setup = [VdWRows] begin
    R = VdWRows.VdWRowsCheck
    line = "226 0.2518110466001079 1.003098249678555 0.20369688350807152413955954215427269920810452969223632288025 0.20369688350807152413955954215427269920810399363701355070568 0.20369688350807152413955954215427269920810399363701355101422"
    r = R.parse_row(line)
    @test r.index == 226
    @test r.d == 0.2518110466001079
    @test r.dp == 1.003098249678555
    @test R.accepted(r)
    a, rel = R.spread(r)
    @test a < big"1e-40"
    @test rel < big"1e-39"
    # A tanh-sinh value 1e-29 off fails the 1e-30 rule, as does one 1e-29 off relative to a small value.
    off = R.Row(r.index, r.d, r.dp, r.gl1, r.gl2, r.ts + big"1e-29")
    @test !R.accepted(off)
    # The committed value has 40 significant digits and reads back within a unit of the last one.
    s = R.digits40(r)
    @test length(replace(split(s, 'e')[1], "." => "", "-" => "", r"^0+" => "")) == 40
    @test abs(parse(BigFloat, s) - r.gl2) <= abs(r.gl2) * big"1e-39"
    @test_throws BoundsError R.parse_row("1 2 3")
end

@testitem "vdW-DF reference rows: committed rows match the table and a recomputation" setup = [VdWRows] begin
    V = VdWRows.VdWKernelReference
    lines = filter(l -> !isempty(l) && !startswith(l, '#'), readlines(VdWRows.ROWS))
    pts = V.reference_points()
    @test length(lines) == length(pts) == 300
    tab = PureXC.VDW_KERNEL_TABLE
    worst = Ref(0.0)
    for (p, line) in enumerate(lines)
        f = split(line)
        @test parse(Int, f[1]) == p
        d, dp = pts[p]
        @test parse(Float64, f[2]) == d && parse(Float64, f[3]) == dp
        want = parse(Float64, f[4])
        got = PureXC.vdw_kernel(tab, max(d, dp), min(d, dp)).phi
        # The table's accuracy rule: relative to the kernel scaled by its decay, as in the table test.
        R = max(d, dp)^2 * (d^2 + dp^2) * (1 + min(d, dp)^2)
        worst[] = max(worst[], abs(got - want) * R / max(abs(want) * R, 1.0))
    end
    @test worst[] < 1.0e-11
    # Two rows recomputed by Gauss-Legendre at 192 bits equal the committed 40 digits.
    for p in (60, 240)
        f = split(lines[p])
        v = setprecision(BigFloat, 192) do
            V.kernel_phi(BigFloat(parse(Float64, f[2])), BigFloat(parse(Float64, f[3])), V.Config(:gl, 32, 0.0, 2.0, 36, 1.3, 1.0e10))
        end
        @test abs(v - parse(BigFloat, f[4])) <= abs(v) * big"1e-39"
    end
end
