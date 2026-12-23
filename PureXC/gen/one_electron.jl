# Writes test/one_electron.toml: Libxc's energy and first derivatives of every generated functional for the density of the
# hydrogen atom at 1 and 3 Bohr radii, one spin channel empty. Needs a Libxc 7.0.0 shared library, which is called and not read:
#
#     julia --project=PureXC/bench PureXC/gen/one_electron.jl LIBRARY
#
# `gen/check_generated.jl` compares the generated functionals with this file. `points` holds (n, sigma, laplacian, tau) of the
# occupied channel; the entries of a functional are e, vrho, vsigma, vlapl and vtau of that channel, NaN where it has none.
# For a sum over the spin channels Libxc divides the energy by the density with the empty channel raised to the density threshold;
# the energy here is that divided by the given density.
using Libdl
include("../bench/xclib.jl")
using PureXC

const LIBRARY = XCLib(only(ARGS))
xclib_version(LIBRARY) == "7.0.0" || error("the values are those of Libxc 7.0.0, the library is ", xclib_version(LIBRARY))
# n = exp(-2r)/pi, |grad n| = 2n, its Laplacian (4 - 4/r)n and tau = |grad n|^2/(8n) = n/2.
const POINTS = [(n = exp(-2r) / π; (n, 4 * n^2, (4 - 4 / r) * n, n / 2)) for r in (1.0, 3.0)]

open(joinpath(pkgdir(PureXC), "test", "one_electron.toml"), "w") do io
    println(io, "# Written by gen/one_electron.jl from Libxc 7.0.0; the header there says what the numbers are.")
    println(io, "points = [", join(("[" * join(p, ", ") * "]" for p in POINTS), ", "), "]\n\n[values]")
    for r in MATH_FUNCTIONALS
        r.inputs === :potential && continue
        f = math_functional(Val(r.name))
        ref = xclib_init(LIBRARY, Symbol(r.libxc), 2)
        out = map(POINTS) do (n, σ, l, τ)
            o = (; zk = zeros(1), vrho = zeros(2, 1), vsigma = zeros(3, 1), vlapl = zeros(2, 1), vtau = zeros(2, 1))
            ρ, s = [n; 0.0;;], [σ; 0.0; 0.0;;]
            if ref.family === :mgga
                xclib_evaluate!(ref, 1, ρ, s, [l; 0.0;;], [τ; 0.0;;], o)
            else
                xclib_evaluate!(ref, 1, ρ, ref.family === :lda ? nothing : s, o)
            end
            raised = f isa PureXC.MathMix || !(PureXC._math_shape(f) isa PureXC._ChannelSum) ? n : n + PureXC._math_density(Val(r.name))
            e = o.zk[1] * raised / n
            has = r.inputs === :lda ? 2 : r.inputs === :gga ? 3 : 5
            v = [e, o.vrho[1], o.vsigma[1], o.vlapl[1], o.vtau[1]]
            v[(has + 1):end] .= NaN
            r.inputs === :mgga && (v[4] = NaN)
            "[" * join((isnan(x) ? "nan" : string(x) for x in v), ", ") * "]"
        end
        xclib_free!(ref)
        println(io, r.name, " = [", join(out, ", "), "]")
    end
end
