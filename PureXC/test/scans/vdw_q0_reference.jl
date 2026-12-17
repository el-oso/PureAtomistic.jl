# q0 of [D04] Eqs. (11)-(12) in 256-bit BigFloat, from the printed PW92 constants of Table I (the set
# for ζ = 0) and Z_ab = −0.8491, with its first partials by PureTaylor. The committed rows
# `data/vdw_q0_rows.txt` (Float64 n, γ, then q0, ∂q0/∂n, ∂q0/∂γ in 256 bits) are written by
#
#     julia --project=PureXC/test PureXC/test/scans/vdw_q0_reference.jl > PureXC/test/scans/data/vdw_q0_rows.txt

module VdWQ0Reference

    using PureTaylor: variable, derivatives, value

    # q0 for the number type of n (a BigFloat or a Taylor over BigFloat).
    function q0(n, g)
        A = big"0.031091"
        α1 = big"0.2137"
        β = (big"7.5957", big"3.5876", big"1.6382", big"0.49294")
        π_ = big(pi)
        rs = cbrt(3 / (4 * π_ * n))
        r = sqrt(rs)
        q = r * (β[1] + r * (β[2] + r * (β[3] + r * β[4])))
        ε = -2A * (1 + α1 * rs) * log(1 + 1 / (2A * q))
        kF = cbrt(3 * π_^2 * n)
        return kF - 4 * π_ / 3 * ε - big"-0.8491" / 9 * (g / (4 * kF * n^2))
    end

    function row(n::BigFloat, g::BigFloat)
        nv = variable(Val(2), Val(1), Val(1), n)
        gv = variable(Val(2), Val(1), Val(2), g)
        q = q0(nv, gv)
        d = derivatives(q, (one(n), one(n)))
        return (value(q), d[2], d[3])
    end

    # Ten points: n from 1e-12 to 1e3, γ from 0 to far into the tail (γ/n² from 0 to 1e8).
    const POINTS = (
        (1.0e-12, 0.0), (1.0e-10, 4.0e-20), (1.0e-6, 1.0e-12), (1.0e-3, 1.0e-6),
        (0.02, 0.004), (0.3, 0.0), (1.0, 2.0), (7.5, 300.0),
        (100.0, 1.0e4), (1.0e3, 1.0e8),
    )

    function rows(io::IO)
        setprecision(BigFloat, 256) do
            for (n, g) in POINTS
                q, dn, dg = row(BigFloat(n), BigFloat(g))
                println(io, n, ' ', g, ' ', q, ' ', dn, ' ', dg)
            end
        end
        return nothing
    end

end

if abspath(PROGRAM_FILE) == (@__FILE__)
    VdWQ0Reference.rows(stdout)
end
