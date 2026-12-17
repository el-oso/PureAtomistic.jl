# juliac entry point: evaluate `pbe()`, `b3lyp()`, `dsd_pbep86()` and `scan()` with `xc_evaluate!` at order 2
# and the VV10 and vdW-DF1 terms with `nlc_evaluate!` at order 1, on fixed inputs.
#   xc_eval <out.bin>
# Writes, for `pbe()`, `b3lyp()`, `dsd_pbep86()` and then `scan()` and then the VV10 and vdW-DF1 terms, the output fields of the restricted and
# then the polarized evaluation, each field's Float64 values in column-major order, to `out.bin`.
# Run untrimmed (`julia entry.jl <out.bin>`) it writes the same file. A wrong argument count prints
# a usage line to stderr and exits with 1.
using PureXC

# n points with densities from 0.05 to about 1.6 and σαβ inside its bound.
function inputs(n)
    ρ = [0.05 + 0.025 * j for j in 1:n]
    σ = [0.01 + 0.004 * j for j in 1:n]
    ρp = [i == 1 ? 0.03 + 0.02 * j : 0.02 + 0.005 * j for i in 1:2, j in 1:n]
    σp = [i == 2 ? 0.0 : 0.002 * j for i in 1:3, j in 1:n]
    for j in 1:n
        σp[2, j] = 0.5 * sqrt(σp[1, j] * σp[3, j])
    end
    return ρ, σ, ρp, σp
end

# Kinetic-energy densities above the von Weizsäcker bound σ/(8ρ) of each channel.
function taus(ρ, σ, ρp, σp)
    τ = [σ[j] / (8 * ρ[j]) + 0.1 for j in eachindex(ρ)]
    τp = [σp[i == 1 ? 1 : 3, j] / (8 * ρp[i, j]) + 0.05 for i in 1:2, j in axes(ρp, 2)]
    return τ, τp
end

function write_fields(io::IO, out::NamedTuple)
    for a in values(out)
        write(io, a)
    end
    return nothing
end

# The order-2 outputs of `f`, restricted and then polarized, written to `io`.
function write_order2(io::IO, f, ρ, σ, ρp, σp)
    write_fields(io, xc_evaluate!(xc_outputs(f, Val(2), ρ, σ), f, Val(2), ρ, σ))
    write_fields(io, xc_evaluate!(xc_outputs(f, Val(2), ρp, σp), f, Val(2), ρp, σp))
    return nothing
end

# The order-2 outputs of the meta-GGA `f`, restricted and then polarized, written to `io`.
function write_order2_tau(io::IO, f, ρ, σ, τ, ρp, σp, τp)
    write_fields(io, xc_evaluate!(xc_outputs(f, Val(2), ρ, σ, τ), f, Val(2), ρ, σ, τ))
    write_fields(io, xc_evaluate!(xc_outputs(f, Val(2), ρp, σp, τp), f, Val(2), ρp, σp, τp))
    return nothing
end

# The order-1 outputs of the nonlocal term `term` on an n-point grid, restricted and then polarized, written to `io`.
function write_nlc(io::IO, n, term)
    r = [0.4 * i + 0.3 * (j == 2) * i + 0.1 * j for j in 1:3, i in 1:n]
    w = fill(0.5, n)
    ρ, σ, ρp, σp = inputs(n)
    ws = nlc_workspace(term, n)
    out = (; e = zeros(n), vrho = zeros(n), vsigma = zeros(n))
    nlc_evaluate!(out, ws, term, Val(1), r, w, ρ, σ)
    write_fields(io, out)
    outp = (; e = zeros(n), vrho = zeros(2, n), vsigma = zeros(3, n))
    nlc_evaluate!(outp, ws, term, Val(1), r, w, ρp, σp)
    write_fields(io, outp)
    return nothing
end

function (@main)(args::Vector{String})::Cint
    if length(args) != 1
        print(Core.stderr, "usage: xc_eval <out.bin>\n")
        return 1
    end
    ρ, σ, ρp, σp = inputs(64)
    io = open(args[1], "w")
    try
        write_order2(io, pbe(), ρ, σ, ρp, σp)
        write_order2(io, b3lyp(), ρ, σ, ρp, σp)
        write_order2(io, dsd_pbep86(), ρ, σ, ρp, σp)
        τ, τp = taus(ρ, σ, ρp, σp)
        write_order2_tau(io, scan(), ρ, σ, τ, ρp, σp, τp)
        write_nlc(io, 64, vv10())
        write_nlc(io, 64, vdw_df1())
    finally
        close(io)
    end
    return 0
end
