# The Libxc-backed `libxc_value` of each row of `oracle_overrides.toml`: the row's `check`
# computed by QuantumEngine with a Libxc shared library in place of its functional.
#
#     QUANTUM_ENGINE_BASIS_DIR=<dir> QE_LIBXC_LIB=<path of libxc> julia --project=QuantumEngine/bench \
#         QuantumEngine/bench/libxc_override_values.jl
#
# It runs locally and never on CI, and runs neither oracle arm. It first proves the signatures of
# `LibxcReference` with StrictModeTest, then prints one `VALUE` line per row: the Libxc-backed value, the
# value with QuantumEngine's own functional and their difference (the row's tolerance is `TOL_CHECK`).

include(joinpath(@__DIR__, "oracle_gate.jl"))
include(joinpath(@__DIR__, "libxc_reference.jl"))
using .LibxcReference
using StrictModeTest: test_signatures
using QuantumEngine.SCF: SCFOptions, run_scf, RestrictedReference, UnrestrictedReference, KohnSham, PackedJK

# Libxc's names of the functionals of the override rows and their Libxc numbers.
const LIBXC_COMPONENTS = Dict(
    "pbe" => ((:gga_x_pbe, 101), (:gga_c_pbe, 130)), "pbe0" => ((:hyb_gga_xc_pbeh, 406),), "b3lyp" => ((:hyb_gga_xc_b3lyp, 402),),
)

function libxc_functional(lib, functional)
    comps = LIBXC_COMPONENTS[functional]
    for (id, number) in comps
        got = ccall(lib.number, Cint, (Cstring,), string(id))
        got == number || error("libxc: $id is number $got, expected $number")
    end
    return LibxcGGA(lib, first.(comps)...)
end

function scf_value(lib, case, functional, level)
    mol, basisname = arm_case(case)
    bs = build_basis(mol, basisname)
    mult = MULTIPLICITY[case]
    smol = Molecule(mol.atoms; multiplicity = mult)
    ref = mult == 1 ? RestrictedReference() : UnrestrictedReference()
    g = core_guess(bs, mol, NOCC[case])
    run(spec) = run_scf(
        ref, smol, bs, KohnSham(spec, PackedJK(); grid = DFT.grid_level_spec(level));
        options = SCFOptions(energy_tol = GUARD_CONVERGENCE), S = g.S, H = g.H,
    ).energy
    own = run(DFT.resolve_functional(Val(Symbol(functional)), Float64))
    return run(DFT.XCSpec(Symbol(functional), libxc_functional(lib, functional))), own
end

# Σg² of the XC gradient at the density of the core-guess orbitals, as the `g_xc_rks` arm computes it.
function gradient_value(lib, case, functional, level)
    mol, basisname = arm_case(case)
    bs = build_basis(mol, basisname)
    g = core_guess(bs, mol, NOCC[case])
    P = 2 .* (g.Cocc * g.Cocc')
    grid = DFT.build_grid(mol, bs, DFT.grid_level_spec(level); nworkers = 1)
    function sumsq(spec)
        gws = DFT.XCGradientWorkspace{Float64}(spec, grid, bs, mol; nworkers = 1)
        G = zeros(length(mol.atoms), 3)
        try
            DFT.xc_gradient!(G, gws, P)
        finally
            close(gws)
        end
        return sum_squares(G)
    end
    own = sumsq(DFT.resolve_functional(Val(Symbol(functional)), Float64))
    return sumsq(DFT.XCSpec(Symbol(functional), libxc_functional(lib, functional))), own
end

function main_values()
    checked, outputs = libxc_reference_signatures()
    for (sigs, guarantees) in ((checked, (:typestable, :noboxing, :noalloc)), (outputs, (:typestable, :noboxing)))
        for f in test_signatures(sigs; guarantees)
            println("STRICT ", f.status, " ", f)
            f.status === :pass || error("libxc_reference: a signature fails its guarantees")
        end
    end
    lib = XCLibRef.XCLib(needenv("QE_LIBXC_LIB"))
    version = XCLibRef.xclib_version(lib)
    version == "7.2.0" || error("libxc: the library is $version, not 7.2.0")
    println("LIBXC ", version)
    for ((kernel, case, functional, level, _), e) in sort!(collect(ORACLE_OVERRIDES); by = first)
        haskey(e, "libxc_value") || continue
        kernel == "scf_dft" ? ((v, own) = scf_value(lib, case, functional, level)) : ((v, own) = gradient_value(lib, case, functional, level))
        println("VALUE ", kernel, " ", case, " ", functional, " ", level, " libxc=", repr(v), " qe=", repr(own), " diff=", v - own)
    end
    return nothing
end

abspath(PROGRAM_FILE) == (@__FILE__) && main_values()
