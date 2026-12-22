# Precompile workload: the energy, the gradient and the optimization of an input file, H2 in STO-3G with Hartree–Fock. An input file
# chooses its method, reference and J/K path at run time, so these calls compile the other choices as well. The files are in a temporary
# directory, which is removed, and every run has one worker, so no thread outlives it. The block runs only while the package is
# precompiled, not when its precompiled image is loaded.
using PrecompileTools: @setup_workload, @compile_workload

@setup_workload begin
    dir = mktempdir()
    path = joinpath(dir, "h2.inp")
    write(path, "basis sto-3g\nmethod hf\ngeometry angstrom\nH 0 0 0\nH 0 0 0.74\nend\n")
    try
        @compile_workload begin
            inp = parse_input(path).input
            mol = molecule(inp)
            open(joinpath(dir, "h2.log"), "w") do log
                SCF.scf_from_input(Returns(nothing), inp, mol, build_basis(mol, inp.basis), IO.Logger(devnull, log))
            end
            Gradients.gradient_from_input(path; output = joinpath(dir, "h2.extxyz"))
            Geometry.optimize_from_input(path)
        end
    finally
        rm(dir; recursive = true)
    end
end
