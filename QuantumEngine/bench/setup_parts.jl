# The time of each part of the setup of a Kohn-Sham run (PBE, 6-31G, fitted J, grid of level 1) on the CPU, for each number of workers.
# Arguments: the file of the result, the cases of `bench/oracle_cases` and the numbers of workers, each list separated by
# commas. Julia needs as many threads as the largest number of workers. Every part is called once, after a run of water has compiled
# it, and with one thread of BLAS unless the part names another number.
module SetupParts

    using LinearAlgebra: BLAS, Symmetric, eigen
    using QuantumEngine: Molecule, QuantumEngine, build_basis
    using QuantumEngine.DFT: XCWorkspace, build_grid, grid_level_spec, resolve_functional
    using QuantumEngine.Integrals: Integrals, RIContext, boys!, two_center
    using QuantumEngine.IO: read_xyz
    using QuantumEngine.SCF: SCF, KohnSham, RIJK, RestrictedReference, SADGuess, SCFOptions, SCFState
    using StrictMode: @strict_policy

    const LIMIT = 8 * 10^9
    case_molecule(case) = (path = joinpath(@__DIR__, "oracle_cases", "$case.xyz"); Molecule(only(open(io -> read_xyz(io; source = path), path)).atoms))

    function with_blas(f, n)
        BLAS.set_num_threads(n)
        try
            return f()
        finally
            BLAS.set_num_threads(1)
        end
    end

    function measure(case, workers)
        BLAS.set_num_threads(1)
        mol, spec = case_molecule(case), resolve_functional(Val(:pbe), Float64)
        bs, aux = build_basis(mol, "6-31g"), build_basis(mol, "def2-universal-jkfit")
        options = SCFOptions(energy_tol = 1.0e-8, max_iterations = 300, memory_limit_bytes = LIMIT, nworkers = workers)
        row = Dict{String, Any}("case" => case, "workers" => workers, "nao" => bs.nao, "naux" => aux.nao)
        nocc = QuantumEngine.nalpha(mol)
        # The workers of the exchange-correlation term and those of J and K, into which a Kohn-Sham builder splits its own.
        wxc, wjk = SCF._ks_workers(workers)
        row["workers of J and K"] = wjk

        row["metric: integrals"] = @elapsed V = two_center(aux; boys = boys!)
        row["metric: eigenvectors, BLAS 1"] = @elapsed eigen(Symmetric(V))
        row["metric: eigenvectors, BLAS $workers"] = @elapsed with_blas(() -> eigen(Symmetric(V)), workers)
        row["metric: all"] = @elapsed Integrals._ri_metric(Float64, aux, boys!, Integrals.RI_RELATIVE_CUTOFF)
        for w in unique((wjk, workers))
            row["fit: metric and three-center integrals, $w workers"] = @elapsed RIContext(bs, aux; max_occupied = nocc, memory_limit_bytes = LIMIT, nworkers = w)
        end

        row["one-electron integrals"] = @elapsed (S, H) = SCF._one_electron(bs, mol, nothing, nothing, boys!, options)
        X, Shalf, ws = similar(S), similar(S), SCF.EigenWorkspace{Float64}(bs.nao)
        row["orthogonalizer"] = @elapsed SCF.lowdin_orthogonalizer!(X, Shalf, S, ws)
        row["starting guess: atoms"] = @elapsed SCF._prepare_sad(SADGuess(), mol, bs, Shalf, options, boys!, boys!)
        row["grid"] = @elapsed grid = build_grid(mol, bs, grid_level_spec(1), Float64; nworkers = workers)
        row["exchange-correlation workspace"] = @elapsed close(XCWorkspace{Float64}(spec, grid, bs; nworkers = wxc))
        row["points"] = size(grid.points, 2)
        method = KohnSham(spec, RIJK(aux); grid = grid_level_spec(1))
        row["whole setup"] = @elapsed st = SCFState(RestrictedReference(), mol, bs, method; options)
        close(st)
        return row
    end

    function main(save, cases, workers)
        foreach(w -> measure("water", w), workers)
        rows = Any[]
        for case in cases, w in workers
            GC.gc()
            push!(rows, measure(case, w))
            foreach(println, sort!(collect(rows[end]); by = first))
            println()
            flush(stdout)
            save(rows)
        end
        return nothing
    end

    @strict_policy (:typestable, :noboxing)

end

include(joinpath(@__DIR__, "plain.jl"))
SetupParts.main(rows -> open(io -> write_json(io, rows), ARGS[1], "w"), split(ARGS[2], ','), parse.(Int, split(ARGS[3], ',')))
