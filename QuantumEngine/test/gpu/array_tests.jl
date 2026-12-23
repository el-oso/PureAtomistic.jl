# The helpers of `Launch` for device arrays. The tests call them directly; the package calls them from a task.
@testitem "gpu: device arrays" tags = [:gpu] setup = [GPUBackend] begin
    using KernelAbstractions: @index, @kernel, synchronize
    using StrictMode
    Launch = Base.get_extension(QuantumEngine, :QuantumEngineGPUExt).Launch
    @kernel function count_kernel!(A, shift)
        i, j = @index(Global, NTuple)
        A[i, j] = shift + 10i + j
    end
    # Small integers are exact in both precisions, and a copy changes nothing.
    for T in (Int32, precisions...)
        H = T[10i + j for i in 1:3, j in 1:4]
        D = Launch.upload(backend, H)
        @test Array(D) == H
        # Fronts of one buffer start at its first entry, and have the array type of a separate allocation.
        A = Launch.buffer(backend, T, 20)
        F = Launch.front(A, (3, 4))
        @test typeof(F) === typeof(D) && size(F) == (3, 4)
        Launch.launch(count_kernel!, backend, (3, 4), F, T(5))
        synchronize(backend)
        @test Array(F) == H .+ T(5)
        @test Array(Launch.front(A, (2, 2, 3))) == reshape(H .+ T(5), 2, 2, 3)
        # Nothing runs over an empty range.
        E = Launch.front(A, (0, 4))
        @test size(E) == (0, 4)
        Launch.launch(count_kernel!, backend, (0, 4), F, T(7))
        synchronize(backend)
        @test Array(F) == H .+ T(5)
        @test_throws Exception Launch.front(A, (3, 7))
    end
    judged = audit(Launch; sweep = true, guarantees = (:typestable,), dispatch_suggest = false)
    @test all(f -> f.status !== :fail, judged)
    @test [:upload, :buffer, :front, :launch] ⊆ [Symbol(f.func) for f in judged if f.status === :pass]
end
