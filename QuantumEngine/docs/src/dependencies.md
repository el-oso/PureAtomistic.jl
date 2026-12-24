# Dependencies

Every dependency of QuantumEngine is resolved in a fresh environment before it is added, and the
manifest is checked for `_jll` packages outside the standard libraries and for packages with an
`Artifacts.toml`. The test item "core closure is binary-free" repeats the check for the whole
package.

| dependency | compat | resolved closure (outside the standard libraries) | standard libraries | `_jll` / artifacts |
|---|---|---|---|---|
| StrictMode | `0.5.28` | StrictMode 0.5.28, PrecompileTools 1.4.0, Preferences 1.6.1, TypeContracts 0.14.7 | Base64, Dates, InteractiveUtils, JuliaSyntaxHighlighting, Markdown, Printf, Serialization, StyledStrings, TOML, Unicode | none |
| StaticArrays | `1.9` | StaticArrays 1.9.26, StaticArraysCore 1.4.5, PrecompileTools 1.4.0, Preferences 1.6.1 | Artifacts, Dates, Libdl, LinearAlgebra, Printf, Random, SHA, TOML, Unicode; the standard-library `_jll` packages CompilerSupportLibraries_jll, OpenBLAS_jll and libblastrampoline_jll (through LinearAlgebra) | none outside the standard libraries |
| LinearAlgebra | `1.13` | none: a standard library, already in the closure through StaticArrays | Artifacts, Libdl; the standard-library `_jll` packages CompilerSupportLibraries_jll, OpenBLAS_jll and libblastrampoline_jll | none outside the standard libraries |
| Printf | `1.11` | none: a standard library (version 1.11.0 in Julia 1.13), already in the closure through StrictMode and StaticArrays | Unicode | none |
| Parsers | `3` | Parsers 3.0.6, PrecompileTools 1.4.0, Preferences 1.6.1 | Dates, Printf, TOML, Unicode | none |
| PrecompileTools | `1.3` | PrecompileTools 1.4.0, Preferences 1.6.1 (already in the closure through StrictMode) | Dates, Printf, TOML, Unicode | none |
| TypeContracts | `0.14.7` | TypeContracts 0.14.7 (already in the closure through StrictMode) | Base64, InteractiveUtils, JuliaSyntaxHighlighting, Markdown, StyledStrings | none |
| PureTaylor | `0.2` (workspace member) | PureTaylor 0.2.0, StrictMode 0.5.28, Preferences 1.6.1, TypeContracts 0.14.7 | Base64, Dates, InteractiveUtils, JuliaSyntaxHighlighting, Markdown, Printf, Serialization, StyledStrings, TOML, Unicode | none |
| PureXC | `0.1` (workspace member) | PureXC 0.1.0, PureTaylor 0.2.0, StrictMode 0.5.28, PrecompileTools 1.4.0, Preferences 1.6.1, TypeContracts 0.14.7 | Base64, Dates, InteractiveUtils, JuliaSyntaxHighlighting, Markdown, Printf, Serialization, StyledStrings, TOML, Unicode | none |
| PureAtomistic | `0.1` (workspace member) | PureAtomistic 0.1.0, PureMLIP 0.1.0, PureDAQP 0.1.12, PureQPBase 0.1.10, ModifiableFactorizations 0.1.2, FillArrays 1.19.0, Inflate 0.1.5, Reexport 1.2.2, PrecompileTools 1.4.0, Preferences 1.6.1, StrictMode 0.5.28, TypeContracts 0.14.7 | Artifacts, Base64, Dates, InteractiveUtils, JuliaSyntaxHighlighting, Libdl, LinearAlgebra, Markdown, Printf, Random, SHA, Serialization, StyledStrings, TOML, Unicode; the standard-library `_jll` packages CompilerSupportLibraries_jll, OpenBLAS_jll and libblastrampoline_jll (through LinearAlgebra) | none outside the standard libraries |
| Random | `1.11` | none: a standard library, already in the closure through StaticArrays | SHA | none |

KernelAbstractions (`0.10`) is a weak dependency, the trigger of the extension `QuantumEngineGPUExt`. It is not in
the closure of an installation that does not add it: the item "core closure is binary-free" checks that it is absent.
Resolved alone in a fresh environment, KernelAbstractions 0.10.10 brings 16 `_jll` packages outside the standard
libraries, each with an `Artifacts.toml`: Hwloc, LLVMExtra, LLVMOpenMP, LMDB, LibTracyClient, Libiconv, SLEEF,
SPIRV_LLVM_Backend, SPIRV_Tools, XML2, Xorg_libpciaccess, pocl_standalone, tree_sitter_gcn, tree_sitter_llvm,
tree_sitter_ptx and tree_sitter_spirv. Metal, CUDA and AMDGPU are only in the environments of `test/gpu/`.

AppleAccelerate (`0.9`) is a weak dependency too, the trigger of the extension `QuantumEngineAppleAccelerateExt`. When a user loads it on macOS, it has the BLAS and
LAPACK calls of the process served by Accelerate, the library of the system ([The library of the matrix products](@ref)); the extension holds no code and only
shows that it is loaded. AppleAccelerate 0.9.0 depends on Libdl, LinearAlgebra and SparseArrays, so it brings no `_jll` package outside the standard libraries.

Parsers 3.0.6 comes from the General registry. It reads the exact-exchange fraction of a Libxc
hybrid method. Its exact decimal path, the one that places a value the 64-bit paths cannot,
allocates a digit buffer, so `method_word` and `_fraction` allocate on that path; their names
have no `!`, so `:noalloc` is not checked on them.

Parsers also converts the number text of a JSON input (`Parsers.parsefloat`, which gives ±Inf beyond
the `Float64` range and 0.0 below it); the JSON reader itself is the package's own (`IO.parse_json_value`).

PrecompileTools runs the workload of `src/precompile.jl` while the package is precompiled ([Installation time and the first calculation](@ref)).

TypeContracts states the method contract of `Integrals.AbstractIntegralEngine{T}` and checks at
precompile time that `MDEngine` satisfies it. Resolved alone in a fresh environment at 0.14.7, its
closure is TypeContracts 0.14.7 and the standard libraries Base64, InteractiveUtils,
JuliaSyntaxHighlighting, Markdown and StyledStrings; it has no `_jll` package and no
`Artifacts.toml`.

PureTaylor is the package's own truncated Taylor arithmetic, a sibling package of the monorepo
found through its workspace. The second-derivative integrals (`overlap_hessian!` and the others) evaluate the
generic one-electron kernels on its second-order Taylor numbers, and `eri_shell_quartet!` accepts
an `MDEngine` whose basis set has Taylor-valued centers. Resolved alone in a fresh environment, its
closure is the table's row; it has no `_jll` package and no `Artifacts.toml`.

PureXC is the monorepo's exchange-correlation library, a sibling package found through its workspace. `DFT`
reads its functionals and their exact-exchange and PT2 fractions.
Resolved alone in a fresh environment, its closure is the table's row; it has no `_jll` package and
no `Artifacts.toml`.

PureAtomistic is the monorepo's simulation layer, a sibling package found through its workspace.
`Dynamics` runs QuantumEngine's energies and gradients in its integrators and thermostats. Its closure
is that of the table's row, PureMLIP included; it has no `_jll` package outside the standard libraries
and no `Artifacts.toml`. PureAtomistic does not depend on QuantumEngine. Random gives the seeded
generator of a run.
