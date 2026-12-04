# The basis search path and the lookup of a basis name's file.

# The package's `data/basis_sets` directory, fixed when the package is loaded.
const PACKAGE_DATA_DIR = joinpath(dirname(dirname(@__DIR__)), "data", "basis_sets")

"""
    basis_search_paths(; env = ENV, exe_dir = nothing) -> Vector{String}

The directories searched for basis files, in order:

1. `"basis_sets"`, `"../basis_sets"` and `"../../basis_sets"`, relative to the working directory
   at the time of the lookup;
2. `env["QUANTUM_ENGINE_BASIS_DIR"]`, when it is set and not empty;
3. when `exe_dir` is given, `basis_sets`, `../basis_sets` and `../../basis_sets` under `exe_dir`;
4. the package's `data/basis_sets` directory (`PACKAGE_DATA_DIR`).

A `basis_sets` directory in the working directory therefore shadows the package data.
"""
function basis_search_paths(; env::AbstractDict = ENV, exe_dir::Union{Nothing, AbstractString} = nothing)
    paths = String["basis_sets", "../basis_sets", "../../basis_sets"]
    dir = get(env, "QUANTUM_ENGINE_BASIS_DIR", "")
    isempty(dir) || push!(paths, String(dir))
    if exe_dir !== nothing
        push!(paths, joinpath(exe_dir, "basis_sets"))
        push!(paths, joinpath(exe_dir, "..", "basis_sets"))
        push!(paths, joinpath(exe_dir, "..", "..", "basis_sets"))
    end
    push!(paths, PACKAGE_DATA_DIR)
    return paths
end

"""
    locate_basis_file(name::AbstractString; paths = basis_search_paths()) -> String

The absolute path of the file of the basis name `name`: for each stem of `candidate_stems(name)`
in turn, each directory of `paths` in turn, the first `<dir>/<stem>.gbs` that exists. The file is
not read. A name containing `/` or `\\` throws a `BasisError`, on every platform, and so does a name
with no file, listing the stems and directories tried.
"""
function locate_basis_file(name::AbstractString; paths::AbstractVector{<:AbstractString} = basis_search_paths())
    for b in codeunits(name)
        if b == UInt8('/') || b == UInt8('\\')
            throw(BasisError(@msg("basis name \"$(String(name))\" contains a path separator; put the file in a directory on the search path or set QUANTUM_ENGINE_BASIS_DIR")))
        end
    end
    stems = candidate_stems(name)
    for stem in stems, dir in paths
        file = joinpath(dir, stem * ".gbs")
        isfile(file) && return _absolute(file)
    end
    tried = _comma_list(stems)
    searched = _comma_list(paths)
    throw(BasisError(@msg("no file for \"$(String(name))\" (stems $tried; searched: $searched)")))
end

# Absolute path of `file`: relative to the working directory when `file` is relative, with `.`
# segments, repeated separators and `..` segments removed as `abspath` does.
_absolute(file::String) = isabspath(file) ? _collapse_dots(file) : _collapse_dots(joinpath(pwd(), file))

# Length in bytes of the root prefix of an absolute `path`, kept verbatim by `_collapse_dots`:
# `/`; on Windows also a drive (`C:` or `C:\`) or a UNC prefix (`\\host\share`, with the separator
# after the share when present). 0 when `path` has no root. `windows` selects the Windows rules,
# including `\\` as a separator.
function _root_length(path::String, windows::Bool = Sys.iswindows())
    n = ncodeunits(path)
    n >= 1 || return 0
    if windows
        if n >= 2 && _is_separator(codeunit(path, 1), true) && _is_separator(codeunit(path, 2), true)
            i = 3
            while i <= n && !_is_separator(codeunit(path, i), true)
                i += 1
            end
            i += 1
            while i <= n && !_is_separator(codeunit(path, i), true)
                i += 1
            end
            return min(i, n)
        elseif n >= 2 && codeunit(path, 2) == UInt8(':')
            return n >= 3 && _is_separator(codeunit(path, 3), true) ? 3 : 2
        end
    end
    return _is_separator(codeunit(path, 1), windows) ? 1 : 0
end

# `is_path_separator` with the platform as an argument.
_is_separator(b::UInt8, windows::Bool) = b == UInt8('/') || (windows && b == UInt8('\\'))

# `path` with empty and `.` segments dropped and each `..` removing the segment before it; a `..`
# never removes the root prefix (see `_root_length`). The result ends in a separator when `path`
# does or when its last segment is `.` or `..` (as `abspath` writes it), unless the result is the root.
# Scans bytes by index: `split` and regular expressions do not pass the `:noboxing` scan.
function _collapse_dots(path::String)
    n = ncodeunits(path)
    rootlen = _root_length(path)
    sep = Sys.iswindows() ? UInt8('\\') : UInt8('/')
    out = Vector{UInt8}(undef, rootlen)
    for k in 1:rootlen
        out[k] = codeunit(path, k)
    end
    starts = Int[]
    dir_end = false
    i = rootlen + 1
    while i <= n
        if is_path_separator(codeunit(path, i))
            i += 1
            continue
        end
        j = i
        while j <= n && !is_path_separator(codeunit(path, j))
            j += 1
        end
        len = j - i
        dot = len == 1 && codeunit(path, i) == UInt8('.')
        dotdot = len == 2 && codeunit(path, i) == UInt8('.') && codeunit(path, i + 1) == UInt8('.')
        dir_end = dot || dotdot
        if dotdot
            isempty(starts) || resize!(out, pop!(starts))
        elseif !dot
            push!(starts, length(out))
            if !isempty(out) && !is_path_separator(out[end])
                push!(out, sep)
            end
            for k in i:(j - 1)
                push!(out, codeunit(path, k))
            end
        end
        i = j
    end
    if (dir_end || (n > rootlen && is_path_separator(codeunit(path, n)))) && length(out) > rootlen
        push!(out, sep)
    end
    return String(out)
end

# The strings of `v` separated by `", "`, written with `write` calls on the concrete element type:
# `Base.join` fails the `:noboxing` scan.
function _comma_list(v::AbstractVector{<:AbstractString})
    io = IOBuffer()
    for (k, s) in enumerate(v)
        k > 1 && write(io, ", ")
        write(io, s)
    end
    return String(take!(io))
end
