# Solvents as data: a record of the properties of one solvent, the table of the words an input file
# may use for each, and the reader of the table file shipped in `data/solvents/solvents.txt`.

"""
    Solvent(name::Symbol, epsilon, n, alpha, beta, gamma, phi, psi)

A solvent as a record of its properties: its `name`, the first of its words in the solvent table,
its static dielectric constant `epsilon`, which must exceed 1, and the other descriptors of the SMD
model: the refractive index `n` (at least 1), Abraham's hydrogen-bond acidity `alpha` and basicity
`beta`, the surface tension `gamma` in cal mol⁻¹ Å⁻², and the fractions of its non-hydrogen atoms that are
aromatic carbon, `phi`, and F, Cl or Br, `psi`. Two solvents are equal when every field is equal. Throws
an `ArgumentError` for a value outside its range (`alpha`, `beta` and `gamma` are finite and not
negative, `phi` and `psi` lie between 0 and 1).
"""
struct Solvent
    name::Symbol
    epsilon::Float64
    n::Float64
    alpha::Float64
    beta::Float64
    gamma::Float64
    phi::Float64
    psi::Float64
    function Solvent(name, epsilon, n, alpha, beta, gamma, phi, psi)
        epsilon > 1 ||
            throw(ArgumentError("input: dielectric constant of `$(name)` must exceed 1, got $(epsilon)"))
        1 <= n < Inf || throw(ArgumentError("input: refractive index of `$(name)` must be at least 1, got $(n)"))
        for (what, x) in (("alpha", alpha), ("beta", beta), ("gamma", gamma))
            0 <= x < Inf || throw(ArgumentError("input: $(what) of `$(name)` must be finite and not negative, got $(x)"))
        end
        for (what, x) in (("phi", phi), ("psi", psi))
            0 <= x <= 1 || throw(ArgumentError("input: $(what) of `$(name)` must be between 0 and 1, got $(x)"))
        end
        return new(name, epsilon, n, alpha, beta, gamma, phi, psi)
    end
end

# The descriptors of a row of the table file, in order.
const _SOLVENT_FIELDS = ("dielectric constant", "refractive index", "alpha", "beta", "gamma", "phi", "psi")

# Whether `s` is one or more bytes of a-z and 0-9.
function _solvent_word_ok(s::AbstractString)
    n = ncodeunits(s)
    n == 0 && return false
    for i in 1:n
        c = codeunit(s, i)
        (UInt8('a') <= c <= UInt8('z') || UInt8('0') <= c <= UInt8('9')) || return false
    end
    return true
end

"""
    SolventRow(words::AbstractVector{<:AbstractString}, solvent::Solvent)

One row of a solvent table: the `words` an input file may use for `solvent`, each one or more of
a-z and 0-9, in the order [`accepted_solvents`](@ref) lists them. The first word spells
`solvent.name`. The constructor throws an `ArgumentError` for an empty list, a word outside that
alphabet, a repeated word, or a first word that is not the name.
"""
struct SolventRow
    words::Vector{String}
    solvent::Solvent
    function SolventRow(words, solvent)
        isempty(words) && throw(ArgumentError("input: a solvent row has no words"))
        for w in words
            _solvent_word_ok(w) ||
                throw(ArgumentError("input: solvent word `$(w)` must be one or more of a-z and 0-9"))
        end
        for i in eachindex(words), j in firstindex(words):(i - 1)
            words[i] == words[j] && throw(ArgumentError("input: solvent word `$(words[i])` is repeated in its row"))
        end
        first(words) == String(solvent.name) || throw(
            ArgumentError("input: the first word `$(first(words))` of a solvent row must be its name `$(solvent.name)`")
        )
        return new(words, solvent)
    end
end

_solvent_skip(c::UInt8) = c == UInt8('-') || c == UInt8('_') || c == UInt8(' ')

# The first code unit of `s` at or after `i` that is not skipped, or `ncodeunits(s) + 1`.
function _solvent_next(s::AbstractString, i::Int)
    n = ncodeunits(s)
    while i <= n && _solvent_skip(codeunit(s, i))
        i += 1
    end
    return i
end

# Whether `w` spells the table word `t` without regard to ASCII case once the bytes `-`, `_` and
# space are skipped on both sides.
function _solvent_eq(w::AbstractString, t::String)
    nw = ncodeunits(w)
    nt = ncodeunits(t)
    i = _solvent_next(w, 1)
    j = _solvent_next(t, 1)
    while i <= nw && j <= nt
        ascii_lowercase(codeunit(w, i)) == ascii_lowercase(codeunit(t, j)) || return false
        i = _solvent_next(w, i + 1)
        j = _solvent_next(t, j + 1)
    end
    return i > nw && j > nt
end

"""
    check_solvents(solvents::AbstractVector{SolventRow}) -> Nothing

Throws an `ArgumentError` if a word of a row is spelled, as [`solvent_index`](@ref) compares, by a
word of an earlier row; the lookup of a checked table is unambiguous. A repeated name is a
repeated word, since the first word of a row is its name.
"""
function check_solvents(solvents::AbstractVector{SolventRow})
    Base.require_one_based_indexing(solvents)
    for j in eachindex(solvents), w in solvents[j].words, i in firstindex(solvents):(j - 1)
        for t in solvents[i].words
            _solvent_eq(w, t) && throw(ArgumentError("input: solvent word `$(w)` is in rows $(i) and $(j)"))
        end
    end
    return nothing
end

"""
    parse_solvents(text::AbstractString; source::AbstractString = "solvents") -> Vector{SolventRow}

Reads a solvent table: one row per line, `word[,word...]`, whitespace, then the seven
descriptors of [`Solvent`](@ref) in its order. Text from `#` to the end of the line, blank lines and a trailing `\\r` are ignored. A bad
line is an `InputError` naming `source` and the line; the rows must also pass [`check_solvents`](@ref).
"""
function parse_solvents(text::AbstractString; source::AbstractString = "solvents")
    src = String(source)
    rows = SolventRow[]
    n = 0
    for raw in eachsplit(text, '\n')
        n += 1
        line = strip(first(eachsplit(raw, '#')))
        isempty(line) && continue
        fields = split(line)
        length(fields) == 8 || throw(InputError(src, n, "solvents: expected words and 7 descriptors"))
        x = Float64[]
        for (what, field) in zip(_SOLVENT_FIELDS, view(fields, 2:8))
            t = String(field)
            y = Parsers.tryparse(Float64, t)
            isnothing(y) && throw(InputError(src, n, "solvents: $(what) `$(t)` is not a number"))
            push!(x, y)
        end
        words = String[]
        for w in eachsplit(fields[1], ',')
            push!(words, String(w))
        end
        try
            push!(rows, SolventRow(words, Solvent(Symbol(words[1]), x[1], x[2], x[3], x[4], x[5], x[6], x[7])))
        catch e
            e isa ArgumentError || rethrow()
            msg = e.msg::String
            throw(InputError(src, n, "solvents: " * String(chopprefix(msg, "input: "))))
        end
    end
    check_solvents(rows)
    return rows
end

const SOLVENTS_FILE = joinpath(@__DIR__, "..", "..", "data", "solvents", "solvents.txt")
include_dependency(SOLVENTS_FILE)

const SHIPPED_SOLVENTS = parse_solvents(read(SOLVENTS_FILE, String); source = "solvents.txt")

"""
    shipped_solvents() -> Vector{SolventRow}

The rows of the table `data/solvents/solvents.txt`, in file order. The same vector is returned on
every call; it must not be modified.
"""
shipped_solvents() = SHIPPED_SOLVENTS

"""
    solvent_table() -> Dict{String, Solvent}

The solvents of [`shipped_solvents`](@ref) by name, in a new dictionary.
"""
solvent_table() = Dict{String, Solvent}(String(r.solvent.name) => r.solvent for r in shipped_solvents())

"""
    solvent_index(w::AbstractString, solvents::AbstractVector{SolventRow} = shipped_solvents()) -> Int

The index in `solvents` of the row one of whose words `w` spells, or 0. The comparison ignores
ASCII case and the characters `-`, `_` and space, so `Di-chloro_methane` is the `dcm` row. The
table must be indexed from 1.
"""
function solvent_index(w::AbstractString, solvents::AbstractVector{SolventRow} = shipped_solvents())
    Base.require_one_based_indexing(solvents)
    for i in eachindex(solvents)
        for t in solvents[i].words
            _solvent_eq(w, t) && return i
        end
    end
    return 0
end

"""
    accepted_solvents(solvents::AbstractVector{SolventRow}) -> Vector{String}
    accepted_solvents() -> Vector{String}

Every word of `solvents` in row order. Without an argument, the words of [`shipped_solvents`](@ref),
as the same vector on every call; it must not be modified.
"""
function accepted_solvents(solvents::AbstractVector{SolventRow})
    words = String[]
    for row in solvents
        append!(words, row.words)
    end
    return words
end

const ACCEPTED_SOLVENTS = accepted_solvents(SHIPPED_SOLVENTS)

accepted_solvents() = ACCEPTED_SOLVENTS

"""
    Solvent(w::AbstractString; solvents::AbstractVector{SolventRow} = shipped_solvents()) -> Solvent

The solvent that the word `w` names in `solvents`, compared as [`solvent_index`](@ref) does. An
unknown word throws an `ArgumentError`.
"""
function Solvent(w::AbstractString; solvents::AbstractVector{SolventRow} = shipped_solvents())
    i = solvent_index(w, solvents)
    i == 0 && throw(ArgumentError("input: unknown solvent `$(w)`; accepted: $(join(accepted_solvents(solvents), ", "))"))
    return solvents[i].solvent
end

const WATER = Solvent("water")
