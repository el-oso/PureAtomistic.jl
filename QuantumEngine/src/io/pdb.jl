"""
    read_pdb(io::Base.IO; source = "<stream>", lenient = false, warnings = InputWarning[]) -> Vector{Atom{Float64}}

The atoms of the `ATOM  ` and `HETATM` records of the first model of the PDB text in `io`; other
records are ignored. The coordinates are the Å fields of columns 31–38, 39–46 and 47–54,
converted to bohr, and the element is read from columns 77–78, right- or left-justified.

The first model ends at a `MODEL` record that follows an atom record, or at the `ENDMDL` record
that closes a `MODEL` record and follows an atom record. A file without `MODEL` records is one
model.

Errors are `InputError`s naming `source` and the line; a file without a record is an error, and so
is an atom record after the first model. In lenient mode (`lenient = true`) a record shorter than
54 columns is skipped; a record without an element in columns 77–78 takes the first letter of its
atom name (columns 13–16), or H when the name has none; an unknown element symbol is read as
Z = 1; a non-finite coordinate is kept; and the atom records after the first model are ignored.
These are the oracle's values, and an `InputWarning` is pushed onto `warnings` for each.
"""
function read_pdb(
        io::Base.IO; source::AbstractString = "<stream>", lenient::Bool = false,
        warnings::Vector{InputWarning} = InputWarning[],
    )
    atoms = Atom{Float64}[]
    in_model = false
    first_model_done = false
    for (n, raw) in enumerate(eachline(io))
        line, _ = input_line(raw, n)
        if startswith(line, "MODEL")
            first_model_done |= !isempty(atoms)
            in_model = true
            continue
        elseif startswith(line, "ENDMDL")
            first_model_done |= in_model && !isempty(atoms)
            continue
        end
        record = startswith(line, "ATOM  ") ? "ATOM" : startswith(line, "HETATM") ? "HETATM" : ""
        isempty(record) && continue
        if first_model_done
            reject_or_warn(
                source, n, lenient, warnings, :pdb_models, @msg("pdb: $(record) record after the first model")
            )
            break
        end
        # Columns are code units; a non-ASCII character would shift them.
        isascii(line) || throw(InputError(source, n, "pdb: a record has a character outside ASCII"))
        if ncodeunits(line) < 54
            reject_or_warn(
                source, n, lenient, warnings, :pdb_short_line, @msg("pdb: $(record) record shorter than 54 columns")
            )
            continue
        end
        p = SVector(
            _pdb_coordinate(source, n, lenient, warnings, line, 31),
            _pdb_coordinate(source, n, lenient, warnings, line, 39),
            _pdb_coordinate(source, n, lenient, warnings, line, 47),
        )
        # `line` has lost its trailing blanks, so columns past its end are blank.
        w = ncodeunits(line)
        symbol = w >= 77 ? strip(SubString(line, 77, min(78, w))) : SubString(line, 1, 0)
        if isempty(symbol)
            reject_or_warn(source, n, lenient, warnings, :pdb_element_columns, "pdb: no element in columns 77–78")
            name = SubString(line, 13, 16)
            i = findfirst(isletter, name)
            symbol = isnothing(i) ? SubString("H") : SubString(name, i, i)
        end
        push!(atoms, _atom("pdb: ", source, n, lenient, warnings, symbol, p))
    end
    isempty(atoms) && throw(InputError(source, 0, "pdb: no ATOM or HETATM records"))
    return atoms
end

# The coordinate in columns `c:c+7` of the ASCII record `line` (line `n`), converted from Å to bohr;
# in lenient mode a non-finite value (`nan`, `inf`, or a decimal beyond the `Float64` range) is
# kept.
function _pdb_coordinate(
        source::AbstractString, n::Int, lenient::Bool, warnings::Vector{InputWarning}, line::SubString{String},
        c::Int,
    )
    t = strip(SubString(line, c, c + 7))
    x = parse_coordinate(t)
    isnothing(x) && throw(InputError(source, n, @msg("pdb: coordinate \"$(t)\" is not a number")))
    isfinite(x) || reject_or_warn(
        source, n, lenient, warnings, :nonfinite, @msg("pdb: expected a finite number, got \"$(t)\"")
    )
    return x * ANGSTROM_TO_BOHR
end
