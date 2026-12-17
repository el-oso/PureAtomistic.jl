# The lines that the per-file coverage gate does not count: a method defined on one line whose body is a
# literal. Julia records no count for such a method, whether or not it runs, because its body has no
# statement.
module ConstantMethods

    using StrictMode: @strict_policy

    # A number (decimal with an `e` or `f` exponent, or hexadecimal with an optional `p` exponent), `true`, `false`, `nothing` or a symbol.
    const LITERAL = "(?:[-+]?(?:0x[0-9A-Fa-f_]+(?:\\.[0-9A-Fa-f_]*)?(?:p[-+]?\\d+)?|\\d[\\d_]*(?:\\.\\d*)?(?:[eEf][-+]?\\d+)?)|true|false|nothing|:[A-Za-z_]\\w*)"
    # The head of a top-level method: an optional `@inline`, a possibly qualified name, type parameters,
    # arguments and a `where` clause. It starts in the first column, so a definition inside a longer body
    # is not matched.
    const HEAD = "(?:@inline\\s+)?[A-Za-z_][\\w!.]*(?:\\{[^}]*\\})?\\(.*\\)(?:\\s+where\\s+(?:\\{.*\\}|[A-Za-z_]\\w*))?"
    const PATTERN = Regex("^" * HEAD * "\\s*=\\s*" * LITERAL * "\\s*(?:#.*)?\$")

    @noinline is_constant_method(line::String) = occursin(PATTERN, line)
    @noinline is_constant_method(line::SubString{String}) = occursin(PATTERN, line)

    # The (covered, coverable) line counts of a file of text `source` whose line `i` has count `counts[i]`
    # (-1 for a line that is not coverable), leaving out the one-line constant methods.
    function summary(source::String, counts::Vector{Int})
        covered = 0
        total = 0
        start = 1
        n = ncodeunits(source)
        for c in counts
            stop = start
            while stop <= n && codeunit(source, stop) != 0x0a
                stop += 1
            end
            constant = start <= n && is_constant_method(SubString(source, start, prevind(source, stop)))
            start = stop + 1
            (c < 0 || constant) && continue
            total += 1
            covered += c > 0
        end
        return covered, total
    end

    @strict_policy (:typestable, :noboxing)

end
