# Repairs that the TrimCheck items need on Julia 1.13, included first in the `init` of every `@validate`.
#
# TrimCheck's error printer calls `TrimVerifier.mapssavaluetypes`, which Julia 1.13 does not define; without it
# the printer throws and hides the finding it reports.
#
# JuliaC replaces `throw_eachindex_mismatch_indices` with methods whose first argument is an index style, but
# Julia 1.13 passes a string, so the replacement never applies and the splat in the original stays unresolved
# for `eachindex` over three or more arrays. This method has the 1.13 signature.
using TrimCheck

const _TrimVerifier = Base.Compiler.TrimVerifier
isdefined(_TrimVerifier, :mapssavaluetypes) ||
    @eval _TrimVerifier mapssavaluetypes(codeinfo, sptypes, v) = codeinfo.code[v.id]

@eval Base @noinline throw_eachindex_mismatch_indices(indices_str, indsA, indsBs...) =
    throw(DimensionMismatch("all inputs to eachindex must have the same indices"))
