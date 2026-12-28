# Decides whether the extension job runs the :gpu items that the per-push list leaves out and writes `GPU_DUE=true` or `GPU_DUE=false` to
# $GITHUB_ENV (and prints it): true when no night is known (QUANTUMENGINE_CHANGED_KNOWN is not 1: no base, or one that cannot be fetched) or when a file of `[gpu]` in test/night_sources.toml is in
# QUANTUMENGINE_CHANGED, the files changed since the last green run of the job relative to QuantumEngine/.
using TOML
sources = TOML.parsefile(joinpath(@__DIR__, "..", "night_sources.toml"))["gpu"]["sources"]
changed = split(get(ENV, "QUANTUMENGINE_CHANGED", ""), ','; keepempty = false)
hit = filter(c -> any(s -> endswith(s, '/') ? startswith(c, s) : c == s, sources), changed)
due = get(ENV, "QUANTUMENGINE_CHANGED_KNOWN", "") != "1" || !isempty(hit)
println(isempty(hit) ? "No file of the :gpu items changed." : "Changed files of the :gpu items: " * join(hit, ", "))
line = "GPU_DUE=" * string(due)
println(line)
gh = get(ENV, "GITHUB_ENV", "")
isempty(gh) || open(io -> println(io, line), gh, "a")
