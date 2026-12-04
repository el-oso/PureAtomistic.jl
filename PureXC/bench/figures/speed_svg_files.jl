# Usage: julia PureXC/bench/figures/speed_svg_files.jl <plot.html> PureXC/docs/src/assets
# Splits the three inline SVG panels of speed_plot.jl's output into standalone files, each carrying its
# own styles: light colors by default, the dark steps under prefers-color-scheme: dark.
html = read(ARGS[1], String)
style = match(r"<style>(.*?)</style>"s, html).captures[1]
light = match(r"\.xcplot\{([^}]*)\}", style).captures[1]
dark = match(r"\.dark \.xcplot\{([^}]*)\}", style).captures[1]
rules = replace(style, r"\.dark \.xcplot\{[^}]*\}" => "", r"\.xcplot\{[^}]*\}" => "", r"\.xcplot svg\{[^}]*\}" => "")
rules = replace(rules, ".xcplot " => "")
css = "svg{$(light);background:var(--surface)}@media (prefers-color-scheme: dark){svg{$(dark)}}" * rules
names = ("purexc_speed_libxc.svg", "purexc_speed_rustxc.svg", "purexc_time_per_point.svg")
for (i, m) in enumerate(eachmatch(r"<svg .*?</svg>"s, html))
    s = replace(m.match, "<svg " => "<svg xmlns=\"http://www.w3.org/2000/svg\" ", count = 1)
    s = replace(s, r"(<svg [^>]*>)" => SubstitutionString("\\1<style>$(css)</style>"), count = 1)
    write(joinpath(ARGS[2], names[i]), s)
    println("wrote ", names[i], " ", sizeof(s), " bytes")
end
