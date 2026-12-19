# Node spacing h and first index i0 of the double-exponential radial grids, by (number of nodes, a).
# Computed by QuantumEngine/test/scans/de2_radial.jl: for each (N, a) the pair that minimizes the worst
# relative error of the radial integrals of that script's test set. The stored error is that worst error.
# License: MIT, with the package.
const DE2_NODES = Dict{Tuple{Int, Float64}, Tuple{Float64, Int, Float64}}(
    (75, 2.2) => (0.06017240268089282, -31, 3.6328875770171497e-9),
    (75, 2.4) => (0.05674416031591317, -32, 2.5036587406441816e-9),
    (75, 2.5) => (0.055293081987787665, -32, 2.980377186472638e-9),
    (75, 2.6) => (0.0538047493825131, -33, 2.422096440568567e-9),
    (75, 3.2) => (0.04665011107418407, -35, 2.9279342645496317e-9),
    (99, 2.1) => (0.051602183708520565, -40, 2.3905172509803195e-11),
    (99, 2.4) => (0.04713899666367567, -42, 1.834917352470127e-11),
    (99, 2.6) => (0.04456480259334381, -44, 1.656093512865213e-11),
    (99, 2.7) => (0.04337816670140804, -45, 1.5767454047681988e-11),
    (99, 2.8) => (0.0422512368324402, -46, 1.5022915516039223e-11),
    (99, 3.0) => (0.04014569756065903, -47, 1.3002200010685028e-11),
    (99, 3.2) => (0.03825339882300462, -49, 1.218302771443992e-11),
)
