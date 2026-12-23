# Generated functionals

These functionals are generated from formulas written as data (the math files in `PureXC/math/`). [`math_functional`](@ref)
builds one by its name, and [`MATH_FUNCTIONALS`](@ref) is the table below as a constant:

```julia
f = math_functional(Val(:rpbe_x))                    # RPBE exchange
xc_derivatives(f, Val(1), 0.3, 0.1)                  # (e, vrho, vsigma) at ρ = 0.3, σ = 0.1
```

The first call of a functional at an order compiles its code.

What their status means:

- **values checked against Libxc and 256 bits, speed not yet measured**: the energy and the first derivatives agree with stored
  values of Libxc 7.0.0 at 16 points, where Libxc gives a number, within 1e-6 of each entry, and the orders 0 to 2 with a 256-bit evaluation of the same
  formula. The accepted differences, such as rounding in Libxc, are listed with their size in
  `PureXC/test/known_differences.toml`.
- **values checked against 256 bits only, speed not yet measured**: there are no stored Libxc values for this functional. The
  256-bit evaluation shares the formula, so it checks the rounding and not the formula.
- **differs from Libxc for a reason not known**: the 256-bit evaluation confirms the values of PureXC, but Libxc gives other ones at
  some of the 16 points and the cause is not known. The list `off` in `known_differences.toml` says where.
- **values and speed checked**: it has also passed the speed gate of the functionals written by hand
  ([Accuracy and speed](accuracy.md)). No generated functional has yet.

The `inputs` are those of [`MATH_FUNCTIONALS`](@ref): `:laplacian` and `:laplacian_tau` functionals also take the Laplacian
of the density, and a `:potential` has no energy and is evaluated by [`xc_potential`](@ref). A hybrid gives its semilocal part; its
exact exchange is in [`exact_exchange_terms`](@ref).
