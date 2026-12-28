# Generated functionals

These functionals are generated from formulas written as data (the math files in `PureXC/math/`). [`math_functional`](@ref)
builds one by its name, and [`MATH_FUNCTIONALS`](@ref) is the table below as a constant:

```julia
f = math_functional(Val(:rpbe_x))                    # RPBE exchange
xc_derivatives(f, Val(1), 0.3, 0.1)                  # (e, vrho, vsigma) at ρ = 0.3, σ = 0.1
```

The first call of a functional at an order compiles its code.

What their status means:

- **values checked against Libxc and 256 bits**: the energy and the first derivatives agree with stored
  values of Libxc 7.0.0 at 16 points, where Libxc gives a number, within 1e-6 of each entry, and the orders 0 to 2 with a 256-bit evaluation of the same
  formula. The accepted differences, such as rounding in Libxc, are listed with their size in
  `PureXC/test/known_differences.toml`.
- **values checked against 256 bits only**: there are no stored Libxc values for this functional. The
  256-bit evaluation shares the formula, so it checks the rounding and not the formula.
- **differs from Libxc for a reason not known**: the 256-bit evaluation confirms the values of PureXC, but Libxc gives other ones at
  some of the 16 points and the cause is not known. The list `off` in `known_differences.toml` says where.
- **values and speed checked**: it has also passed the speed gate of the functionals written by hand
  ([Accuracy and speed](accuracy.md)), on x86 and on Apple silicon. 394 of the 409 measured ones have this status;
  for the other 15 there are no stored Libxc values, so they stay "values checked against 256 bits only".

Speed: 409 of these functionals have been measured on Linux (x86) and on Apple silicon (M6). Every case meets the speed targets on x86, and all but one case each of `rlda_x`, `wl_c` and `xalpha_c` do on Apple
silicon, where their target is 1.0 ([list](accuracy.md#Cases-with-the-target-1.0)); `prhg07_2d_x` is judged against rustxc only.
[Accuracy and speed](accuracy.md#Speed-against-Libxc-and-rustxc) has the numbers, and
`PureXC/bench/results/generated_speed_linux.json` and `generated_speed_mac.json` list the 409. Of the others, 239 run the same compiled code as a measured one with
other parameters; 14 (`b88_x`, `lda_c_pw`, `lda_c_pz`, `lyp_c`, `m06l_c`, `m06l_x`, `p86_c`, `pbe_c`, `pbe_x`, `scan_c`, `scan_x`,
`slater_x`, `tpss_c`, `tpss_x`) are also written by hand, and only that version has been measured; and the 7 potentials without an
energy, evaluated by [`xc_potential!`](@ref), have been measured on another x86 computer and on Apple silicon (M6) against the same
versions of Libxc and rustxc: the lowest speed-ups are 5.3 against Libxc and 4.3 against rustxc on x86, 1.8 and 1.9 on
Apple silicon. `prhg07_prp10_2d_x` is judged against rustxc only. Libxc returns other values for it, at each of 2000 points tried and at
some by a factor of more than 40, and reports that its iteration for Lambert's W reaches its limit. Against 256 bits at 500 points per spin case, the relative error of Libxc is up to 432, and PureXC agrees to 1.1e-12
and rustxc to 5.6e-13. Why Libxc differs is not known.

The `inputs` are those of [`MATH_FUNCTIONALS`](@ref): `:laplacian` and `:laplacian_tau` functionals also take the Laplacian
of the density, and a `:potential` has no energy and is evaluated by [`xc_potential`](@ref), over arrays by
[`xc_potential!`](@ref). A hybrid gives its semilocal part; its exact exchange is in [`exact_exchange_terms`](@ref).
