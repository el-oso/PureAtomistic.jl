# zk: the energy per particle and its normalizing density

This rule is shared by every functional; a functional spec cites this file instead of
restating it.

## PureXC rule

zk = e / n, with n the caller's total density: n restricted, n_α + n_β polarized. Where
n = 0, zk = 0. The density is the one the caller passed, not a density raised to a threshold,
so zk · n = e at every point, including points where a channel is at or below n_thr and
contributes zero (rule 2 of the thresholds sections).

## Libxc behavior (information; checked against Libxc 7.0.0 outputs)

When a channel is at or below the density threshold, n_β ≤ n_thr, Libxc's zk is
e / (n_α + n_thr), not e / (n_α + n_β). Measured for `gga_x_b88`, `gga_x_optb88_vdw` and
`gga_x_optpbe_vdw`; the points and values are in section 7 of `gga/gga_x_optb88_vdw.md`
and `gga/gga_x_optpbe_vdw.md`. The relative difference from the PureXC rule is about
n_thr / n_α (1e−3 at n_α = 1e−12, 1e−13 at n_α = 0.01). The potentials (vrho etc.) are not
affected. Other functionals were not checked.

## Consequence for the oracle comparison

The Libxc suite's grid (`test/libxc/grid.jl`, `is_above`) classes a polarized point as below
threshold unless both channels are > n_thr. Every point at which the two normalizations
differ therefore lies outside the Float64 1e−6 comparison; no change to the comparison is
needed. A test that compares zk at such a point compares e = zk · (normalizing density)
instead, with Libxc's normalizing density n_α + max(n_β, n_thr).

## Not yet stated elsewhere

`lda/lda_x.md`, `gga/gga_x_pbe.md` and `gga/gga_x_b88.md` (and the other specs written
before this note) do not state the zk rule; they may cite this file.
