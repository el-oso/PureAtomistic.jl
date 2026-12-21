# Vibrations

`QuantumEngine.Vibrations` holds the nuclear Hessian, the harmonic vibrational analysis,
thermochemistry and infrared intensities.

## Conventions

- Geometries are `3 × natom` matrices in bohr; a Cartesian vector is the column-major `vec` of such a
  matrix: atom `a`, axis `k` is entry `3 (a − 1) + k`. The Hessian is in Ha/bohr², so entry `(i, j)` is
  the derivative of gradient component `i` with respect to coordinate `j`.
- Masses are in amu. [`masses`](@ref QuantumEngine.Vibrations.masses) returns the mass of each atom
  (the most abundant isotope unless the atom carries another), or with `average = true` the standard
  atomic weight of its element; a ghost atom has no mass and throws.
- [`principal_moments`](@ref QuantumEngine.Vibrations.principal_moments) returns the three moments of
  inertia in amu bohr², ascending, about the center of mass of the masses given. A molecule is linear
  when the smallest moment is at most `linear_tol` times the largest; with `linear_tol = sqrt(eps(T))`
  a rotated linear molecule in `Float32` is still linear. A single atom has all
  moments zero and no rotation.
- Every error of the module starts with `vibrations:`.
