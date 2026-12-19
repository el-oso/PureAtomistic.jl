# The failing control of the strict check, under the same `@strict_policy` declarations as `PureXC`
# (`check = false` records them without checking the module when it is defined; the gates of
# `check.jl` judge it). Every gate must reject it:
#
# - `energy_density` on thresholds of the abstract number type `Real` is type-unstable and boxed
#   (the proof and scan gates of `:typestable` and `:noboxing`);
# - `_control_value!` allocates, and its name ends in `!` (the `:noalloc` scan);
# - `interface_trait` is a method of a listed function of another package on thresholds of type
#   `Real`, which is type-unstable and boxed (the `other` gates);
# - `abs2` is a method of a Base function that the listing does not name (the unlisted check).
module ControlModule
using StrictMode: @strict_policy
using TypeContracts: TypeContracts

@strict_policy (:typestable, :noboxing) check = false
@strict_policy :noalloc only = r"!$" check = false

struct Thresholds{T}
    density::T
    tiny::T
    eps::T
end

energy_density(t::Thresholds, ρ) = t.density * ρ
_control_value!(t::Thresholds) = [t.density][1] * t.density
TypeContracts.interface_trait(t::Thresholds) = t.density * t.density
Base.abs2(t::Thresholds) = t.density * t.density

# The calls that compile the control's instances.
function run_control_workload()
    t = Thresholds{Real}(1.0e-15, 1.0e-20, 2.220446049250313e-16)
    Base.invokelatest(energy_density, t, 0.3)
    Base.invokelatest(_control_value!, t)
    Base.invokelatest(TypeContracts.interface_trait, t)
    return nothing
end
end
