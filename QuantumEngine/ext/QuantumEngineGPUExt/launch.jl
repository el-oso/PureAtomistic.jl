"""
The functions that touch a device: they launch kernels, multiply, fill or copy device arrays, or ask a backend what it
can do. Only a task calls them, never a function of another module: the caller would take over what StrictMode finds below them.

The module declares `:typestable` alone. That scan reads the body of each function here, not what it calls in
KernelAbstractions or in the package of the backend. So this module is not proven free of boxing, in anything it calls,
Base included: it holds no lookup by name, no strings, no numerical work and no error messages, and its helpers are
named functions. The generated body of a kernel cannot be judged at all, since it calls functions that exist only for
the device compiler; the work per item stands in functions of the extension, which are proven with host arrays.
"""
module Launch

using KernelAbstractions: Backend, CPU, supports_float64
using StrictMode: @strict_function, @strict_policy

has_float64(backend::Backend) = supports_float64(backend)::Bool

@strict_function guarantees = (:typestable,) signatures = [(CPU,)] has_float64

# Last statement: the policy checks the methods defined above it.
@strict_policy (:typestable,)

end
