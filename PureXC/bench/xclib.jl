# A library that implements Libxc's public C interface (rustxc, or a Libxc build), through its C
# functions, on the shared library at a given path. Nothing here reads a library's source: it is
# opened with `Libdl.dlopen` and called with Libxc's public signatures.
#
#   const char *xc_version_string(void)
#   int   xc_functional_get_number(const char *name)        Libxc's number of a name, -1 if unknown
#   xc_func_type *xc_func_alloc(void)
#   int   xc_func_init(xc_func_type *p, int number, int nspin)    0 on success
#   void  xc_func_end(xc_func_type *p)
#   void  xc_func_free(xc_func_type *p)
#   const xc_func_info_type *xc_func_get_info(const xc_func_type *p)
#   int   xc_func_info_get_flags(const xc_func_info_type *info)
#   void  xc_lda_exc(p, size_t np, rho, zk)
#   void  xc_lda_exc_vxc(p, np, rho, zk, vrho)
#   void  xc_lda_fxc(p, np, rho, v2rho2)
#   void  xc_gga_exc(p, np, rho, sigma, zk)
#   void  xc_gga_exc_vxc(p, np, rho, sigma, zk, vrho, vsigma)
#   void  xc_gga_fxc(p, np, rho, sigma, v2rho2, v2rhosigma, v2sigma2)
#
# The flags of order 0, 1 and 2 (energy, first and second derivatives) are the bits 1, 2 and 4
# (XC_FLAGS_HAVE_EXC, XC_FLAGS_HAVE_VXC, XC_FLAGS_HAVE_FXC). The library has no call that returns
# orders 0 to 2 together, so order 2 is `exc_vxc` followed by `fxc`.
using Libdl

struct XCLib
    handle::Ptr{Cvoid}
    number::Ptr{Cvoid}
    alloc::Ptr{Cvoid}
    init::Ptr{Cvoid}
    finish::Ptr{Cvoid}
    free::Ptr{Cvoid}
    info::Ptr{Cvoid}
    flags::Ptr{Cvoid}
    version::Ptr{Cvoid}
    lda::NTuple{3, Ptr{Cvoid}}
    gga::NTuple{3, Ptr{Cvoid}}
end

function XCLib(path::AbstractString)
    # Linux: DEEPBIND makes the library's libm calls (pow, exp, log, cbrt) resolve to the system libm
    # rather than to the libopenlibm already loaded in Julia's process. Elsewhere the two-level
    # namespace already binds them to the system library.
    h = dlopen(path, Sys.islinux() ? RTLD_LOCAL | RTLD_NOW | RTLD_DEEPBIND : RTLD_LOCAL | RTLD_NOW)
    s(x) = dlsym(h, x)
    return XCLib(
        h, s(:xc_functional_get_number), s(:xc_func_alloc), s(:xc_func_init), s(:xc_func_end), s(:xc_func_free),
        s(:xc_func_get_info), s(:xc_func_info_get_flags), s(:xc_version_string),
        (s(:xc_lda_exc), s(:xc_lda_exc_vxc), s(:xc_lda_fxc)), (s(:xc_gga_exc), s(:xc_gga_exc_vxc), s(:xc_gga_fxc)),
    )
end

xclib_version(L::XCLib) = unsafe_string(ccall(L.version, Cstring, ()))

const XCLIB_ORDER_FLAGS = (Cint(1), Cint(2), Cint(4))

# An initialized functional of the library: the Libxc name `id` with `nspin` spin channels.
mutable struct XCFunctional
    lib::XCLib
    ptr::Ptr{Cvoid}
    id::Symbol
    gga::Bool
    flags::Cint
end

# The functional, or the reason it is not available: the library does not know the name, or its
# initialization failed.
function xclib_init(L::XCLib, id::Symbol, nspin::Integer)
    n = ccall(L.number, Cint, (Cstring,), string(id))
    n > 0 || return "xc_functional_get_number(\"$id\") returned $n"
    p = ccall(L.alloc, Ptr{Cvoid}, ())
    p == C_NULL && error("xc_func_alloc returned NULL")
    r = ccall(L.init, Cint, (Ptr{Cvoid}, Cint, Cint), p, n, nspin)
    if r != 0
        ccall(L.free, Cvoid, (Ptr{Cvoid},), p)
        return "xc_func_init($id = $n, nspin = $nspin) returned $r"
    end
    flags = ccall(L.flags, Cint, (Ptr{Cvoid},), ccall(L.info, Ptr{Cvoid}, (Ptr{Cvoid},), p))
    f = XCFunctional(L, p, id, !startswith(string(id), "lda_"), flags)
    finalizer(xclib_free!, f)
    return f
end

function xclib_free!(f::XCFunctional)
    if f.ptr != C_NULL
        ccall(f.lib.finish, Cvoid, (Ptr{Cvoid},), f.ptr)
        ccall(f.lib.free, Cvoid, (Ptr{Cvoid},), f.ptr)
        f.ptr = C_NULL
    end
    return nothing
end

has_order(f::XCFunctional, k::Integer) = all(j -> f.flags & XCLIB_ORDER_FLAGS[j + 1] != 0, 0:k)

"""
    xclib_probe(L, id, nspin, k) -> "available" or "not available"

Whether the library evaluates the Libxc functional `id` with `nspin` channels at every order 0 to
`k`, from the library's name lookup, its initialization result and its capability flags only.
"""
function xclib_probe(L::XCLib, id::Symbol, nspin::Integer, k::Integer)
    f = xclib_init(L, id, nspin)
    f isa String && return "not available"
    ok = has_order(f, k)
    xclib_free!(f)
    return ok ? "available" : "not available"
end

# Fills the outputs of orders 0 to k (`o.zk`, `o.vrho`, ...) at the points of `rho` (and `sigma`).
function xclib_evaluate!(f::XCFunctional, k::Integer, rho, sigma, o)
    f.ptr == C_NULL && error("xclib: ", f.id, " was freed")
    has_order(f, k) || error("xclib: ", f.id, " has no order ", k)
    L = f.lib
    p = f.ptr
    n = size(rho, ndims(rho))
    GC.@preserve rho sigma o begin
        if !f.gga
            if k == 0
                ccall(L.lda[1], Cvoid, (Ptr{Cvoid}, Csize_t, Ptr{Float64}, Ptr{Float64}), p, n, rho, o.zk)
            else
                ccall(L.lda[2], Cvoid, (Ptr{Cvoid}, Csize_t, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}), p, n, rho, o.zk, o.vrho)
            end
            k >= 2 && ccall(L.lda[3], Cvoid, (Ptr{Cvoid}, Csize_t, Ptr{Float64}, Ptr{Float64}), p, n, rho, o.v2rho2)
        else
            if k == 0
                ccall(L.gga[1], Cvoid, (Ptr{Cvoid}, Csize_t, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}), p, n, rho, sigma, o.zk)
            else
                ccall(
                    L.gga[2], Cvoid, (Ptr{Cvoid}, Csize_t, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}),
                    p, n, rho, sigma, o.zk, o.vrho, o.vsigma,
                )
            end
            k >= 2 && ccall(
                L.gga[3], Cvoid, (Ptr{Cvoid}, Csize_t, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}),
                p, n, rho, sigma, o.v2rho2, o.v2rhosigma, o.v2sigma2,
            )
        end
    end
    return nothing
end
