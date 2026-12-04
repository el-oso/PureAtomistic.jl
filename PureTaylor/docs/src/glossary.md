# Glossary

Julia and computing terms used in this documentation, in alphabetical order. Mathematical terms
(multi-index, Taylor polynomial, convolution) are explained where they first appear on
[The mathematics](math.md).

**Allocation.** A request for new memory from the memory manager while a program runs. It costs
time, and the memory must later be reclaimed by the *garbage collector*. Code that "allocates
nothing" avoids both.

**`BigFloat`.** A number type with as many digits as requested. The tests use it as the exact
reference value.

**Bit mask.** An integer read as a row of binary digits, each one a yes/no flag. In a `Taylor`
type, bit ``i - 1`` of the mask says whether the number depends on variable ``i``. Mask 5 is
binary `101`: variables 1 and 3.

**Branch.** A point where the processor chooses between two paths, as in an `if`. A
*data-dependent* branch is one whose choice depends on the numbers being computed.
*Branch-free* code has none.

**Compile time and run time.** Julia translates a function to machine code the first time it is
called with arguments of given types (compile time), and then executes that machine code (run
time). Work done at compile time is done once, not on every call.

**Concrete type.** A type that says exactly how a value is stored, such as `Float64` or
`Taylor{2, 2, 3, Float64, 6}`, as opposed to a family of types such as `Real`.

**`Float32`, `Float64`.** The standard floating-point numbers with 32 and 64 bits: about 7 and 16
significant decimal digits.

**`fma` (fused multiply-add).** The operation ``x\,y + z`` computed with one rounding at the end,
instead of one after the product and one after the sum. Processors provide it as a single
instruction.

**Garbage collector.** The part of Julia that finds memory no longer in use and frees it.

**Generated function (`@generated`).** A function whose body is produced by a program that runs
at compile time and sees only the types of the arguments. PureTaylor uses it to write out the
arithmetic for each combination of variables, order and masks.

**Heap.** The memory region that *allocation* draws from. Compare *stack*.

**Immutable.** A value whose fields cannot be changed after it is created. An operation on a
`Taylor` returns a new value instead of modifying its argument.

**Inlining.** Replacing a function call by a copy of the function's body at the place of the
call. It removes the cost of the call and lets the compiler optimize across it.

**`isbits`.** A property of a type: its values are plain blocks of bits (numbers, or structures
and tuples of numbers) that contain no pointer to other memory. `isbitstype(T)` tests it. Such
values can be kept in registers or on the stack and copied freely.

**LLVM.** The compiler library that Julia uses to produce machine code. `@code_llvm f(x)` prints
LLVM's intermediate form of a compiled function, which shows which operations remain. An *LLVM
intrinsic* is an operation built into LLVM, such as the square root or `fma`, that becomes one
processor instruction instead of a function call.

**Method.** One definition of a function for particular argument types. `*` has one method for
two `Float64` and another for two `Taylor` numbers; Julia picks the method from the types of the
arguments.

**`NTuple{L, T}`.** A *tuple* of exactly `L` values, all of type `T`.

**Promotion.** Julia's rule for combining two numbers of different types: both are converted to
a common type first. A `Taylor` and a plain number promote to the `Taylor` type.

**`Rational`.** Julia's exact fractions, written `1//3`.

**`Real`.** The family of all real number types in Julia. A function that accepts a `Real`
accepts a `Taylor`.

**Register.** One of the few storage slots inside the processor itself, the fastest place to
keep a number.

**SIMD.** "Single instruction, multiple data": processor instructions that apply one arithmetic
operation to 2, 4 or 8 numbers at once. A compiler that rewrites a loop to use them has
*vectorized* the loop.

**Stack.** The memory region that holds the local values of the functions currently running. It
is reserved and released by moving one pointer, with no *allocation*.

**StrictMode.** A Julia package that checks properties of compiled code. PureTaylor uses it to
require that its functions are *type-stable* and allocate nothing.

**Trimming.** Building a standalone program that contains only the code it can reach
(`juliac --trim`). It requires that every call can be resolved at compile time. TrimCheck is the
package that tests this.

**Tuple.** A fixed-length, immutable list of values, written `(1.0, 2.0, 3.0)`. Its length is
part of its type.

**Type parameter.** A value or type written in braces after a type's name, such as the `2` and
`Float64` in `Taylor{2, 2, 3, Float64, 6}`. It is part of the type, so the compiler knows it.

**Type-stable.** A function is type-stable when the types of its result and of all its
intermediate values follow from the types of its arguments alone. The compiler can then emit
direct machine arithmetic with no checks of types at run time.

**ulp.** "Unit in the last place": the spacing between two neighboring floating-point numbers at
a given size. An error of 1 ulp means the result is off by one step in its last digit.

**Unrolled.** Written out as a sequence of statements instead of a loop.

**`Val`.** A wrapper that turns a value into a type: `Val(3)` has the type `Val{3}`. Passing
`Val(3)` instead of `3` lets the compiler see the number.

**Vectorize.** See *SIMD*.
