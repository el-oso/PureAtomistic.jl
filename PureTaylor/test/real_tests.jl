# Taylor numbers as `Real`s: conversion from other reals, promotion, `float`, and comparison by the
# value.

@testitem "conversion from a real" begin
    const T3 = Taylor{2, 2, 3, Float64, 6}
    # A non-Taylor real is the constant; exact: the value is converted, the rest is zero.
    @test T3(π).c === (Float64(π), 0.0, 0.0, 0.0, 0.0, 0.0)
    @test convert(T3, 2).c === (2.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    @test convert(Taylor{2, 2, 3, Float32, 6}, 0.1).c === (0.1f0, 0.0f0, 0.0f0, 0.0f0, 0.0f0, 0.0f0)
    @test convert(Taylor{2, 2, 0, Float64, 1}, 1 // 2).c === (0.5,)
    # A Taylor number keeps its coefficients, with zeros where its mask stores nothing.
    x = variable(Val(2), Val(2), Val(2), 3.0, 0.5)                   # 3 + 0.5 u₂, mask 2
    @test T3(x).c === (3.0, 0.0, 0.5, 0.0, 0.0, 0.0)
    @test convert(T3, x).c === (3.0, 0.0, 0.5, 0.0, 0.0, 0.0)
    @test convert(Taylor{2, 2, 3, Float32, 6}, x).c === (3.0f0, 0.0f0, 0.5f0, 0.0f0, 0.0f0, 0.0f0)
    # The same type is returned as given.
    y = T3((1.0, 2.0, 3.0, 4.0, 5.0, 6.0))
    @test convert(T3, y) === y && T3(y) === y
    # A variable the target mask does not hold cannot be represented.
    @test_throws InexactError convert(Taylor{2, 2, 1, Float64, 3}, x)
    # Arrays of Taylor numbers take reals.
    v = zeros(T3, 2)
    v[1] = 2
    @test v[1].c === (2.0, 0.0, 0.0, 0.0, 0.0, 0.0)
end

@testitem "promotion with reals" begin
    const T3 = Taylor{2, 2, 3, Float64, 6}
    @test promote_type(T3, Int) === T3
    @test promote_type(Int, T3) === T3
    @test promote_type(Taylor{2, 2, 3, Float32, 6}, Float64) === T3
    @test promote_type(T3, Rational{Int}) === T3
    # Two masks promote to their union, and the coefficient types to their promotion.
    @test promote_type(Taylor{2, 2, 1, Float64, 3}, Taylor{2, 2, 2, Float32, 3}) === T3
    x = variable(Val(2), Val(2), Val(1), 1.0)
    a, b = promote(x, 2)
    @test a === Taylor{2, 2, 1, Float64, 3}((1.0, 1.0, 0.0)) && b === Taylor{2, 2, 1, Float64, 3}((2.0, 0.0, 0.0))
    c, d = promote(x, variable(Val(2), Val(2), Val(2), 2.0))
    @test c.c === (1.0, 1.0, 0.0, 0.0, 0.0, 0.0) && d.c === (2.0, 0.0, 1.0, 0.0, 0.0, 0.0)
    # Taylor numbers of different shapes do not combine.
    msg = "PureTaylor: Taylor numbers in N = 2 variables to order K = 2 and in N = 1 variables to order K = 2 cannot be combined"
    @test_throws msg promote(x, variable(Val(1), Val(2), Val(1), 1.0))
    @test_throws msg x < variable(Val(1), Val(2), Val(1), 1.0)
    @test_throws "PureTaylor: Taylor numbers in N = 2 variables to order K = 1 and in N = 2 variables to order K = 2 cannot be combined" (
        variable(Val(2), Val(1), Val(1), 1.0) == x
    )
end

@testitem "float of a Taylor number" begin
    a = Taylor{1, 1, 1, Int, 2}((1, 2))
    @test float(typeof(a)) === Taylor{1, 1, 1, Float64, 2}
    @test float(a).c === (1.0, 2.0)
    x = variable(Val(1), Val(2), Val(1), 1.0f0)
    @test float(x) === x
end


@testitem "float of a constant Taylor number" begin
    c = Taylor{2, 2, 3, Float64, 6}((0.1, 0.0, 0.0, 0.0, 0.0, 0.0))
    @test Float64(c) === 0.1 && Float32(c) === 0.1f0 && Float16(c) === Float16(0.1)
    @test Float64(constant(Val(1), Val(2), 2.5f0)) === 2.5
    @test convert(Float64, c) === 0.1
    # A conversion would drop the derivatives of a non-constant Taylor number.
    @test_throws InexactError Float64(variable(Val(2), Val(2), Val(1), 0.1))
    @test_throws InexactError Float32(Taylor{2, 2, 3, Float64, 6}((0.1, 0.0, 0.0, 0.0, 0.0, 1.0e-300)))
end

@testitem "comparisons: values first, then the higher coefficients" begin
    x = variable(Val(2), Val(2), Val(1), 1.0, 5.0)                   # 1 + 5 u₁
    y = variable(Val(2), Val(2), Val(2), 2.0, -5.0)                  # 2 − 5 u₂
    # Different values: the values decide.
    @test x < y && !(y < x) && x <= y && !(y <= x) && y > x
    @test x < 2 && !(x < 0.5) && 0.5 < x && !(2 < x) && x <= 2 && 0.5 <= x && !(x <= 0.5)
    @test isless(x, y) && !isless(y, x) && isless(x, 2) && isless(0, x) && isless(x, 1.5) && isless(0.5, x)
    # Equal values: the first coefficient of order 1 or above that differs decides.
    z = variable(Val(2), Val(2), Val(2), 1.0)                         # 1 + u₂
    @test z < x && !(x < z) && z <= x && x <= x && !(x < x)          # (1, 0, 1) before (1, 5, 0)
    @test 1 < x && !(x < 1) && !(x <= 1) && 1 <= x && x > 1
    @test -x < -1 && !(-1 < -x) && isless(-x, -1) && !isless(-1, -x) && isless(1, x) && !isless(x, 1)
    @test isless(-x, -1.0) && isless(1.0, x) && !isless(x, 1.0) && !isless(-1.0, -x)
    @test isless(z, x) && !isless(x, z)
    # Equality and iszero need every coefficient.
    @test x == x && x != z && x != 1 && 1 != x && !(x == 1.0)
    @test x - (x - 1) == 1 && 1 == x - (x - 1) && x == Taylor{2, 2, 3, Float64, 6}((1.0, 5.0, 0.0, 0.0, 0.0, 0.0))
    @test !iszero(x - 1) && iszero(x - x)
    # No floating-point value equals an irrational.
    c = constant(Val(1), Val(1), 3.0)
    @test !(c == π) && !(π == c) && !(variable(Val(1), Val(1), Val(1), Float64(π)) == π)
    # A NaN coefficient breaks equality and orders nothing.
    n = Taylor{1, 1, 1, Float64, 2}((1.0, NaN))
    @test n != 1 && n != n && !(n < 1) && !(1 < n)
    @test isless(1, n) && !isless(n, 1)                               # isless puts NaN last
    # The Base functions built on comparison follow.
    @test max(x, 0.5) === x
    @test min(x, y).c === (1.0, 5.0, 0.0, 0.0, 0.0, 0.0)          # x, promoted to the union of the masks
    @test abs(-x) === x && abs(x) === x && abs(-(x - 1)).c == (0.0, 5.0, 0.0)
end

@testitem "promotion with BigFloat" begin
    # Base promotes BigFloat with any Real, so the rule must resolve both argument orders.
    T = Taylor{1, 1, 1, BigFloat, 2}
    @test promote_type(T, BigFloat) === T
    @test promote_type(BigFloat, T) === T
    @test promote_type(Complex{T}, BigFloat) === Complex{T}
    @test promote_type(Taylor{1, 1, 1, Float64, 2}, BigFloat) === T
    @test promote_type(BigFloat, Taylor{1, 1, 1, Float64, 2}) === T
    x = variable(Val(1), Val(1), Val(1), big"0.5", big"1.0")
    z = complex(x, big"0.25") * big"2.0"
    @test z isa Complex{T}
    @test real(z).c == (big"1.0", big"2.0")
end

@testitem "floor to an integer type" begin
    x = variable(Val(1), Val(2), Val(1), 2.75, 1.0)
    @test floor(Int, x) === 2
    @test floor(Int, -x) === -3
    y = variable(Val(1), Val(1), Val(1), big"2.75", big"1.0")
    @test floor(Int, y) === 2
    @test_throws InexactError floor(Int8, variable(Val(1), Val(1), Val(1), 1.0e5, 1.0))
end
