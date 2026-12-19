@testset "li4" begin
    cmpl_data = read_from(joinpath(@__DIR__, "data", "Li4.txt"), BigFloat)
    real_data = filter_real(cmpl_data)

    test_function_on_data(PolyLog.li4  , map(ComplexF64, cmpl_data), 0, 16*eps(Float64))
    test_function_on_data(PolyLog.reli4, map(Float64   , real_data), 0, 2*eps(Float64))
    test_function_on_data(x -> real(PolyLog.li4(x)), map(Float64, real_data), 0, 2*eps(Float64))

    # some values are subnormal
    test_function_on_data(PolyLog.li4  , map(ComplexF32, cmpl_data), 2*nextfloat(0.0f0), 2*eps(Float32))
    test_function_on_data(PolyLog.reli4, map(Float32   , real_data), 0, 2*eps(Float32))

    test_function_on_data(PolyLog.li4  , map(ComplexF16, cmpl_data), 1e-2, 1e-2)
    test_function_on_data(PolyLog.reli4, map(Float16   , real_data), 0, 2*eps(Float16))

    # types other than Float16, Float32, Float64 call li(4, z) and reli(4, x);
    # only every 100th complex point, because li(4, z) is slow for BigFloat
    setprecision(BigFloat, MAX_BINARY_DIGITS) do
        test_function_on_data(PolyLog.li4, cmpl_data[1:100:end, :], 32*eps(BigFloat), 32*eps(BigFloat))
        test_function_on_data(PolyLog.reli4, real_data, 16*eps(BigFloat), 16*eps(BigFloat))
        @test typeof(PolyLog.li4(BigFloat(0.5))) == Complex{BigFloat}
        @test typeof(PolyLog.li4(Complex{BigFloat}(0.5, 0.5))) == Complex{BigFloat}
        @test typeof(PolyLog.reli4(BigFloat(0.5))) == BigFloat
    end

    # test signbit for 0.0 and -0.0 arguments
    for T in (Float16, Float32, Float64, BigFloat)
        @test  signbit(PolyLog.reli4(T(-0.0)))
        @test !signbit(PolyLog.reli4(T( 0.0)))
        @test  signbit(real(PolyLog.li4(T(-0.0))))
        @test !signbit(imag(PolyLog.li4(T(-0.0))))
        @test !signbit(real(PolyLog.li4(T( 0.0))))
        @test !signbit(imag(PolyLog.li4(T( 0.0))))
        @test !signbit(real(PolyLog.li4(Complex{T}(0.0, 0.0))))
        @test !signbit(imag(PolyLog.li4(Complex{T}(0.0, 0.0))))
        @test  signbit(real(PolyLog.li4(Complex{T}(-0.0, 0.0))))
        @test !signbit(imag(PolyLog.li4(Complex{T}(-0.0, 0.0))))
        @test !signbit(real(PolyLog.li4(Complex{T}(0.0, -0.0))))
        @test  signbit(imag(PolyLog.li4(Complex{T}(0.0, -0.0))))
        @test  signbit(real(PolyLog.li4(Complex{T}(-0.0, -0.0))))
        @test  signbit(imag(PolyLog.li4(Complex{T}(-0.0, -0.0))))
    end

    zeta4 = 1.0823232337111382

    @test PolyLog.reli4(1.0) == zeta4
    @test PolyLog.reli4(1.0f0) ≈ zeta4
    @test PolyLog.reli4(Float16(1.0)) ≈ zeta4
    @test PolyLog.reli4(1//1) ≈ zeta4
    @test PolyLog.reli4(1) ≈ zeta4

    @test PolyLog.li4(1.0) == zeta4
    @test PolyLog.li4(1.0f0) ≈ zeta4
    @test PolyLog.li4(Float16(1.0)) ≈ zeta4
    @test PolyLog.li4(1//1) ≈ zeta4
    @test PolyLog.li4(1) ≈ zeta4

    @test PolyLog.li4(1.0 + 0.0im) == zeta4
    @test PolyLog.li4(1.0f0 + 0.0f0im) ≈ zeta4
    @test PolyLog.li4(ComplexF16(1.0 + 0.0im)) ≈ zeta4
    @test PolyLog.li4(1//1 + 0//1im) ≈ zeta4
    @test PolyLog.li4(1 + 0im) ≈ zeta4

    # test value that causes overflow if squared
    @test PolyLog.li4(1e300 + 1im) ≈ -9.4863817894708364e9 + 1.725875455850714e8im rtol=eps(Float64)
    @test PolyLog.li4(1.0 + 1e300im) ≈ -9.4872648206269765e9 + 8.62951114411071e7im rtol=eps(Float64)

    # infinite arguments
    for x in (Inf, -Inf)
        @test PolyLog.reli4(x) == -Inf
        @test PolyLog.reli4(Float32(x)) == -Inf
        @test PolyLog.li4(Complex(x, 0.0)) == Complex(-Inf, 0.0)
        @test PolyLog.li4(Complex(1.0, x)) == Complex(-Inf, 0.0)
    end
    @test isnan(PolyLog.li4(Complex(NaN, 1.0)))

    # test points around |log(z)| = 1, close to the negative real axis and
    # close to z = 1
    for z in (0.54 - 0.84im, 0.5476242553739632 + 0.8918274416577945im, 0.37 + 0.08im, 2.7 - 0.01im,
              -1.04 - 1e-27im, -0.99 + 1e-20im, -30 + 1e-9im, 1.002 + 1e-8im, 1.00001 - 1e-7im)
        expected = setprecision(() -> PolyLog.li(4, Complex{BigFloat}(z)), BigFloat, 400)
        @test PolyLog.li4(z) ≈ expected rtol=16*eps(Float64)
        @test imag(PolyLog.li4(z)) ≈ imag(expected) rtol=64*eps(Float64)
        z = ComplexF32(z)
        expected = setprecision(() -> PolyLog.li(4, Complex{BigFloat}(z)), BigFloat, 400)
        @test PolyLog.li4(z) ≈ expected rtol=eps(Float32)
        @test imag(PolyLog.li4(z)) ≈ imag(expected) rtol=eps(Float32)
    end

    # the small imaginary part must be precise on and close to the branch cut
    for x in (1.5, 2.6, 2.72, 2.8, 3.1, 4.2, 10.0, 1e3), y in (0.0, -0.0, 1e-20, -1e-20, 1e-3, -1e-3)
        z = Complex(x, y)
        # on the branch cut the value below the cut is returned
        zb = Complex(big(x), iszero(y) ? -big(1e-200) : big(y))
        expected = setprecision(() -> PolyLog.li(4, zb), BigFloat, 400)
        @test PolyLog.li4(z) ≈ expected rtol=8*eps(Float64)
        @test imag(PolyLog.li4(z)) ≈ imag(expected) rtol=16*eps(Float64)
    end
end
