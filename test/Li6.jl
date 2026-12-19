@testset "li6" begin
    cmpl_data = read_from(joinpath(@__DIR__, "data", "Li6.txt"), BigFloat)

    test_function_on_data(PolyLog.li6, map(ComplexF64, cmpl_data), 0, 16*eps(Float64))
    # some values are subnormal
    test_function_on_data(PolyLog.li6, map(ComplexF32, cmpl_data), 2*nextfloat(0.0f0), 2*eps(Float32))
    test_function_on_data(PolyLog.li6, map(ComplexF16, cmpl_data), 1e-2, 1e-2)

    # types other than Float16, Float32, Float64 call li(6, z);
    # only every 100th complex point, because li(6, z) is slow for BigFloat
    setprecision(BigFloat, MAX_BINARY_DIGITS) do
        # some reference values are accurate to only ~38 digits,
        # e.g. Li6(-1e-18 + 1e-40i)
        test_function_on_data(PolyLog.li6, cmpl_data[1:100:end, :], 128*eps(BigFloat), 128*eps(BigFloat))
        @test typeof(PolyLog.li6(BigFloat(0.5))) == Complex{BigFloat}
        @test typeof(PolyLog.li6(Complex{BigFloat}(0.5, 0.5))) == Complex{BigFloat}
    end

    # test signbit for 0.0 and -0.0 arguments
    for T in (Float16, Float32, Float64, BigFloat)
        @test  signbit(real(PolyLog.li6(T(-0.0))))
        @test !signbit(imag(PolyLog.li6(T(-0.0))))
        @test !signbit(real(PolyLog.li6(T( 0.0))))
        @test !signbit(imag(PolyLog.li6(T( 0.0))))
        @test !signbit(real(PolyLog.li6(Complex{T}(0.0, 0.0))))
        @test !signbit(imag(PolyLog.li6(Complex{T}(0.0, 0.0))))
        @test  signbit(real(PolyLog.li6(Complex{T}(-0.0, 0.0))))
        @test !signbit(imag(PolyLog.li6(Complex{T}(-0.0, 0.0))))
        @test !signbit(real(PolyLog.li6(Complex{T}(0.0, -0.0))))
        @test  signbit(imag(PolyLog.li6(Complex{T}(0.0, -0.0))))
        @test  signbit(real(PolyLog.li6(Complex{T}(-0.0, -0.0))))
        @test  signbit(imag(PolyLog.li6(Complex{T}(-0.0, -0.0))))
    end

    zeta6 = 1.0173430619844491

    @test PolyLog.li6(1.0 + 0.0im) == zeta6
    @test PolyLog.li6(1.0f0 + 0.0f0im) ≈ zeta6
    @test PolyLog.li6(ComplexF16(1.0 + 0.0im)) ≈ zeta6
    @test PolyLog.li6(1//1 + 0//1im) ≈ zeta6
    @test PolyLog.li6(1 + 0im) ≈ zeta6

    # test value that causes overflow if squared
    @test PolyLog.li6(1e300 + 1im) ≈ -1.5086876165613597e14 + 4.11768711823317e12im rtol=eps(Float64)
    @test PolyLog.li6(1.0 + 1e300im) ≈ -1.5090387516918862e14 + 2.0589500211678e12im rtol=eps(Float64)

    # infinite arguments
    for x in (Inf, -Inf)
        @test PolyLog.li6(Complex(x, 0.0)) == Complex(-Inf, 0.0)
        @test PolyLog.li6(Complex(1.0, x)) == Complex(-Inf, 0.0)
        @test PolyLog.li6(Complex(x, x)) == Complex(-Inf, 0.0)
    end
    @test isnan(PolyLog.li6(Complex(NaN, 1.0)))

    # test points around |log(z)| = 1, close to the negative real axis and
    # close to z = 1
    for z in (0.54 - 0.84im, 0.5476242553739632 + 0.8918274416577945im, 0.37 + 0.08im, 2.7 - 0.01im,
              -1.04 - 1e-27im, -0.99 + 1e-20im, -30 + 1e-9im, 1.002 + 1e-8im, 1.00001 - 1e-7im)
        expected = setprecision(() -> PolyLog.li(6, Complex{BigFloat}(z)), BigFloat, 400)
        @test PolyLog.li6(z) ≈ expected rtol=16*eps(Float64)
        @test imag(PolyLog.li6(z)) ≈ imag(expected) rtol=64*eps(Float64)
        z = ComplexF32(z)
        expected = setprecision(() -> PolyLog.li(6, Complex{BigFloat}(z)), BigFloat, 400)
        @test PolyLog.li6(z) ≈ expected rtol=eps(Float32)
        @test imag(PolyLog.li6(z)) ≈ imag(expected) rtol=eps(Float32)
    end

    # the small imaginary part must be precise on and close to the branch cut
    for x in (1.5, 2.6, 2.72, 2.8, 3.1, 4.2, 10.0, 1e3), y in (0.0, -0.0, 1e-20, -1e-20, 1e-3, -1e-3)
        z = Complex(x, y)
        # on the branch cut the value below the cut is returned
        zb = Complex(big(x), iszero(y) ? -big(1e-200) : big(y))
        expected = setprecision(() -> PolyLog.li(6, zb), BigFloat, 400)
        @test PolyLog.li6(z) ≈ expected rtol=8*eps(Float64)
        @test imag(PolyLog.li6(z)) ≈ imag(expected) rtol=16*eps(Float64)
    end
end
