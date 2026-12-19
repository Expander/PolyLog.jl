@testset "li3" begin
    cmpl_data = read_from(joinpath(@__DIR__, "data", "Li3.txt"), BigFloat)
    real_data = filter_real(cmpl_data)

    test_function_on_data(PolyLog.li3  , map(ComplexF64, cmpl_data), 0, 8*eps(Float64))
    test_function_on_data(PolyLog.reli3, map(Float64   , real_data), 0, 2*eps(Float64))

    # some values are subnormal
    test_function_on_data(PolyLog.li3  , map(ComplexF32, cmpl_data), 2*nextfloat(0.0f0), 2*eps(Float32))
    test_function_on_data(PolyLog.reli3, map(Float32   , real_data), 0, 2*eps(Float32))

    test_function_on_data(PolyLog.li3  , filter_ComplexF16(map(ComplexF16, cmpl_data)), 1e-2, 1e-2)
    test_function_on_data(PolyLog.reli3, map(Float16, real_data), 0, 2*eps(Float16))

    # types other than Float16, Float32, Float64 call li(3, z) and reli(3, x);
    # only every 100th complex point, because li(3, z) is slow for BigFloat
    setprecision(BigFloat, MAX_BINARY_DIGITS) do
        test_function_on_data(PolyLog.li3, cmpl_data[1:100:end, :], 32*eps(BigFloat), 32*eps(BigFloat))
        test_function_on_data(PolyLog.reli3, real_data, 16*eps(BigFloat), 16*eps(BigFloat))
        @test typeof(PolyLog.li3(BigFloat(0.5))) == Complex{BigFloat}
        @test typeof(PolyLog.li3(Complex{BigFloat}(0.5, 0.5))) == Complex{BigFloat}
        @test typeof(PolyLog.reli3(BigFloat(0.5))) == BigFloat
    end

    # test signbit for 0.0 and -0.0 arguments
    for T in (Float16, Float32, Float64, BigFloat)
        @test  signbit(PolyLog.reli3(T(-0.0)))
        @test !signbit(PolyLog.reli3(T( 0.0)))
        @test  signbit(real(PolyLog.li3(T(-0.0))))
        @test !signbit(imag(PolyLog.li3(T(-0.0))))
        @test !signbit(real(PolyLog.li3(T( 0.0))))
        @test !signbit(imag(PolyLog.li3(T( 0.0))))
        @test !signbit(real(PolyLog.li3(Complex{T}(0.0, 0.0))))
        @test !signbit(imag(PolyLog.li3(Complex{T}(0.0, 0.0))))
        @test  signbit(real(PolyLog.li3(Complex{T}(-0.0, 0.0))))
        @test !signbit(imag(PolyLog.li3(Complex{T}(-0.0, 0.0))))
        @test !signbit(real(PolyLog.li3(Complex{T}(0.0, -0.0))))
        @test  signbit(imag(PolyLog.li3(Complex{T}(0.0, -0.0))))
        @test  signbit(real(PolyLog.li3(Complex{T}(-0.0, -0.0))))
        @test  signbit(imag(PolyLog.li3(Complex{T}(-0.0, -0.0))))
    end

    zeta3 = 1.2020569031595943

    @test PolyLog.reli3(1.0) == zeta3
    @test PolyLog.reli3(1.0f0) ≈ zeta3
    @test PolyLog.reli3(Float16(1.0)) ≈ zeta3
    @test PolyLog.reli3(1//1) ≈ zeta3
    @test PolyLog.reli3(1) ≈ zeta3

    @test PolyLog.reli3(0.0) == 0.0
    @test PolyLog.reli3(0.5) == 0.53721319360804020 # (-2*Pi^2*log(2) + 4*log(2)^3 + 21*zeta(3))/24
    @test PolyLog.reli3(-1.0) == -0.90154267736969571 # -3/4*zeta(3)

    @test PolyLog.li3(1.0) == zeta3
    @test PolyLog.li3(1.0f0) ≈ zeta3
    @test PolyLog.li3(Float16(1.0)) ≈ zeta3
    @test PolyLog.li3(1//1) ≈ zeta3
    @test PolyLog.li3(1) ≈ zeta3

    @test PolyLog.li3(1.0 + 0.0im) == zeta3
    @test PolyLog.li3(1.0f0 + 0.0f0im) ≈ zeta3
    @test PolyLog.li3(ComplexF16(1.0 + 0.0im)) ≈ zeta3
    @test PolyLog.li3(1//1 + 0//1im) ≈ zeta3
    @test PolyLog.li3(1 + 0im) ≈ zeta3

    @test PolyLog.li3(0.0) == 0.0
    @test PolyLog.li3(0.5) == 0.53721319360804020 # (-2*Pi^2*log(2) + 4*log(2)^3 + 21*zeta(3))/24
    @test PolyLog.li3(-1.0) == -0.90154267736969571 # -3/4*zeta(3)

    # test value that causes overflow if squared
    @test PolyLog.li3(1e300 + 1im) ≈ -5.4934049431527088e7 + 749538.186928224im rtol=eps(Float64)
    @test PolyLog.li3(1.0 + 1e300im) ≈ -5.4936606061973454e7 + 374771.031356405im rtol=eps(Float64)

    # infinite arguments
    for x in (Inf, -Inf)
        @test PolyLog.reli3(x) == -Inf
        @test PolyLog.reli3(Float32(x)) == -Inf
        @test PolyLog.li3(Complex(x, 0.0)) == Complex(-Inf, 0.0)
        @test PolyLog.li3(Complex(1.0, x)) == Complex(-Inf, 0.0)
    end
    @test isnan(PolyLog.li3(Complex(NaN, 1.0)))

    # test points around |log(z)| = 1, close to the negative real axis and
    # close to z = 1
    for z in (0.54 - 0.84im, 0.5304701243642224 - 0.8258475718193928im, 0.37 + 0.001im, 2.7 - 0.01im,
              -1.0434233393620296 - 1.6312650985880457e-27im, -0.99 + 1e-20im, -30 + 1e-9im,
              1.0020605719721474 + 2.652420584937565e-8im, 1.0000054391793238 - 2.4912314982047453e-7im)
        expected = setprecision(() -> PolyLog.li(3, Complex{BigFloat}(z)), BigFloat, 400)
        @test PolyLog.li3(z) ≈ expected rtol=8*eps(Float64)
        @test imag(PolyLog.li3(z)) ≈ imag(expected) rtol=32*eps(Float64)
        z = ComplexF32(z)
        expected = setprecision(() -> PolyLog.li(3, Complex{BigFloat}(z)), BigFloat, 400)
        @test PolyLog.li3(z) ≈ expected rtol=eps(Float32)
        @test imag(PolyLog.li3(z)) ≈ imag(expected) rtol=eps(Float32)
    end
end
