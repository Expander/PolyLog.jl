@testset "li5" begin
    cmpl_data = read_from(joinpath(@__DIR__, "data", "Li5.txt"), BigFloat)

    test_function_on_data(PolyLog.li5, map(ComplexF64, cmpl_data), 0, 16*eps(Float64))
    # some values are subnormal
    test_function_on_data(PolyLog.li5, map(ComplexF32, cmpl_data), 2*nextfloat(0.0f0), 2*eps(Float32))
    test_function_on_data(PolyLog.li5, map(ComplexF16, cmpl_data), 1e-2, 1e-2)

    # types other than Float16, Float32, Float64 call li(5, z);
    # only every 100th complex point, because li(5, z) is slow for BigFloat
    setprecision(BigFloat, MAX_BINARY_DIGITS) do
        test_function_on_data(PolyLog.li5, cmpl_data[1:100:end, :], 32*eps(BigFloat), 32*eps(BigFloat))
        @test typeof(PolyLog.li5(BigFloat(0.5))) == Complex{BigFloat}
        @test typeof(PolyLog.li5(Complex{BigFloat}(0.5, 0.5))) == Complex{BigFloat}
    end

    # test signbit for 0.0 and -0.0 arguments
    for T in (Float16, Float32, Float64, BigFloat)
        @test  signbit(real(PolyLog.li5(T(-0.0))))
        @test !signbit(imag(PolyLog.li5(T(-0.0))))
        @test !signbit(real(PolyLog.li5(T( 0.0))))
        @test !signbit(imag(PolyLog.li5(T( 0.0))))
        @test !signbit(real(PolyLog.li5(Complex{T}(0.0, 0.0))))
        @test !signbit(imag(PolyLog.li5(Complex{T}(0.0, 0.0))))
        @test  signbit(real(PolyLog.li5(Complex{T}(-0.0, 0.0))))
        @test !signbit(imag(PolyLog.li5(Complex{T}(-0.0, 0.0))))
        @test !signbit(real(PolyLog.li5(Complex{T}(0.0, -0.0))))
        @test  signbit(imag(PolyLog.li5(Complex{T}(0.0, -0.0))))
        @test  signbit(real(PolyLog.li5(Complex{T}(-0.0, -0.0))))
        @test  signbit(imag(PolyLog.li5(Complex{T}(-0.0, -0.0))))
    end

    zeta5 = 1.0369277551433699

    @test PolyLog.li5(1.0 + 0.0im) == zeta5
    @test PolyLog.li5(1.0f0 + 0.0f0im) ≈ zeta5
    @test PolyLog.li5(ComplexF16(1.0 + 0.0im)) ≈ zeta5
    @test PolyLog.li5(1//1 + 0//1im) ≈ zeta5
    @test PolyLog.li5(1 + 0im) ≈ zeta5

    # test value that causes overflow if squared
    @test PolyLog.li5(1e300 + 1im) ≈ -1.3105197831948743e12 + 2.980481322754618e10im rtol=eps(Float64)
    @test PolyLog.li5(1.0 + 1e300im) ≈ -1.31072310968392418e12 + 1.490286896860219e10im rtol=eps(Float64)

    # infinite arguments
    for x in (Inf, -Inf)
        @test PolyLog.li5(Complex(x, 0.0)) == Complex(-Inf, 0.0)
        @test PolyLog.li5(Complex(1.0, x)) == Complex(-Inf, 0.0)
        @test PolyLog.li5(Complex(x, x)) == Complex(-Inf, 0.0)
    end
    @test isnan(PolyLog.li5(Complex(NaN, 1.0)))
end
