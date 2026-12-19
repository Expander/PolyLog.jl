@testset "li0" begin
    cmpl_data = read_from(joinpath(@__DIR__, "data", "Li0.txt"), BigFloat)
    real_data = filter_real(cmpl_data)

    setprecision(BigFloat, MAX_BINARY_DIGITS) do
        ep = 10*eps(BigFloat)
        test_function_on_data(PolyLog.li0, cmpl_data, ep, ep)
    end

    test_function_on_data(PolyLog.li0, map(ComplexF64, cmpl_data), 1e-14, 1e-14)
    test_function_on_data(PolyLog.li0, map(Float64   , real_data), 1e-14, 1e-14)

    test_function_on_data(PolyLog.li0, map(ComplexF32, cmpl_data), 1e-6, 1e-6)
    test_function_on_data(PolyLog.li0, map(Float32   , real_data), 1e-6, 1e-6)

    test_function_on_data(PolyLog.li0, map(ComplexF16, cmpl_data), 1e-2, 1e-2)
    test_function_on_data(PolyLog.li0, map(Float16   , real_data), 1e-2, 1e-2)

    # test signbit for 0.0 and -0.0 arguments
    for T in (Float16, Float32, Float64, BigFloat)
        @test  signbit(real(PolyLog.li0(T(-0.0))))
        @test !signbit(imag(PolyLog.li0(T(-0.0))))
        @test !signbit(real(PolyLog.li0(T( 0.0))))
        @test !signbit(imag(PolyLog.li0(T( 0.0))))
        @test !signbit(real(PolyLog.li0(Complex{T}(0.0, 0.0))))
        @test !signbit(imag(PolyLog.li0(Complex{T}(0.0, 0.0))))
        @test  signbit(real(PolyLog.li0(Complex{T}(-0.0, 0.0))))
        @test !signbit(imag(PolyLog.li0(Complex{T}(-0.0, 0.0))))
        @test !signbit(real(PolyLog.li0(Complex{T}(0.0, -0.0))))
        @test  signbit(imag(PolyLog.li0(Complex{T}(0.0, -0.0))))
        @test  signbit(real(PolyLog.li0(Complex{T}(-0.0, -0.0))))
        @test  signbit(imag(PolyLog.li0(Complex{T}(-0.0, -0.0))))
    end

    @test PolyLog.li0(2.0) ≈ -2.0
    @test PolyLog.li0(2.0f0) ≈ -2.0f0
    @test PolyLog.li0(Float16(2.0)) ≈ Float16(-2.0)
    @test PolyLog.li0(2//1) == -2//1
    @test PolyLog.li0(2) ≈ -2.0

    @test PolyLog.li0(2.0 + 0.0im) == -2.0
    @test PolyLog.li0(2.0f0 + 0.0f0im) ≈ -2.0f0
    @test PolyLog.li0(ComplexF16(2.0 + 0.0im)) ≈ Float16(-2.0)
    @test PolyLog.li0(2//1 + 0//1im) ≈ -2.0
    @test PolyLog.li0(2 + 0im) ≈ -2.0

    # pole at z = 1
    @test PolyLog.li0(1.0) == Inf
    @test PolyLog.li0(1.0 + 0.0im) == Inf
    @test !isnan(PolyLog.li0(1.0 + 0.0im))
    @test PolyLog.li0(1) == Inf
    @test PolyLog.li0(1 + 0im) == Inf

    # limit z -> Inf
    @test PolyLog.li0(Inf) == -1.0
    @test PolyLog.li0(-Inf) == -1.0
    @test PolyLog.li0(BigFloat(Inf)) == -1
    @test PolyLog.li0(Complex(Inf, 0.0)) == -1.0
    @test PolyLog.li0(Complex(1.0, -Inf)) == -1.0

    # integer arguments are converted to floating point
    @test PolyLog.li0(0) isa Float64
    @test PolyLog.li0(0 + 0im) isa ComplexF64
    @test PolyLog.li0(big(0)) isa BigFloat

    # test value that causes overflow if squared
    @test PolyLog.li0(1e300 + 1im) ≈ -1.0 rtol=eps(Float64)
    @test PolyLog.li0(1.0 + 1e300im) ≈ -1.0 rtol=eps(Float64)

    # the imaginary part must be precise for large |z|
    for T in (Float64, BigFloat), z in (1e10 + 1im, -1e10 + 3e9im, 1e100 - 2e100im, 1e150 + 1im)
        expected = setprecision(() -> imag(z)/abs2(1 - Complex{BigFloat}(z)), BigFloat, 1400)
        @test imag(PolyLog.li0(Complex{T}(z))) ≈ expected rtol=8*eps(T)
    end
end
