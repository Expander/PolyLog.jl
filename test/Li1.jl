@testset "li1" begin
    cmpl_data = read_from(joinpath(@__DIR__, "data", "Li1.txt"), BigFloat)
    real_data = filter_real(cmpl_data)

    setprecision(BigFloat, MAX_BINARY_DIGITS) do
        ep = 10*eps(BigFloat)
        test_function_on_data(PolyLog.li1  , cmpl_data, ep, ep)
        test_function_on_data(PolyLog.reli1, real_data, ep, ep)
    end

    test_function_on_data(PolyLog.li1  , map(ComplexF64, cmpl_data), 1e-14, 1e-14)
    test_function_on_data(PolyLog.reli1, map(Float64   , real_data), 1e-14, 1e-14)

    test_function_on_data(PolyLog.li1  , map(ComplexF32, cmpl_data), 1e-6, 1e-6)
    test_function_on_data(PolyLog.reli1, map(Float32   , real_data), 1e-6, 1e-6)

    test_function_on_data(PolyLog.li1  , map(ComplexF16, cmpl_data), 1e-2, 1e-2)
    test_function_on_data(PolyLog.reli1, map(Float16   , real_data), 1e-2, 1e-2)

    # test signbit for 0.0 and -0.0 arguments
    for T in (Float16, Float32, Float64, BigFloat)
        @test  signbit(PolyLog.reli1(T(-0.0)))
        @test !signbit(PolyLog.reli1(T( 0.0)))
        @test  signbit(real(PolyLog.li1(T(-0.0))))
        @test !signbit(imag(PolyLog.li1(T(-0.0))))
        @test !signbit(real(PolyLog.li1(T( 0.0))))
        @test !signbit(imag(PolyLog.li1(T( 0.0))))
        @test !signbit(real(PolyLog.li1(Complex{T}(0.0, 0.0))))
        @test !signbit(imag(PolyLog.li1(Complex{T}(0.0, 0.0))))
        @test  signbit(real(PolyLog.li1(Complex{T}(-0.0, 0.0))))
        @test !signbit(imag(PolyLog.li1(Complex{T}(-0.0, 0.0))))
        @test !signbit(real(PolyLog.li1(Complex{T}(0.0, -0.0))))
        @test  signbit(imag(PolyLog.li1(Complex{T}(0.0, -0.0))))
        @test  signbit(real(PolyLog.li1(Complex{T}(-0.0, -0.0))))
        @test  signbit(imag(PolyLog.li1(Complex{T}(-0.0, -0.0))))
    end

    # small |x|: 1 - x must not be rounded
    for T in (Float16, Float32, Float64, BigFloat)
        for x in (T(0.1), T(1e-3), T(1e-5), eps(T)/8, -eps(T)/8, T(-1e-5), T(-1e-3), T(-0.1))
            expected = setprecision(() -> -log(1 - big(x)), BigFloat, 1024)
            @test PolyLog.reli1(x)   ≈ expected rtol=2*eps(T)
            @test PolyLog.reli(1, x) ≈ expected rtol=2*eps(T)
            @test PolyLog.li1(x)     ≈ expected rtol=2*eps(T)
        end
    end

    # real and imaginary part must be precise separately
    for T in (Float16, Float32, Float64, BigFloat)
        tiny = nextfloat(zero(T)) # for subnormal results of type Float16
        for (x, y) in (
                (0.2116, 0.6152), (0.8, 0.98), (1.998, 0.0447), (1e-3, 0.0447), # |1 - z| ~ 1, Re(Li1(z)) ~ 0
                (1e-3, 1e-3), (-1e-3, 1e-4), (1 + 1e-2, 1e-3), (1 - 1e-2, -1e-3), # z ~ 0, z ~ 1
                (2, 1e-3), (10, -1e-3), (0.5, 1e-3), (-1e3, 1e-2), (1e4, -1e-2), # close to the real axis
                (1, 0.5), (0, 3), (-3, 4))
            z = Complex{T}(x, y)
            # -ln(1 - z) with |1 - z|^2 - 1 = x (x - 2) + y^2
            (re, im) = setprecision(BigFloat, 1024) do
                (u, v) = (big(real(z)), big(imag(z)))
                (-log1p(u*(u - 2) + v*v)/2, atan(v, 1 - u))
            end
            for res in (PolyLog.li1(z), PolyLog.li(1, z))
                @test real(res) ≈ re rtol=4*eps(T) atol=tiny
                @test imag(res) ≈ im rtol=4*eps(T) atol=tiny
            end
            @test PolyLog.li1(conj(z)) == conj(PolyLog.li1(z))
        end
    end

    # |1 - z| overflows
    for T in (Float16, Float32, Float64)
        m = floatmax(T)
        @test PolyLog.li1(Complex(m, -m)) ≈ Complex(-log(big(m)) - log(big(2))/2, -3*big(pi)/4) rtol=2*eps(T)
    end

    # infinite arguments
    for T in (Float16, Float32, Float64, BigFloat)
        for z in (Complex(T(Inf), T(0)), Complex(T(-Inf), T(0)), Complex(T(1), T(Inf)), Complex(T(Inf), T(-Inf)))
            @test PolyLog.li1(z) == PolyLog.li(1, z) == Complex(T(-Inf), T(0))
        end
        @test isnan(PolyLog.li1(Complex(T(NaN), T(1))))
    end

    @test PolyLog.reli1(-1.0) ≈ -log(2.0)
    @test PolyLog.reli1(-1.0f0) ≈ -log(2.0f0)
    @test PolyLog.reli1(Float16(-1.0)) ≈ Float16(-log(2.0))
    @test PolyLog.reli1(-1//1) == -log(2.0)
    @test PolyLog.reli1(-1) ≈ -log(2.0)
    @test PolyLog.reli1(1.0) == Inf

    @test PolyLog.li1(-1.0) ≈ -log(2.0)
    @test PolyLog.li1(-1.0f0) ≈ -log(2.0f0)
    @test PolyLog.li1(Float16(-1.0)) ≈ Float16(-log(2.0))
    @test PolyLog.li1(-1//1) == -log(2.0)
    @test PolyLog.li1(-1) ≈ -log(2.0)
    @test PolyLog.li1(1.0) == Inf

    @test PolyLog.li1(-1.0 + 0.0im) == -log(2.0)
    @test PolyLog.li1(-1.0f0 + 0.0f0im) ≈ -log(2.0f0)
    @test PolyLog.li1(ComplexF16(-1.0 + 0.0im)) ≈ Float16(-log(2.0))
    @test PolyLog.li1(-1//1 + 0//1im) ≈ -log(2.0)
    @test PolyLog.li1(-1 + 0im) ≈ -log(2.0)
    @test PolyLog.li1(1.0 + 0.0im) == Inf

    # test value that causes overflow if squared
    @test PolyLog.li1(1e300 + 1im) ≈ -690.77552789821371 + 3.14159265358979im rtol=eps(Float64)
    @test PolyLog.li1(1.0 + 1e300im) ≈ -690.77552789821371 + 1.5707963267948966im rtol=eps(Float64)

    # integer and rational arguments are converted to floating point
    @test PolyLog.reli1(1) == Inf
    @test PolyLog.reli1(big(1)) == Inf
    @test PolyLog.reli1(big(1)) isa BigFloat
    @test PolyLog.reli1(1//1) == Inf
    @test PolyLog.reli1(1//1) isa Float64
    @test PolyLog.reli1(0) isa Float64
    @test PolyLog.reli1(2) isa Float64
    @test PolyLog.li1(0) isa ComplexF64
    @test PolyLog.li1(0 + 0im) isa ComplexF64
    @test PolyLog.li1(big(0)) isa Complex{BigFloat}
end
