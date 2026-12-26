@testset "li1" begin
    cmpl_data = read_from(joinpath(@__DIR__, "data", "Li1.txt"), BigFloat)
    real_data = filter_real(cmpl_data)

    setprecision(BigFloat, MAX_BINARY_DIGITS) do
        ep = 10*eps(BigFloat)
        test_function_on_data(PolyLog.li1  , cmpl_data, ep, ep)
        test_function_on_data(PolyLog.reli1, real_data, ep, ep)
    end

    for (T, tol) in ((Float64, 1e-14), (Float32, 1e-6), (Float16, 1e-2))
        test_function_on_data(PolyLog.li1  , map(Complex{T}, cmpl_data), tol, tol)
        test_function_on_data(PolyLog.reli1, map(T, real_data), tol, tol)
    end

    test_signed_zeros(PolyLog.li1, PolyLog.reli1)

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

    for x in (-1, 1)
        expected = x == 1 ? Inf : -log(2.0)
        test_value_for_types(PolyLog.reli1, x, expected, rtol=eps(Float64))
        test_value_for_types(PolyLog.li1, x, expected, rtol=eps(Float64))
        test_value_for_types(PolyLog.li1, x, expected, rtol=eps(Float64), complex=true)
    end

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
