@testset "li0" begin
    cmpl_data = read_from(joinpath(@__DIR__, "data", "Li0.txt"), BigFloat)
    real_data = filter_real(cmpl_data)

    setprecision(BigFloat, MAX_BINARY_DIGITS) do
        ep = 10*eps(BigFloat)
        test_function_on_data(PolyLog.li0, cmpl_data, ep, ep)
    end

    for (T, tol) in ((Float64, 1e-14), (Float32, 1e-6), (Float16, 1e-2))
        test_function_on_data(PolyLog.li0, map(Complex{T}, cmpl_data), tol, tol)
        test_function_on_data(PolyLog.li0, map(T, real_data), tol, tol)
    end

    test_signed_zeros(PolyLog.li0)

    test_value_for_types(PolyLog.li0, 2, -2.0)
    test_value_for_types(PolyLog.li0, 2, -2.0, complex=true)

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
    # 1/(1 - z) overflows, but Re(z/(1 - z)) = -1 (previously -Inf)
    @test PolyLog.li0(1.0 + 1e-310im) == Complex(-1.0,  Inf)
    @test PolyLog.li0(1.0 - 5e-324im) == Complex(-1.0, -Inf)
    # for BigFloat |1 - z|^2 may not be representable (previously NaN);
    # the exponent range of BigFloat depends on the platform
    ex = 3*(exponent(prevfloat(big(Inf)))÷4)
    @test PolyLog.li0(Complex(big(1), ldexp(big(1.0), -ex))) == Complex(-1, ldexp(big(1.0), ex))
    @test PolyLog.li0(Complex(ldexp(big(1.0), ex), big(1))) == -1

    # the imaginary part must be precise for large |z|
    for T in (Float64, BigFloat), z in (1e10 + 1im, -1e10 + 3e9im, 1e100 - 2e100im, 1e150 + 1im)
        expected = setprecision(() -> imag(z)/abs2(1 - Complex{BigFloat}(z)), BigFloat, 1400)
        @test imag(PolyLog.li0(Complex{T}(z))) ≈ expected rtol=8*eps(T)
    end
end
