@testset "fac" begin
    @test_throws DomainError PolyLog.fac(-1, Float64)
    @test_throws DomainError PolyLog.fac(-1, BigFloat)

    @test typeof(PolyLog.fac(1, Float16)) == Float16
    @test typeof(PolyLog.fac(1, Float32)) == Float32
    @test typeof(PolyLog.fac(1, Float64)) == Float64
    @test typeof(PolyLog.fac(1, BigFloat)) == BigFloat

    @test PolyLog.fac(  0, Float64) == 1.0
    @test PolyLog.fac(  1, Float64) == 1.0
    @test PolyLog.fac(  2, Float64) == 2.0
    @test PolyLog.fac(  3, Float64) == 6.0
    @test PolyLog.fac(  4, Float64) == 24.0
    @test PolyLog.fac(170, Float64) == 7.2574156153079990e306
    @test PolyLog.fac(171, Float64) == Inf

    @test PolyLog.fac(  0, BigFloat) == BigFloat("1.0")
    @test PolyLog.fac(  1, BigFloat) == BigFloat("1.0")
    @test PolyLog.fac(  2, BigFloat) == BigFloat("2.0")
    @test PolyLog.fac(  3, BigFloat) == BigFloat("6.0")
    @test PolyLog.fac(  4, BigFloat) == BigFloat("24.0")
    @test PolyLog.fac(171, BigFloat) == BigFloat(factorial(big(171)))
    @test PolyLog.fac(typemax(Int), Float64) == Inf # n + 1 must not overflow
end

@testset "inv_fac" begin
    @test_throws DomainError PolyLog.inv_fac(-1, Float64)
    @test_throws DomainError PolyLog.inv_fac(-1, BigFloat)

    @test typeof(PolyLog.inv_fac(1, Float16)) == Float16
    @test typeof(PolyLog.inv_fac(1, Float32)) == Float32
    @test typeof(PolyLog.inv_fac(1, Float64)) == Float64
    @test typeof(PolyLog.inv_fac(1, BigFloat)) == BigFloat

    @test PolyLog.inv_fac(  0, Float64) == 1.0
    @test PolyLog.inv_fac(  1, Float64) == 1.0
    @test PolyLog.inv_fac(  2, Float64) == 1/2
    @test PolyLog.inv_fac(  3, Float64) == 1/6
    @test PolyLog.inv_fac(  4, Float64) == 1/24
    @test PolyLog.inv_fac(176, Float64) == 5.0529776809556651e-321
    @test PolyLog.inv_fac(177, Float64) == 2.8547896502574379e-323
    @test PolyLog.inv_fac(178, Float64) == 0.0
    @test PolyLog.inv_fac(typemax(Int), Float64) == 0.0 # n + 1 must not overflow

    @test PolyLog.inv_fac(  0, BigFloat) == BigFloat("1.0")
    @test PolyLog.inv_fac(  1, BigFloat) == BigFloat("1.0")
    @test PolyLog.inv_fac(  2, BigFloat) == BigFloat("1.0")/2
    @test PolyLog.inv_fac(  3, BigFloat) == BigFloat("1.0")/6
    @test PolyLog.inv_fac(  4, BigFloat) == BigFloat("1.0")/24
    @test PolyLog.inv_fac(178, BigFloat) == BigFloat(inv(factorial(big(178))))

    # for large n gamma(n + 1) is used, which is correctly rounded as well
    @test PolyLog.fac(5000, BigFloat) == BigFloat(factorial(big(5000)))
    @test PolyLog.inv_fac(5000, BigFloat) == inv(BigFloat(factorial(big(5000))))
    @test PolyLog.fac(typemax(Int), BigFloat) == Inf
    @test PolyLog.inv_fac(typemax(Int), BigFloat) == 0
end

@testset "fac_scaled" begin
    # 2^e f = m!, with 2^e >> floatmax
    for m in (0, 10, 170, 171, 250, 1000, 2^14)
        (f, e) = PolyLog.fac_scaled(m, Float64)
        @test ldexp(BigFloat(f), e) ≈ factorial(big(m)) rtol=4*eps(Float64)
    end
    # Stirling's formula for m > 2^14
    for m in (2^14 + 1, 10^6, 2^59)
        (f, e) = PolyLog.fac_scaled(m, Float64)
        @test log(big(f)) + e*log(big(2)) ≈ PolyLog.mpfr_lngamma(BigFloat(m) + 1) rtol=1e-12
    end
    @test Int128(2)^60*58 <= PolyLog.fac_scaled(2^60, Float64)[2] < Int128(2)^60*59
    @test big(2)^100*97 <= PolyLog.fac_scaled(big(2)^100, Float64)[2] < big(2)^100*99
    # BigFloat: m! overflows for m > 2^56
    setprecision(BigFloat, 256) do
        for m in (5, 2^57, typemax(Int), big(2)^100)
            (f, e) = PolyLog.fac_scaled(m, BigFloat)
            expected = setprecision(() -> PolyLog.mpfr_lngamma(BigFloat(m) + 1), BigFloat, 600)
            @test setprecision(() -> log(big(f)) + e*log(big(2)), BigFloat, 600) ≈ expected rtol=eps(BigFloat)/expected
        end
    end
end

@testset "pow_inv_fac" begin
    @test PolyLog.pow_inv_fac(2.0, 3, Float64) == 8/6
    @test PolyLog.pow_inv_fac(1000.0, 200, Float64) ≈ 1000.0^100/factorial(big(200))*1000.0^100 rtol=256*eps(Float64)
    @test PolyLog.pow_inv_fac(2.0, typemax(Int), Float64) == 0.0 # m + 1 must not overflow

    # BigFloat: precise also for complex l and large m (previously an
    # error of order m eps), and l^m and m! are not representable for
    # m = 2^58 (previously an endless loop)
    setprecision(BigFloat, 256) do
        for (l, m) in ((big(1000.5), 10^5), (Complex(big(1.5), big(0.5)), 10^6),
                       (3*big(2.0)^54, 2^58), (Complex(big(3.0), big(4.0))*2^54, 2^58))
            expected = setprecision(() -> exp(m*log(l) - PolyLog.mpfr_lngamma(BigFloat(m) + 1)), BigFloat, 456)
            @test PolyLog.pow_inv_fac(l, m, BigFloat) ≈ expected rtol=eps(BigFloat)
        end
        @test PolyLog.pow_inv_fac(big(0.5), 2^60, BigFloat) == 0
        @test PolyLog.pow_inv_fac(big(0.0), 5, BigFloat) == 0
    end
end

@testset "pow_norm" begin
    # 2^e p = l^m, |p| ~ 1
    @test PolyLog.pow_norm(0.75, 0) == (1.0, 0)
    @test PolyLog.pow_norm(0.75, 1) == (1.5, -1)
    for (l, m) in ((0.75, 2^40), (1.5 + 0.5im, 10^6), (-3.0 - 1e-5im, 2^62))
        (p, e) = PolyLog.pow_norm(l, m)
        @test e isa Int128
        @test 1 <= PolyLog.maxabs(p) < 2
        @test log(abs(big(p))) + e*log(big(2)) ≈ m*log(abs(big(l))) rtol=1e-12
    end
    (p, e) = PolyLog.pow_norm(1.5 + 0.5im, 10^6)
    @test PolyLog.ldexp_complex(Complex{BigFloat}(p), e) ≈ Complex{BigFloat}(1.5 + 0.5im)^10^6 rtol=1e-8
end
