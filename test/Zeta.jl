@testset "zeta" begin
    @test typeof(PolyLog.zeta(1, Float16)) == Float16
    @test typeof(PolyLog.zeta(1, Float32)) == Float32
    @test typeof(PolyLog.zeta(1, Float64)) == Float64
    @test typeof(PolyLog.zeta(1, BigFloat)) == BigFloat
    @test typeof(PolyLog.zeta(2, Float16)) == Float16
    @test typeof(PolyLog.zeta(2, Float32)) == Float32
    @test typeof(PolyLog.zeta(2, Float64)) == Float64
    @test typeof(PolyLog.zeta(2, BigFloat)) == BigFloat

    @test PolyLog.zeta(-263, Float64) == Inf
    @test PolyLog.zeta(-262, Float64) == 0.0
    @test PolyLog.zeta(-261, Float64) == -Inf
    @test PolyLog.zeta(-259, Float64) == 8.7601563446229215e306
    @test PolyLog.zeta(-257, Float64) == -5.1754977470366798e303
    @test PolyLog.zeta(-255, Float64) == 3.1055517596048927e300
    @test PolyLog.zeta(  -4, Float64) == 0.0
    @test PolyLog.zeta(  -3, Float64) == 1/120
    @test PolyLog.zeta(  -2, Float64) == 0.0
    @test PolyLog.zeta(  -1, Float64) == -1/12
    @test PolyLog.zeta(   0, Float64) == -0.5
    @test PolyLog.zeta(   1, Float64) == Inf
    @test PolyLog.zeta(   2, Float64) == pi^2/6
    @test PolyLog.zeta(  32, Float64) == 1.0000000002328312
    @test PolyLog.zeta(  33, Float64) == 1.0000000001164155
    @test PolyLog.zeta(  34, Float64) == 1.0000000000582077
    @test PolyLog.zeta(  35, Float64) == 1.0000000000291039

    @test PolyLog.zeta(-262, BigFloat) == BigFloat("0.0")
    @test PolyLog.zeta(  -4, BigFloat) == BigFloat("0.0")
    @test PolyLog.zeta(  -3, BigFloat) == big(1)/120
    @test PolyLog.zeta(  -2, BigFloat) == BigFloat("0.0")
    @test PolyLog.zeta(  -1, BigFloat) == -big(1)/12
    @test PolyLog.zeta(   0, BigFloat) == BigFloat("-0.5")
    @test PolyLog.zeta(   1, BigFloat) == BigFloat(Inf)
    @test PolyLog.zeta(   2, BigFloat) ≈ big(pi)^2/6       rtol=eps(BigFloat)
    @test PolyLog.zeta(   4, BigFloat) ≈ big(pi)^4/90      rtol=eps(BigFloat)
    @test PolyLog.zeta(   6, BigFloat) ≈ big(pi)^6/945     rtol=10*eps(BigFloat)
    @test PolyLog.zeta(   8, BigFloat) ≈ big(pi)^8/9450    rtol=10*eps(BigFloat)
    @test PolyLog.zeta(  10, BigFloat) ≈ big(pi)^10/93555  rtol=10*eps(BigFloat)

    # zeta(n) for odd n < 0 from cached Bernoulli numbers, compared to
    # MPFR
    for prec in (53, 256, 400)
        setprecision(BigFloat, prec) do
            for n in vcat(-99:2:-1, -1021, -1023, -1025)
                @test PolyLog.zeta(n, BigFloat) ≈ PolyLog.zeta_mpfr(n) rtol=2*eps(BigFloat)
                @test precision(PolyLog.zeta(n, BigFloat)) == prec
            end
        end
    end
    # zeta(n) for n > 2 from the Euler-Maclaurin formula, compared to MPFR
    for prec in (2, 53, 256, 1100)
        setprecision(BigFloat, prec) do
            for n in unique(vcat(2:101, 1020:1025, prec:prec + 1))
                @test PolyLog.zeta(n, BigFloat) ≈ PolyLog.zeta_mpfr(n) rtol=2*eps(BigFloat)
                @test precision(PolyLog.zeta(n, BigFloat)) == prec
            end
        end
    end
    setprecision(BigFloat, 256) do
        @test PolyLog.zeta_euler_maclaurin(big(10)^30 + 1) == 1
        @test PolyLog.zeta_euler_maclaurin_terms(  3, 266) == (78, true)
        @test PolyLog.zeta_euler_maclaurin_terms( 61, 266) == (21, false)
        @test PolyLog.zeta_euler_maclaurin_terms(255, 266) == (3, false)
    end
    @test PolyLog.zeta(Int8(-127), BigFloat) == PolyLog.zeta(-127, BigFloat)
    @test PolyLog.zeta(big(-127), BigFloat) == PolyLog.zeta(-127, BigFloat)
    @test PolyLog.zeta(Int8(126), BigFloat) == PolyLog.zeta(126, BigFloat)
    @test PolyLog.zeta(big(126), BigFloat) == PolyLog.zeta(126, BigFloat)
end

@testset "zeta2" begin
    zeta2F64 = 1.6449340668482264

    @test PolyLog.zeta2(Float16) == Float16(zeta2F64)
    @test PolyLog.zeta2(Float32) == Float32(zeta2F64)
    @test PolyLog.zeta2(Float64) == zeta2F64
    @test PolyLog.zeta2(BigFloat) == PolyLog.zeta(2, BigFloat)
end
