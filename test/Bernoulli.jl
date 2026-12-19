@testset "bernoulli_ratio" begin
    # B(2j)/(2j)!
    @test PolyLog.bernoulli_ratio(1) == 1//12
    @test PolyLog.bernoulli_ratio(2) == -1//720
    @test PolyLog.bernoulli_ratio(3) == 1//30240
    @test PolyLog.bernoulli_ratio(4) == -1//1209600
    @test PolyLog.bernoulli_ratio(5) == 1//47900160
    @test PolyLog.bernoulli_ratio(10) == -174611//(330*factorial(big(20)))
    @test typeof(PolyLog.bernoulli_ratio(1)) == Rational{BigInt}
    @test_throws DomainError PolyLog.bernoulli_ratio(0)

    @test PolyLog.tangent_numbers(1) == [1]
    @test PolyLog.tangent_numbers(6) == [1, 2, 16, 272, 7936, 353792]

    # extending c step by step
    c = Rational{BigInt}[]
    for nmax in (3, 10, 5, 40)
        PolyLog.extend_bernoulli_ratios!(c, nmax)
    end
    @test c == PolyLog.extend_bernoulli_ratios!(Rational{BigInt}[], 40)

    # 2 zeta(2j) = |B(2j)|/(2j)! (2 pi)^(2j)
    setprecision(BigFloat, 256) do
        for j in 1:60
            r = abs(PolyLog.bernoulli_ratio(j))
            z = BigFloat(numerator(r))/BigFloat(denominator(r))*(2*big(pi))^(2*j)/2
            @test z ≈ PolyLog.zeta(2*j, BigFloat) rtol=64*eps(BigFloat)
        end
    end

    # concurrent access, starting from an empty cache
    expected = PolyLog.extend_bernoulli_ratios!(Rational{BigInt}[], 400)
    for round in 1:5
        empty!(PolyLog.BERNOULLI_RATIOS)
        js = [mod(37*i + 11*round, 200) + 1 for i in 1:500]
        res = Vector{Rational{BigInt}}(undef, length(js))
        Threads.@threads for i in eachindex(js)
            res[i] = PolyLog.bernoulli_ratio(js[i])
        end
        @test all(res[i] == expected[js[i]] for i in eachindex(js))
        @test PolyLog.BERNOULLI_RATIOS == expected[1:length(PolyLog.BERNOULLI_RATIOS)]
    end
end
