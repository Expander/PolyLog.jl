if isdefined(Base, :get_extension)
    import ForwardDiff
    import ChainRulesTestUtils
    const ChainRulesCore = ChainRulesTestUtils.ChainRulesCore

    @testset "ForwardDiff" begin
        @test ForwardDiff.derivative(PolyLog.li0, float(pi)) == 1/(1 - pi)^2
        @test ForwardDiff.derivative(PolyLog.li0, 0.0) == 1
        @test ForwardDiff.derivative(PolyLog.li0, 1.0) == Inf

        @test ForwardDiff.derivative(PolyLog.reli1, float(pi)) == 1/(1 - pi)
        @test ForwardDiff.derivative(PolyLog.reli1, 0.0) == 1.0
        ChainRulesTestUtils.test_frule(PolyLog.reli1, 0.0)
        ChainRulesTestUtils.test_rrule(PolyLog.reli1, float(pi))

        @test ForwardDiff.derivative(PolyLog.reli2, float(pi)) == PolyLog.reli1(pi)/pi
        @test ForwardDiff.derivative(PolyLog.reli2, 0.0) == 1.0
        ChainRulesTestUtils.test_frule(PolyLog.reli2, 0.0)
        ChainRulesTestUtils.test_rrule(PolyLog.reli2, float(pi))

        @test ForwardDiff.derivative(PolyLog.reli3, float(pi)) == PolyLog.reli2(pi)/pi
        @test ForwardDiff.derivative(PolyLog.reli3, 0.0) == 1.0
        ChainRulesTestUtils.test_frule(PolyLog.reli3, 0.0)
        ChainRulesTestUtils.test_rrule(PolyLog.reli3, float(pi))

        @test ForwardDiff.derivative(PolyLog.reli4, float(pi)) == PolyLog.reli3(pi)/pi
        @test ForwardDiff.derivative(PolyLog.reli4, 0.0) == 1.0
        ChainRulesTestUtils.test_frule(PolyLog.reli4, 0.0)
        ChainRulesTestUtils.test_rrule(PolyLog.reli4, float(pi))

        # function values (not only derivatives) at x = 0
        for f in (PolyLog.reli2, PolyLog.reli3, PolyLog.reli4, x -> PolyLog.reli(5, x), x -> PolyLog.reli(-3, x))
            d = f(ForwardDiff.Dual(0.0, 1.0))
            @test ForwardDiff.value(d) == 0.0
            @test ForwardDiff.partials(d)[1] == 1.0
            @test signbit(ForwardDiff.value(f(ForwardDiff.Dual(-0.0, 1.0))))
            @test ForwardDiff.derivative(x -> f(x)^2, 0.0) == 0.0
        end

        # derivative of reli(1, x) at the pole x = 1, consistent with reli1
        @test ForwardDiff.derivative(x -> PolyLog.reli(1, x), 1.0) == Inf
        @test ForwardDiff.derivative(x -> PolyLog.reli(1, x), 1.0) == ForwardDiff.derivative(PolyLog.reli1, 1.0)
        @test ChainRulesCore.frule((ChainRulesCore.NoTangent(), ChainRulesCore.NoTangent(), 1.0), PolyLog.reli, 1, 1.0)[2] == Inf

        for n in vcat(collect(-10:10), [100, 1000000])
            @test ForwardDiff.derivative(z -> PolyLog.reli(n, z), float(pi)) == PolyLog.reli(n - 1, pi)/pi
            @test ForwardDiff.derivative(z -> PolyLog.reli(n, z), 0.0) == 1.0
            ChainRulesTestUtils.test_frule(PolyLog.reli, n, 0.0)
            ChainRulesTestUtils.test_rrule(PolyLog.reli, n, float(pi))
        end
    end
end
