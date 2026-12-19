@testset "li4" begin
    cmpl_data = read_from(joinpath(@__DIR__, "data", "Li4.txt"), BigFloat)
    real_data = filter_real(cmpl_data)

    test_function_on_data(PolyLog.li4  , map(ComplexF64, cmpl_data), 1e-14, 1e-14)
    test_function_on_data(PolyLog.reli4, map(Float64   , real_data), 0, 2*eps(Float64))

    test_function_on_data(PolyLog.li4  , map(ComplexF32, cmpl_data), 1e-6, 1e-6)
    test_function_on_data(PolyLog.reli4, map(Float32   , real_data), 0, 2*eps(Float32))

    test_function_on_data(PolyLog.li4  , map(ComplexF16, cmpl_data), 1e-2, 1e-2)
    test_function_on_data(PolyLog.reli4, map(Float16   , real_data), 0, 2*eps(Float16))

    # types other than Float16, Float32, Float64 call li(4, z) and reli(4, x);
    # only every 100th complex point, because li(4, z) is slow for BigFloat
    setprecision(BigFloat, MAX_BINARY_DIGITS) do
        test_function_on_data(PolyLog.li4, cmpl_data[1:100:end, :], 32*eps(BigFloat), 32*eps(BigFloat))
        test_function_on_data(PolyLog.reli4, real_data, 16*eps(BigFloat), 16*eps(BigFloat))
        @test typeof(PolyLog.li4(BigFloat(0.5))) == Complex{BigFloat}
        @test typeof(PolyLog.li4(Complex{BigFloat}(0.5, 0.5))) == Complex{BigFloat}
        @test typeof(PolyLog.reli4(BigFloat(0.5))) == BigFloat
    end

    # test signbit for 0.0 and -0.0 arguments
    for T in (Float16, Float32, Float64, BigFloat)
        @test  signbit(PolyLog.reli4(T(-0.0)))
        @test !signbit(PolyLog.reli4(T( 0.0)))
        @test  signbit(real(PolyLog.li4(T(-0.0))))
        @test !signbit(imag(PolyLog.li4(T(-0.0))))
        @test !signbit(real(PolyLog.li4(T( 0.0))))
        @test !signbit(imag(PolyLog.li4(T( 0.0))))
        @test !signbit(real(PolyLog.li4(Complex{T}(0.0, 0.0))))
        @test !signbit(imag(PolyLog.li4(Complex{T}(0.0, 0.0))))
        @test  signbit(real(PolyLog.li4(Complex{T}(-0.0, 0.0))))
        @test !signbit(imag(PolyLog.li4(Complex{T}(-0.0, 0.0))))
        @test !signbit(real(PolyLog.li4(Complex{T}(0.0, -0.0))))
        @test  signbit(imag(PolyLog.li4(Complex{T}(0.0, -0.0))))
        @test  signbit(real(PolyLog.li4(Complex{T}(-0.0, -0.0))))
        @test  signbit(imag(PolyLog.li4(Complex{T}(-0.0, -0.0))))
    end

    zeta4 = 1.0823232337111382

    @test PolyLog.reli4(1.0) == zeta4
    @test PolyLog.reli4(1.0f0) ≈ zeta4
    @test PolyLog.reli4(Float16(1.0)) ≈ zeta4
    @test PolyLog.reli4(1//1) ≈ zeta4
    @test PolyLog.reli4(1) ≈ zeta4

    @test PolyLog.li4(1.0) == zeta4
    @test PolyLog.li4(1.0f0) ≈ zeta4
    @test PolyLog.li4(Float16(1.0)) ≈ zeta4
    @test PolyLog.li4(1//1) ≈ zeta4
    @test PolyLog.li4(1) ≈ zeta4

    @test PolyLog.li4(1.0 + 0.0im) == zeta4
    @test PolyLog.li4(1.0f0 + 0.0f0im) ≈ zeta4
    @test PolyLog.li4(ComplexF16(1.0 + 0.0im)) ≈ zeta4
    @test PolyLog.li4(1//1 + 0//1im) ≈ zeta4
    @test PolyLog.li4(1 + 0im) ≈ zeta4

    # reli4 for x in [0.4, 0.8] and for 1/x in this interval,
    # where the old approximation had errors of up to ~180 ulp
    for (x, ref) in ((0.4 , 0.41091056478308663),
                     (0.45, 0.46397949403631344),
                     (0.5 , 0.5174790616738993 ),
                     (0.55, 0.5714290903099397 ),
                     (0.6 , 0.6258516695036639 ),
                     (0.65, 0.6807716391220862 ),
                     (0.7 , 0.7362172409491383 ),
                     (0.75, 0.7922210279728278 ),
                     (0.79, 0.837451378894505  ),
                     (1.3 , 1.463760652743563  ),
                     (1.6 , 1.8727369470312871 ),
                     (2.0 , 2.4278628067547032 ),
                     (2.4 , 2.972368682801035  ))
        @test PolyLog.reli4(x) ≈ ref rtol=2*eps(Float64)
        @test real(PolyLog.li4(x)) ≈ ref rtol=2*eps(Float64)
    end

    # reli4 for x in [-1, 0.4]
    for (x, ref) in ((-0.95 , -0.9018562448868572   ),
                     (-0.7  , -0.6728742689973309   ),
                     (-0.5  , -0.4857145378306064   ),
                     (-0.3  , -0.29468009578675625  ),
                     (-0.1  , -0.09938697032175837  ),
                     (-0.001, -0.0009999375123417745),
                     ( 0.001,  0.001000062512349587 ),
                     ( 0.05 ,  0.050157818136330606 ),
                     ( 0.1  ,  0.10063775311987117  ),
                     ( 0.2  ,  0.2026055828608338   ),
                     ( 0.24 ,  0.2437850704108155   ),
                     ( 0.3  ,  0.30599453530775617  ),
                     ( 0.35 ,  0.3582543496625472   ),
                     ( 0.39 ,  0.40034684825462513  ))
        @test PolyLog.reli4(x) ≈ ref rtol=eps(Float64)
    end

    # test value that causes overflow if squared
    @test PolyLog.li4(1e300 + 1im) ≈ -9.4863817894708364e9 + 1.725875455850714e8im rtol=eps(Float64)
    @test PolyLog.li4(1.0 + 1e300im) ≈ -9.4872648206269765e9 + 8.62951114411071e7im rtol=eps(Float64)

    # infinite arguments
    for x in (Inf, -Inf)
        @test PolyLog.reli4(x) == -Inf
        @test PolyLog.reli4(Float32(x)) == -Inf
        @test PolyLog.li4(Complex(x, 0.0)) == Complex(-Inf, 0.0)
        @test PolyLog.li4(Complex(1.0, x)) == Complex(-Inf, 0.0)
    end
    @test isnan(PolyLog.li4(Complex(NaN, 1.0)))
end
