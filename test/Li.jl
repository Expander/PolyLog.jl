struct Ni
    n::Integer
    eps::Float64
end

@testset "li" begin
    nis = (
        Ni(    -10, 1e-09),
        Ni(     -9, 1e-10),
        Ni(     -8, 1e-10),
        Ni(     -7, 1e-12),
        Ni(     -6, 1e-12),
        Ni(     -5, 1e-10),
        Ni(     -4, 1e-13),
        Ni(     -3, 1e-13),
        Ni(     -2, 1e-13),
        Ni(     -1, 1e-14),
        Ni(      0, 1e-14),
        Ni(      1, 1e-14),
        Ni(      2, 1e-14),
        Ni(      3, 1e-14),
        Ni(      4, 1e-14),
        Ni(      5, 1e-14),
        Ni(      6, 1e-14),
        Ni(    100, 1e-14),
        Ni(1000000, 1e-14)
    )

    for ni in nis
        n = ni.n

        complex_data = read_from(joinpath(@__DIR__, "data", "Li$(n).txt"), BigFloat)
        real_data = filter_real(complex_data)

        # test reli(n, z)
        setprecision(BigFloat, MAX_BINARY_DIGITS) do
            for T in (Float16, Float32, Float64, BigFloat)
                ep = ni.eps*eps(T)/eps(Float64)
                for TN in (Int8, Int16, Int32, Int64, Int128)
                    (n > typemax(TN) || n < typemin(TN)) && continue
                    test_function_on_data(z -> PolyLog.reli(TN(n), z), map(T, real_data), ep, ep)
                end
                test_function_on_data(z -> PolyLog.reli(big(n), z), map(T, real_data), ep, ep)
            end
        end

        # test li(n, z)
        setprecision(BigFloat, MAX_BINARY_DIGITS) do
            for T in (Float32, Float64, BigFloat)
                T == BigFloat && (n < 0 || n > 2) && continue # tests take too long
                ep = ni.eps*eps(T)/eps(Float64)
                for TN in (Int8, Int16, Int32, Int64, Int128)
                    (n > typemax(TN) || n < typemin(TN)) && continue
                    test_function_on_data(z -> PolyLog.li(TN(n), z), map(Complex{T}, complex_data), ep, ep)
                end
                test_function_on_data(z -> PolyLog.li(big(n), z), map(Complex{T}, complex_data), ep, ep)
            end
        end

        # test signbit for 0.0 and -0.0 arguments
        for T in (Float16, Float32, Float64)
            @test  signbit(real(PolyLog.li(n, T(-0.0))))
            @test !signbit(imag(PolyLog.li(n, T(-0.0))))
            @test !signbit(real(PolyLog.li(n, T( 0.0))))
            @test !signbit(imag(PolyLog.li(n, T( 0.0))))
            @test !signbit(real(PolyLog.li(n, Complex{T}(0.0, 0.0))))
            @test !signbit(imag(PolyLog.li(n, Complex{T}(0.0, 0.0))))
            @test  signbit(real(PolyLog.li(n, Complex{T}(-0.0, 0.0))))
            @test !signbit(imag(PolyLog.li(n, Complex{T}(-0.0, 0.0))))
            @test !signbit(real(PolyLog.li(n, Complex{T}(0.0, -0.0))))
            @test  signbit(imag(PolyLog.li(n, Complex{T}(0.0, -0.0))))
            @test  signbit(real(PolyLog.li(n, Complex{T}(-0.0, -0.0))))
            @test  signbit(imag(PolyLog.li(n, Complex{T}(-0.0, -0.0))))
        end

        # Li(n,1) = zeta(n) for n > 0 and Li(n,1) has a pole for n <= 0
        zeta = n > 0 ? PolyLog.zeta(n, Float64) : Inf

        @test PolyLog.reli(n, 1.0) == zeta
        @test PolyLog.reli(n, 1.0f0) ≈ zeta
        @test PolyLog.reli(n, Float16(1.0)) ≈ zeta
        @test PolyLog.reli(n, 1//1) ≈ zeta
        @test PolyLog.reli(n, 1) ≈ zeta
        @test PolyLog.reli(n, BigFloat("1.0")) == (n > 0 ? PolyLog.zeta(n, BigFloat) : Inf)

        @test PolyLog.li(n, 1.0) == zeta
        @test PolyLog.li(n, 1.0f0) ≈ zeta
        @test PolyLog.li(n, Float16(1.0)) ≈ zeta
        @test PolyLog.li(n, 1//1) ≈ zeta
        @test PolyLog.li(n, 1) ≈ zeta
        @test PolyLog.li(n, BigFloat("1.0")) == (n > 0 ? PolyLog.zeta(n, BigFloat) : Inf)

        @test PolyLog.li(n, 1.0 + 0.0im) == zeta
        @test PolyLog.li(n, 1.0f0 + 0.0f0im) ≈ zeta
        @test PolyLog.li(n, ComplexF16(1.0 + 0.0im)) ≈ zeta
        @test PolyLog.li(n, 1//1 + 0//1im) ≈ zeta
        @test PolyLog.li(n, 1 + 0im) ≈ zeta
        @test PolyLog.li(n, BigFloat("1.0") + 0im) == (n > 0 ? PolyLog.zeta(n, BigFloat) : Inf)
    end

    # value close to boundary between series 1 and 2 in arXiv:2010.09860
    @test PolyLog.li(-2, -0.50001)               ≈ -0.074072592582716422 atol=1e-14
    @test PolyLog.reli(-2, -0.50001)             ≈ -0.074072592582716422 atol=1e-14
    @test PolyLog.li(-2, BigFloat("-0.50001"))   ≈ -0.074072592582716422 atol=1e-14
    @test PolyLog.reli(-2, BigFloat("-0.50001")) ≈ -0.074072592582716422 atol=1e-14

    # value sensitive to proper treatment of 0.0 vs -0.0 in imag(z)
    z = 1.5 + 0.0im
    @test PolyLog.li(10,  z) ≈ 1.5022603281703005298 - 2.56429642116111388671e-9im atol=1e-14 rtol=1e-14
    @test PolyLog.li(10, -z) ≈ -1.4978556954869267594 atol=1e-14

    # test value that causes overflow if squared
    @test PolyLog.li(7, 1e300 + 1im) ≈ -1.4886831990993457e16 + 4.74066248802866e14im rtol=2*eps(Float64)
    @test PolyLog.li(7, 1.0 + 1e300im) ≈ -1.489168315226607e16 + 2.3705150998401e14im rtol=2*eps(Float64)

    @test isnan(PolyLog.reli(10, NaN))
    @test isnan(PolyLog.reli(10, BigFloat(NaN)))
    @test isinf(PolyLog.reli(10, Inf))
    @test isinf(PolyLog.reli(10, BigFloat(Inf)))
    @test isnan(PolyLog.li(10, NaN))
    @test isnan(PolyLog.li(10, BigFloat(NaN)))
    @test isinf(PolyLog.li(10, Inf))
    @test isinf(PolyLog.li(10, BigFloat(Inf)))

    # limits x -> ±Inf: Li(n,x) is a rational function for n <= 0
    for x in (Inf, -Inf)
        for T in (Float16, Float32, Float64, BigFloat)
            @test PolyLog.reli(0, T(x)) == -1
            @test PolyLog.li(0, Complex{T}(x)) == -1
            for n in (-10, -2, -1)
                @test PolyLog.reli(n, T(x)) == 0
                @test PolyLog.li(n, Complex{T}(x)) == 0
            end
            for n in (1, 2, 7)
                @test PolyLog.reli(n, T(x)) == -Inf
            end
        end
        @test PolyLog.li(0, Complex(1.0, x)) == -1
        @test PolyLog.li(-3, Complex(1.0, x)) == 0
    end

    # pole at z = 1 for n <= 0
    for n in (-10, -1, 0)
        @test PolyLog.reli(n, 1.0) == Inf
        @test PolyLog.li(n, 1.0 + 0.0im) == Inf
        @test PolyLog.reli(n, 1) == Inf
    end
    @test PolyLog.reli(0, 1.0) == PolyLog.li0(1.0)
    @test PolyLog.li(0, 1.0 + 0.0im) == PolyLog.li0(1.0 + 0.0im)

    # large negative n: k^(-n) or n! overflow, although Li(n,x) is finite
    # (reference values from Taylor series in 8000-bit arithmetic)
    for (n, x, expected) in (
        (-200,  0.01,  3.841546398404259e241),
        (-172,  0.1,   4.634388172486383e248),
        ( -60, -0.6,  -1.405288037181215e51),
        (-200, -0.6,   1.1274730561403135e274),
        (-180, -0.7,   1.3065369696796597e239),
        (-175, -1.5,  -1.3775457741537068e230))
        @test PolyLog.reli(n, x) ≈ expected rtol=1e-13
        @test PolyLog.li(n, Complex(x)) ≈ expected rtol=1e-13
    end
    for (n, z, expected) in (
        (-200,  0.01 + 0.001im, -1.5963976304560764e241 - 4.2648756217304857e241im),
        (-200, -0.6 + 0.1im,     2.9231624419098927e278 - 8.319926328562425e277im),
        (-150, -0.6 + 1.0e-9im,  9.669687888829066e186 - 8.659472126280079e179im),
        (-150,  0.3 + 0.6im,    -1.0782448448955815e252 + 4.876544325072962e251im))
        @test PolyLog.li(n, z) ≈ expected rtol=1e-13
    end

    # n < 0: the tolerances are 8 eps max(1, c), where
    # c = |Li(n-1,z)/Li(n,z)| is the condition number of Li(n,z),
    # rounded up, so that tiny differences in the rounding of
    # elementary functions (e.g. between Julia versions) do not lead to
    # test failures
    rtol_cond(c) = 8*eps(Float64)*max(1, c)

    # n < 0 and z close to the negative real axis: the Taylor series
    # suffers from cancellations
    # (reference values from Taylor series in 4000-bit arithmetic)
    for (n, x, expected, c) in (
        ( -10, -0.495              , -12.421819403095398    ,   5),
        ( -10, -2.02               ,  12.42747511909132     ,   5),
        ( -30, -0.495              ,  -4.981076290919366e16 ,  14),
        ( -30, -2.02               ,   4.974367194027685e16 ,  14),
        (-100, -0.5                ,   6.055831688762091e105, 532),
        (-200, -0.04084238652674522,   9.183985146152863e243,  82))
        @test PolyLog.reli(n, x) ≈ expected rtol=rtol_cond(c)
        @test PolyLog.li(n, Complex(x)) ≈ expected rtol=rtol_cond(c)
    end
    for (n, z, expected, c) in (
        ( -30,  0.2im       ,  1.2932869905740687e21  - 2.9858021696300547e21im , 14),
        ( -50,  0.1 - 0.25im,  6.51354760662375e51    + 8.124848131767678e50im  , 29),
        (-100,  0.2im       , -2.3800286890772222e122 + 1.1255539112582097e122im, 45),
        (-100, -0.3 + 0.1im ,  1.2967095045329277e109 + 1.5592236336161946e108im, 34))
        @test PolyLog.li(n, z) ≈ expected rtol=rtol_cond(c)
    end

    # n < 0 and |z| >> 1: Li(n,z) = (-1)^(n+1) Li(n,1/z) avoids cancellations
    # (reference values from z A_m(z)/(1-z)^(m+1) with Eulerian polynomial A_m)
    for (n, z, expected, c) in (
        (  -1, 1e100*cis( 2.0), -4.161468365471423e-101 - 9.092974268256816e-101im, 1),
        (-200, 1e100*cis( 2.0),  4.161468365471423e-101 + 9.092974268256816e-101im, 1),
        ( -50, 1e300*cis(-2.9),  9.709581651495904e-301 - 2.392493292139824e-301im, 1))
        @test PolyLog.li(n, z) ≈ expected rtol=rtol_cond(c)
    end
    # n < 0 and -n > 170 close to the positive real axis: the series
    # around z = 1, where n! overflows and the prefactor
    # n!/(-ln(z))^(1-n) is built up incrementally
    # (reference values from z A_m(z)/(1-z)^(m+1) with Eulerian polynomial A_m)
    for (n, x, expected, c) in (
        (-200, 20.0 , -1.317607344099857e279,  68),
        (-180,  0.25,  4.237734659767532e303, 131))
        @test PolyLog.reli(n, x) ≈ expected rtol=rtol_cond(c)
        @test PolyLog.li(n, Complex(x)) ≈ expected rtol=rtol_cond(c)
    end
    @test PolyLog.li(-200, 20.0 + 1.0im) ≈ 1.1528231223120243e279 - 2.4412716075627007e278im rtol=rtol_cond(68)
    @test PolyLog.reli(-300, 0.5) == Inf # the prefactor overflows

    # Taylor series at 1/z with ~100 terms: the rounding errors of
    # z^k accumulate, condition number c = 58.8, rounded up
    @test PolyLog.li(-200, 28.318965987247225 - 9.968469726978498im) ≈
        -1.8249793781406372e267 - 3.4355814889299926e267im rtol=4*rtol_cond(59)

    # n < 0, BigFloat: sum over the poles with the Euler-Maclaurin
    # coefficients from the cached Bernoulli numbers
    # (reference values from z A_m(z)/(1-z)^(m+1) with Eulerian polynomial A_m)
    setprecision(BigFloat, 256) do
        z = big(3)/10 + big(4)/10*im
        @test PolyLog.li(-10, z) ≈ Complex(
            BigFloat("-508390.921725460587260449166176229749250601673143395968884297500635024630767796520725303"),
            BigFloat("-516320.285591607125669528960894014393918651383512836350968944052567958417931107836950849")) rtol=64*eps(BigFloat)
        z = big(9)/10*im
        @test PolyLog.li(-4, z) ≈ Complex(
            BigFloat("0.816797726626755092971682741742808057306366375723593763724435150733574672594173517764784653"),
            BigFloat("2.334220386881218508847269513625009490804012542758947956342330765385522929209976197696704662")) rtol=64*eps(BigFloat)
        @test PolyLog.reli(-10, -big(1)/2) ≈ BigFloat("-12.9867398262459990855052583447645176040237768632830361225422953818015546410608139003200731595793") rtol=64*eps(BigFloat)
    end

    # n < 0: overflow of Li(n,x) yields ±Inf instead of NaN or a truncated sum
    @test PolyLog.reli(-300, -0.04084238652674522) == Inf
    @test PolyLog.reli(-301, -0.04084238652674522) == -Inf
    @test PolyLog.reli(-300, 1/30) == Inf
    @test PolyLog.reli(-300, 30.0) == -Inf

    # n < 0, overflow of Li(n,z) for z near 1: ±Inf with the correct signs
    # (previously wrong signs or, for NaN partial sums, an endless loop)
    @test PolyLog.li(-160, 0.5*cis(0.01))  == Complex(-Inf,  Inf)
    @test PolyLog.li(-160, 0.5*cis(0.001)) == Complex( Inf,  Inf)
    @test PolyLog.li(-171, 1.1*cis(-0.2))  == Complex( Inf, -Inf)
    @test PolyLog.reli(-100 , 1.01) == -Inf
    @test PolyLog.reli(-160 , 1.5 ) == -Inf
    @test PolyLog.reli(-1000, 1.5 ) == -Inf
    @test PolyLog.reli(-200 , 0.95) ==  Inf

    # n < 0, overflow of the Taylor series for small or large |z|
    @test PolyLog.li(-200, 0.2*cis(0.05))  == Complex( Inf, -Inf)
    @test PolyLog.li(-200, 0.2*cis(0.2))   == Complex( Inf, -Inf)
    @test PolyLog.li(-250, 0.01*cis(0.2))  == Complex(-Inf, -Inf)
    @test PolyLog.li(-250, 50*cis(0.05))   == Complex( Inf, -Inf)

    # large n and large |z|: l^n and 1/n! overflow/underflow separately
    @test PolyLog.li(179, 1e43 + 0im) ≈ 1.0000000000008758e43 - 8.5917506741602987e30im rtol=1e-14
    @test PolyLog.li(179, 1e43 + 1e30im) ≈ 1.0000000000008758e43 + 9.5917506741617961e30im rtol=1e-14
    @test PolyLog.li(179, -1e43 + 0im) ≈ -9.9999999999885495e42 rtol=1e-14
    @test PolyLog.reli(179, -1e43) ≈ -9.9999999999885495e42 rtol=1e-14
    @test PolyLog.reli(179, 1e43) ≈ 1.0000000000008758e43 rtol=1e-14

    # unsigned n must not wrap around in n - j
    for TN in (UInt8, UInt16, UInt32, UInt64, UInt128)
        for n in (0, 1, 2, 5, 7)
            @test PolyLog.reli(TN(n), 0.9) == PolyLog.reli(n, 0.9)
            @test PolyLog.li(TN(n), 0.9 + 0.1im) == PolyLog.li(n, 0.9 + 0.1im)
        end
    end
    @test PolyLog.reli(UInt(5), 0.9) ≈ 0.92926719644600579 rtol=4*eps(Float64)
    @test PolyLog.li(UInt(7), 0.9 + 0.1im) ≈ 0.90661689546433118 + 0.10154052131822019im rtol=4*eps(Float64)
    @test PolyLog.reli(true, 0.5) == PolyLog.reli(1, 0.5)

    # test type stability
    for T in (Float16, Float32, Float64, BigFloat)
        for n in -10:10
            for x in (NaN, Inf, -2, -1, 0, 1, 2, 3)
                @test typeof(PolyLog.li(n, convert(Complex{T}, x))) == Complex{T}
                @test typeof(PolyLog.reli(n, convert(T, x))) == T
            end
        end
    end
end
