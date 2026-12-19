struct Ni
    n::Integer
    eps::Float64
end

@testset "li" begin
    nis = (
        Ni(   -100, 2e-13),
        Ni(    -10, 2e-14),
        Ni(     -9, 2e-14),
        Ni(     -8, 2e-14),
        Ni(     -7, 2e-14),
        Ni(     -6, 1e-14),
        Ni(     -5, 1e-14),
        Ni(     -4, 1e-14),
        Ni(     -3, 1e-14),
        Ni(     -2, 1e-14),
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
                # on the unit circle parts of the result that are zero
                # overflow, if z is rounded to Float32
                T == Float32 && n == -100 && continue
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
        ( -30, -0.495              ,  -4.981076290919366e16 ,  14),
        ( -30, -2.02               ,   4.974367194027685e16 ,  14),
        (-200, -0.04084238652674522,   9.183985146152863e243,  82))
        @test PolyLog.reli(n, x) ≈ expected rtol=rtol_cond(c)
        @test PolyLog.li(n, Complex(x)) ≈ expected rtol=rtol_cond(c)
    end
    for (n, z, expected, c) in (
        ( -30,  0.2im       ,  1.2932869905740687e21  - 2.9858021696300547e21im , 14),
        ( -50,  0.1 - 0.25im,  6.51354760662375e51    + 8.124848131767678e50im  , 29))
        @test PolyLog.li(n, z) ≈ expected rtol=rtol_cond(c)
    end

    # n < 0 and small |z|: both sides of the limits in li_series_small
    for (n, x, expected, c) in (
        (  -8, 0.1 , 22.160437957632134    ,  4),
        ( -20, 0.1 , 6.019981468157481e10  , 10),
        ( -20, 0.04, 5.300732656889899e7   ,  7),
        ( -50, 0.2 , 8.763735678878014e53  , 32),
        (-150, 0.2 , 3.540666808552989e231 , 94),
    )
        @test PolyLog.reli(n, x) ≈ expected rtol=rtol_cond(c)
        @test PolyLog.reli(n, inv(x)) ≈ (isodd(n) ? expected : -expected) rtol=rtol_cond(c)
    end
    # close to the real axis Im(Li(n,z)) must be precise, too
    for (n, z, expected, c) in (
        (-30, 0.1 + 1e-20im, 1.5666562847468002e21 + 2109.209556464197im    , 14),
        (-50, 0.1 + 1e-20im, 1.0234691319940928e46 + 2.2668836817590615e28im, 23),
        (-50, 0.2 + 1e-8im , 8.763735678867145e53  + 1.3885298593054579e48im, 32),
    )
        @test real(PolyLog.li(n, z)) ≈ real(expected) rtol=rtol_cond(c)
        @test imag(PolyLog.li(n, z)) ≈ imag(expected) rtol=rtol_cond(c)
    end

    # n < 0 and x < 0: Li(n,x) oscillates for large -n, so it is precise
    # only if the phase of the prefactor is precise
    for (n, x, expected, c) in (
        (  -5,    -0.8          , -0.22433346316900654   ,  1),
        ( -61,    -0.25         , -4.949518201913336e50  , 20),
        (-101,    -3.0          ,  9.946189771245033e106 ,  3),
        (-198, -12329.5793117369, -5.4045111292409615e171,  2),
        (-200,   -50.0          ,  1.5544150387442439e234,  1),
        (-200,    -0.02         , -1.5544150387442439e234,  1),
        (-300,    -1e6          ,  4.183340455279943e267 ,  2),
    )
        @test PolyLog.reli(n, x) ≈ expected rtol=4*eps(Float64)*c
    end
    # n < 0 and z close to the negative real axis
    # (reference values from z A_m(z)/(1-z)^(m+1) with Eulerian polynomial A_m)
    for (n, z, expected, c) in (
        (  -5,     -0.8           + 1e-10im, -0.22433346316900654   + 2.7891148782273097e-11im,  1),
        ( -30,     -2.0           + 0.5im  ,  4.8213407221799526e17 - 1.2648685180079853e17im , 11),
        ( -61,     -0.25          - 1e-10im, -4.949518201913336e50  - 3.84108410126969e42im   , 20),
        (-101,     -3.0           + 1e-3im ,  9.946679373096814e106 + 9.66086424845917e103im  ,  3),
        (-127,     -0.5           + 1e-5im , -5.91490049991093e148  - 1.3688341977403445e145im, 12),
        (-198, -12329.5793117369  + 1e-6im , -5.4045111292409615e171 - 5.376761697902558e161im,  2),
        (-200,    -50.0           - 0.1im  ,  1.559616387141489e234 + 2.781320818975631e231im ,  4),
        (-200,     -0.02          + 1e-5im , -1.5547400244634269e234 - 7.486107833705206e230im,  2),
    )
        @test PolyLog.li(n, z) ≈ expected rtol=4*eps(Float64)*c
        @test PolyLog.li(n, conj(z)) == conj(PolyLog.li(n, z))
    end
    # generic method for other floating point types
    @test PolyLog.li(-5, big(-0.8) + big(1e-10)*im) ≈ PolyLog.li(-5, -0.8 + 1e-10im) rtol=4*eps(Float64)

    # rounding error of pi
    @test PolyLog.pi_err(Float64) == Float64(big(pi) - Float64(pi))
    @test PolyLog.pi_err(BigFloat) == 0

    # prefactor m!/(-l)^(m+1) with l = L + i pi
    for m in (4, 50, 200, 1000, 3000), L in (-2.0, 0.1, 10.0)
        (p, dp, e) = PolyLog.pole_prefactor_precise(m, Complex(L, Float64(pi)), PolyLog.pi_err(Float64))
        expected = factorial(big(m))*inv(-Complex(BigFloat(L), BigFloat(pi)))^(m + 1)
        @test (Complex{BigFloat}(p) + dp)*BigFloat(2)^e ≈ expected rtol=4*eps(Float64)
    end
    # n! >> floatmax, see fac_scaled
    for m in (0, 10, 170, 171, 250, 1000)
        (f, e) = PolyLog.fac_scaled(m)
        @test ldexp(BigFloat(f), e) ≈ factorial(big(m)) rtol=4*eps(Float64)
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
    # no intermediate overflow or cancellation for -3 <= n <= -1
    for x in (-1e300, 1e300, -1e200), n in -3:-1
        @test PolyLog.reli(n, x) ≈ (isodd(n) ? 1 : -1)/x rtol=8*eps(Float64)
    end
    @test PolyLog.reli(-2, -2.03) ≈ big(-2.03)*(1 + big(-2.03))/(1 - big(-2.03))^3 rtol=8*eps(Float64)
    @test PolyLog.reli(-3, -0.51) ≈ big(-0.51)*(1 + 4*big(-0.51) + big(-0.51)^2)/(1 - big(-0.51))^4 rtol=16*eps(Float64)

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

    # real z outside of the branch cut: the sign of a zero imaginary part
    # is kept
    for (n, f) in ((0, PolyLog.li0), (1, PolyLog.li1), (2, PolyLog.li2),
                   (3, PolyLog.li3), (4, PolyLog.li4), (5, PolyLog.li5),
                   (6, PolyLog.li6))
        for T in (Float16, Float32, Float64, BigFloat)
            for x in (T(-3), T(-1), T(-0.5), -T(0), T(0), T(0.5), T(1)), y in (T(0), -T(0))
                z = Complex(x, y)
                for res in (f(z), PolyLog.li(n, z))
                    @test iszero(imag(res))
                    @test signbit(imag(res)) == signbit(y)
                    @test real(res) ≈ PolyLog.reli(n, x) rtol=4*eps(T)
                end
                @test !signbit(imag(f(x)))
            end
            # for n = 0 there is no branch cut
            if n == 0
                @test !signbit(imag(f(Complex(T(2),  T(0)))))
                @test  signbit(imag(f(Complex(T(2), -T(0)))))
            end
        end
    end

    # branch cut for n > 0 and real z > 1: the value below the cut is
    # returned, independent of the sign of the zero imaginary part
    for (n, f) in ((1, PolyLog.li1), (2, PolyLog.li2), (3, PolyLog.li3),
                   (4, PolyLog.li4), (5, PolyLog.li5), (6, PolyLog.li6),
                   (1, z -> PolyLog.li(1, z)), (2, z -> PolyLog.li(2, z)),
                   (5, z -> PolyLog.li(5, z)), (10, z -> PolyLog.li(10, z)))
        for T in (Float16, Float32, Float64, BigFloat), x in (T(2), T(10))
            below = f(Complex(x, T == BigFloat ? -T(1e-300) : -floatmin(T)))
            im_below = -big(pi)*log(big(x))^(n - 1)/factorial(n - 1)
            for z in (Complex(x, zero(T)), Complex(x, -zero(T)), x)
                @test f(z) ≈ below rtol=16*eps(T)
                @test imag(f(z)) ≈ im_below rtol=16*eps(T) atol=floatmin(T)
            end
        end
    end

    # test close to x = -1 and x = 1, where the Taylor series converges
    # slowly, with a working precision that may differ from the one of x
    for n in (3, 5, 10, 20, 30, 60), x in (-1 + big(1e-12), -1 - big(1e-12), 1 - big(1e-12), big(-0.95), big(0.95))
        expected = setprecision(() -> real(PolyLog.li(n, Complex(x, big(1e-200)))), BigFloat, 400)
        for prec in (128, 256)
            @test setprecision(() -> PolyLog.reli(n, x), BigFloat, prec) ≈ expected rtol=16*big(2.0)^(1 - prec)
        end
    end

    # Points close to the branch cut, the negative real axis, z = 1 and the
    # borders of the different approximations, where the real and imaginary
    # parts must be precise separately.  The points are exactly
    # representable, except for small imaginary parts.  Points close to a
    # zero of the real or imaginary part are not included.  The borders of
    # the approximations are enclosed by neighbouring points.
    setprecision(BigFloat, MAX_BINARY_DIGITS) do
        critical_data = read_with_order_from(joinpath(@__DIR__, "data", "LiCritical.txt"), BigFloat)
        tol(n) = n < -30 ? 512 : (n < 0 ? 256 : (n <= 10 ? 16 : 128))
        test_critical_data(critical_data, Float16 , n -> 2*eps(Float16)) # calculated with Float64
        test_critical_data(critical_data, Float32 , n -> 2*eps(Float32)) # calculated with Float64
        test_critical_data(critical_data, Float64 , n -> tol(n)*eps(Float64))
        test_critical_data(critical_data, BigFloat, n -> tol(n)*eps(BigFloat))
    end

    # tiny imaginary part close to the negative real axis and close to the
    # branch cut: Im(Li(n,x+iy)) = y Li(n-1,x)/x +- pi log(x)^(n-1)/(n-1)!
    for n in (-10, -7, -3, 3, 5, 7, 20), x in (-0.6, -1.0, -5.0), y in (1e-200, -1e-200)
        @test imag(PolyLog.li(n, Complex(x, y))) ≈ y*PolyLog.reli(n - 1, x)/x rtol=64*eps(Float64)
    end
    for n in (2, 3, 4, 5, 6, 7, 20), x in (1.25, 3.0, 20.0), s in (-1, 1)
        @test imag(PolyLog.li(n, Complex(x, s*1e-200))) ≈ s*pi*log(x)^(n - 1)/factorial(n - 1) rtol=64*eps(Float64)
    end

    # |z| = 1 up to rounding errors
    for n in -6:-1, t in 0.6:0.1:3.1
        @test PolyLog.li(n, cis(t)) ≈ ComplexF64(PolyLog.li(n, Complex{BigFloat}(cis(t)))) rtol=64*eps(Float64)
    end

    # precision for n < -6 and BigFloat on the negative real axis
    setprecision(BigFloat, 256) do
        for n in (-7, -10, -15), x in (-0.3, -1.1, -3.0)
            expected = setprecision(() -> PolyLog.reli(n, big(x)), BigFloat, 400)
            @test PolyLog.reli(n, big(x)) ≈ expected rtol=1e-70
        end
    end

    # r + dr = 2 pi - t
    for t in (1.6, 2.5, 3.1415, Float64(pi), big(2.5))
        (r, dr) = PolyLog.twopi_minus(t)
        @test typeof(r) == typeof(dr) == typeof(t)
        @test abs(big(r) + big(dr) - (2*big(pi) - t)) <= eps(typeof(t))^2 + 8*eps(BigFloat)
    end

    # -n must not overflow for small integer types
    @test PolyLog.reli(Int8(-128), -0.5) ≈ 6.8441712706018885e149 rtol=rtol_cond(156)
    @test PolyLog.reli(Int8(-128), 0.5) == PolyLog.reli(-128, 0.5)
    @test PolyLog.li(Int8(-128), -0.5 + 0.1im) == PolyLog.li(-128, -0.5 + 0.1im)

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
