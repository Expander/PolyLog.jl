@testset "li for n < 0" begin
    # n < 0: the tolerances are 8 eps max(1, c), where
    # c = |Li(n-1,z)/Li(n,z)| is the condition number of Li(n,z),
    # rounded up, so that tiny differences in the rounding of
    # elementary functions (e.g. between Julia versions) do not lead to
    # test failures
    rtol_cond(c) = 8*eps(Float64)*max(1, c)

    # value close to boundary between series 1 and 2 in arXiv:2010.09860
    @test PolyLog.li(-2, -0.50001)               ≈ -0.074072592582716422 atol=1e-14
    @test PolyLog.reli(-2, -0.50001)             ≈ -0.074072592582716422 atol=1e-14
    @test PolyLog.li(-2, BigFloat("-0.50001"))   ≈ -0.074072592582716422 atol=1e-14
    @test PolyLog.reli(-2, BigFloat("-0.50001")) ≈ -0.074072592582716422 atol=1e-14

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
    # for x > 0 all terms of the Taylor series are positive
    # (previously the sum over the poles with the wrong sign)
    @test PolyLog.reli(-2000, 1e-196) ==  Inf
    @test PolyLog.reli(-2000, 1e196)  == -Inf

    # n < 0, overflow close to |log(z)| = 0.512*2pi, where the series
    # around z = 1 is imprecise for large -n (previously wrong signs)
    @test PolyLog.reli(-1000, 24.93)            == -Inf
    @test PolyLog.reli(-1000, 1/24.93)          ==  Inf
    @test PolyLog.li(-1000, 24.93*cis(0.1))     == Complex(-Inf, -Inf)
    @test PolyLog.li(-1000, 24.93*cis(-0.1))    == Complex(-Inf,  Inf)
    @test PolyLog.li(-1000, cis(3.0)/24.93)     == Complex(-Inf, -Inf)

    # z extremely close to 1, where 1/log(z) overflows: the prefactor
    # (-n)!/(-log(z))^(1-n) overflows with the correct sign (previously
    # DomainError for Float64 and an endless loop or NaN for BigFloat)
    for (y, s) in ((nextfloat(0.0), 1), (-1e-310, -1), (floatmin(Float64), 1),
                   (nextfloat(big(0.0)), 1), (-nextfloat(big(0.0)), -1))
        z = Complex(one(y), y)
        @test real(PolyLog.li(-1, z))   == -Inf
        @test imag(PolyLog.li(-2, z))   == -s*Inf
        @test real(PolyLog.li(-3, z))   ==  Inf
        @test real(PolyLog.li(-7, z))   ==  Inf
        @test imag(PolyLog.li(-100, z)) ==  s*Inf
    end

    # huge -n: the run-time is O(log(-n)) (previously O(-n), which
    # does not terminate in practice for -n ~ 2^62), and -n, 1 - n etc.
    # do not overflow (previously DomainError for n = typemin(Int)).
    # All Float64 values overflow.  Li(-m,-1) = 0 for even m, otherwise
    # its sign is (-1)^((m+1)/2), and Re[Li(-m,i)] = 2^m Li(-m,-1).
    for n in (-10^8, -10^8 - 1, typemin(Int) + 1, typemin(Int), -Int128(2)^100, -big(2)^100 + 1)
        m = -n
        s = iseven(m) ? 0 : (iseven((m + 1) ÷ 2) ? 1 : -1)
        @test PolyLog.reli(n,  0.5) == Inf
        @test PolyLog.reli(n,  2.0) == (iseven(n) ? -Inf : Inf)
        @test PolyLog.reli(n, -1.0) == s*Inf || (s == 0 && PolyLog.reli(n, -1.0) == 0)
        if isodd(m)
            @test PolyLog.li(n, 1.0im) == Complex(s*Inf, 0)
        else
            @test real(PolyLog.li(n, 1.0im)) == 0
            @test imag(PolyLog.li(n, 1.0im)) == (iseven(m ÷ 2) ? Inf : -Inf)
        end
        @test all(isinf, reim(PolyLog.li(n, 0.5 + 0.5im)))
    end
    @test PolyLog.reli(typemin(Int), big(0.5)) == Inf
    # signs from mpmath, m! sum(k=-60:60, (2 pi i k - log(z))^(-m-1))
    for (n, z, expected) in ((-16385,    0.5 + 0.5im, Complex(-Inf, -Inf)),
                             (-16385,   -2.0 + 1.0im, Complex( Inf, -Inf)),
                             (-16385,  1e-300*(1+im), Complex( Inf, -Inf)),
                             (-16385,   -0.5 + 0.3im, Complex(-Inf,  Inf)),
                             (-10^8,     0.5 + 0.5im, Complex( Inf,  Inf)),
                             (-10^8,     0.1 + 0.9im, Complex(-Inf,  Inf)),
                             (-10^8,     3.0 - 0.01im, Complex(-Inf, -Inf)),
                             (-10^8 - 1, -2.0 + 1.0im, Complex( Inf, -Inf)),
                             (-10^8 - 1,  0.9 - 0.3im, Complex(-Inf,  Inf)))
        @test PolyLog.li(n, z) == expected
    end
    # close to the positive real axis (signs from mpmath as well)
    for (n, z, expected) in ((-16385, 1e-300 + 1e-310im, Complex( Inf,  Inf)),
                             (-16385,  1e300 + 1e282im,  Complex( Inf, -Inf)),
                             (-16386,  1e300 - 1e283im,  Complex(-Inf, -Inf)),
                             (-10^8, 1.0000001 + 1e-20im, Complex(-Inf,  Inf)))
        @test PolyLog.li(n, z) == expected
    end
    for (n, x, expected) in ((-16385,     -0.3,  Inf), (-16385,    -0.999, -Inf),
                             (-10^8,      -0.3, -Inf), (-10^8,     -84.5,   Inf),
                             (-10^8 - 1,  -2.0, -Inf), (-10^8 - 1, -0.999,  Inf))
        @test PolyLog.reli(n, x) == expected
    end
    # BigFloat: other poles are negligible, Li(-m,z) = m!/(-log(z))^(m+1)
    setprecision(BigFloat, 256) do
        for (m, z) in ((2^20, Complex(big"0.5", big"0.1")), (2^40, Complex(big"0.9", big"-0.3")),
                       (2^56, Complex(big(1), big(2.0)^-100)), (2^57, Complex(exp(-big(10)^8), big(0))))
            expected = setprecision(BigFloat, 456) do
                exp(PolyLog.mpfr_lngamma(BigFloat(m) + 1) - (m + 1)*log(-log(Complex{BigFloat}(z))))
            end
            @test PolyLog.li(-m, z) ≈ expected rtol=2*eps(BigFloat)
        end
        @test PolyLog.reli(-2^57, exp(-big(10)^8)) ≈ real(PolyLog.li(-2^57, Complex(exp(-big(10)^8)))) rtol=2*eps(BigFloat)
        @test all(isinf, reim(PolyLog.li(-2^60, Complex(big"0.5", big"0.1"))))
    end

    # BigFloat, |z|^2 is not representable (previously 0 from 1/z = 0)
    ex = 3*(exponent(prevfloat(big(Inf)))÷4) # platform dependent
    zb = Complex(ldexp(big(1.0), ex), big(1))
    @test real(PolyLog.li( -3, zb)) ≈  ldexp(big(1.0), -ex) rtol=eps(BigFloat)
    @test real(PolyLog.li(-20, zb)) ≈ -ldexp(big(1.0), -ex) rtol=eps(BigFloat)

    # BigFloat, -6 <= n <= -1: the rational functions and the series
    # around z = 1 are calculated with guard bits (previously errors of up
    # to 134 ulps from cancellations)
    setprecision(BigFloat, 256) do
        for (n, z) in ((-5, -1.0999994277954102 + 0.0010999997612088919im), (-5, -1.0804600546146463 - 0.024290557339052034im),
                       (-4, -49.066231104957836 - 12.746467123490588im), (-3, -1.0804600546146463 - 0.024290557339052034im),
                       (-1, -1.037109375 + 0.164306640625im), (-6, -2.0 + 0.5im), (-6, 0.9 + 0.1im), (-2, 1.3 + 0.2im))
            zb = Complex{BigFloat}(z)
            @test PolyLog.li(n, zb) ≈ setprecision(() -> PolyLog.li(n, zb), BigFloat, 400) rtol=2*eps(BigFloat)
        end
        for n in -3:-1, x in (-0.9575941562652588, -0.9990000128746033, -1.0965674309531785, 0.3)
            @test PolyLog.reli(n, big(x)) ≈ setprecision(() -> PolyLog.reli(n, big(x)), BigFloat, 400) rtol=2*eps(BigFloat)
        end
    end

    # -6 <= n <= -1: rational function in t = (1 + z)/(1 - z) without
    # cancellations for z ~ -1 (previously errors of up to 10^9 ulps for
    # even n, where Li(n,-1) = 0, and 15 ulps for odd n)
    @test real(PolyLog.li(-2, -1.0 + 1.0e-5im))                                ≈  6.250000000312501e-12  rtol=2*eps(Float64)
    @test imag(PolyLog.li(-2, -1.0 + 1.0e-5im))                                ≈ -1.25e-6                rtol=2*eps(Float64)
    @test real(PolyLog.li(-3, -0.999999 + 9.999990061689908e-9im))             ≈  0.12499999999987502    rtol=2*eps(Float64)
    @test real(PolyLog.li(-4, -1.0 + 1.0e-5im))                                ≈ -1.2500000002031252e-11 rtol=2*eps(Float64)
    @test imag(PolyLog.li(-4, -1.0 + 1.0e-5im))                                ≈  2.5000000000937502e-6  rtol=2*eps(Float64)
    @test real(PolyLog.li(-5, -1.0009765625 + 0.0007071495056152344im))        ≈ -0.24999975873437183    rtol=2*eps(Float64)
    @test real(PolyLog.li(-6, -1.0000007071067811 + 7.071067811865476e-7im))   ≈  7.513009549493489e-7   rtol=2*eps(Float64)
    @test imag(PolyLog.li(-6, -1.0000007071067811 + 7.071067811865476e-7im))   ≈ -7.513004237600439e-7   rtol=2*eps(Float64)
    @test real(PolyLog.li(-6, -99.99994659423828 + 0.09999998658895493im))     ≈  0.004289561797056526   rtol=2*eps(Float64)
    @test PolyLog.reli(-3, -0.999)                                             ≈  0.12499987487492967    rtol=2*eps(Float64)
    @test PolyLog.reli(-3, -1.0965674309531785)                                ≈  0.12394093620473098    rtol=4*eps(Float64)

    # |z| = 1 up to rounding errors
    for n in -6:-1, t in 0.6:0.1:3.1
        @test PolyLog.li(n, cis(t)) ≈ ComplexF64(PolyLog.li(n, Complex{BigFloat}(cis(t)))) rtol=64*eps(Float64)
    end

    # precision for n < -6 and BigFloat, calculated with guard bits,
    # because the rounding errors of log(z) are amplified by up to 1 - n
    setprecision(BigFloat, 256) do
        for n in (-7, -10, -15, -30, -100, -1000), x in (-0.004, -0.3, -0.95, -1.1, -3.0, -84.5, -280.9)
            expected = setprecision(() -> PolyLog.reli(n, big(x)), BigFloat, 400)
            @test PolyLog.reli(n, big(x)) ≈ expected rtol=2*eps(BigFloat)
        end
        for n in (-7, -10, -30, -100, -1000), z in (-0.95 + 0.05im, -1.05 - 0.01im, -0.5 + 0.1im, -3.0 + 0.2im, 0.3 + 0.4im)
            zb = Complex{BigFloat}(z)
            expected = setprecision(() -> PolyLog.li(n, zb), BigFloat, 400)
            res = PolyLog.li(n, zb)
            @test real(res) ≈ real(expected) rtol=2*eps(BigFloat)
            @test imag(res) ≈ imag(expected) rtol=2*eps(BigFloat)
        end
        # z close to the positive real axis, where the imaginary parts of
        # the side sums of li_series_pole cancel, which is used for -n > 200
        for n in (-300, -1000, -5000), z in (1e10 + 1e-30im, 1e10 - 1e-100im, 1e-20 + 1e-100im, 1e-20 - 1e-30im,
                                             0.3 + 1e-30im, 1.0000000001 + 1e-15im, 0.999999 - 1e-15im)
            zb = Complex{BigFloat}(z)
            expected = setprecision(() -> PolyLog.li(n, zb), BigFloat, 400)
            res = PolyLog.li(n, zb)
            @test real(res) ≈ real(expected) rtol=2*eps(BigFloat)
            @test imag(res) ≈ imag(expected) rtol=2*eps(BigFloat)
        end
    end

    # Float64: a component of log(z) is subnormal or underflows, which
    # determines the other component of Li(n,z), e.g. Im(log(z)) ~ y/x or
    # Re(log(z)) ~ y^2/2 for z = 1 + iy.  The references are calculated
    # with 3000 bits.
    for (n, z, expected) in ((   -1, 1.0 + 1e-160im , Complex(-Inf, -1.0e160      )),
                             (   -1, 1.0 + 1e-200im , Complex(-Inf, -1.0e200      )),
                             (   -3, 1.0 + 1e-300im , Complex( Inf,  Inf          )),
                             (   -6, 0.5 + 5e-324im , Complex( 9366.0, 9.34634e-319 )),
                             (   -7, 0.5 - 5e-324im , Complex( 94586.0, -1.0787133e-317)),
                             (   -7, 2.0 + 5e-324im , Complex( 94586.0, -2.696783e-318)),
                             (-1000, 1.0 + 1e-200im , Complex(-Inf,  Inf          )),
                             (-1000, 1e-300 - 1.0im , Complex(-Inf, -Inf          )),
                             (-1000, 2.0 + 5e-324im , Complex(-Inf,  Inf          )),
                             (-10^8, 1.0 - 1e-310im , Complex(-Inf, -Inf          )),
                             (-10^8, 2.0 + 5e-324im , Complex(-Inf,  Inf          )),
                             (-10^8, 1e300 + 1e-150im, Complex(-Inf, Inf          )))
        res = PolyLog.li(n, z)
        @test real(res) ≈ real(expected) rtol=4*eps(Float64)
        @test imag(res) ≈ imag(expected) rtol=4*eps(Float64)
    end
    # BigFloat: Re(Li(n,z)) depends on log(|z|), which is lost in the
    # rounded |z| = 1 (previously Re = 0)
    setprecision(BigFloat, 256) do
        for n in (-30, -1000), y in (1e-160, -1e-100)
            z = Complex(big(-1.0), big(y))
            expected = setprecision(() -> PolyLog.li(n, z), BigFloat, 1200)
            res = PolyLog.li(n, z)
            @test real(res) ≈ real(expected) rtol=2*eps(BigFloat)
            @test imag(res) ≈ imag(expected) rtol=2*eps(BigFloat)
        end
    end

    @testset "internal functions" begin
        # one component of log(z) is subnormal or zero for Float64
        @test  PolyLog.is_log_tiny(1e300 + 1e-10im)
        @test  PolyLog.is_log_tiny(0.5 + 1e-308im)
        @test !PolyLog.is_log_tiny(0.5 + 1e-307im)
        @test !PolyLog.is_log_tiny(-0.5 + 1e-308im)
        @test  PolyLog.is_log_tiny(-1.0 + 1e-160im)
        @test !PolyLog.is_log_tiny(-1.0 + 1e-150im)
        @test  PolyLog.is_log_tiny(1e-200 - 1.0im)
        @test !PolyLog.is_log_tiny(0.0 + 1.0im)
        @test !PolyLog.is_log_tiny(Complex{BigFloat}(1.0, 1e-200))

        # rounding error of pi
        @test PolyLog.pi_err(Float64) == Float64(big(pi) - Float64(pi))
        @test PolyLog.pi_err(BigFloat) == 0

        # prefactor m!/(-l)^(m+1) with l = L + i pi
        for m in (4, 50, 200, 1000, 3000), L in (-2.0, 0.1, 10.0)
            (p, dp, e) = PolyLog.pole_prefactor_precise(m, Complex(L, Float64(pi)), PolyLog.pi_err(Float64))
            expected = factorial(big(m))*inv(-Complex(BigFloat(L), BigFloat(pi)))^(m + 1)
            @test (Complex{BigFloat}(p) + dp)*BigFloat(2)^e ≈ expected rtol=4*eps(Float64)
        end
        # huge m: prefactor with the exponent in a wide integer type
        for m in (2^14 + 1, 10^8), w0 in (0.5 + 0.5im, 1e-300 - 2e-300im)
            (p, e) = PolyLog.pole_prefactor(m, w0)
            expected = setprecision(BigFloat, 600) do
                exp(PolyLog.mpfr_lngamma(BigFloat(m) + 1) - (m + 1)*log(Complex{BigFloat}(w0)))
            end
            @test e isa Int128
            @test setprecision(() -> PolyLog.ldexp_complex(Complex{BigFloat}(p), e), BigFloat, 600) ≈ expected rtol=1e-6
        end

        # huge exponents are passed to ldexp as Clong (32 bits on
        # Windows), otherwise ldexp(0, e) = 0*exp2(e) = NaN for BigFloat
        for e in (5, -Int128(2)^100, big(2)^100)
            @test PolyLog.sat_exp(e) isa Clong
        end
        @test PolyLog.ldexp_complex(Complex(big(0.0), big(1.0)), big(2)^100) |> isequal(Complex(big(0.0), big(Inf)))
        @test PolyLog.ldexp_complex(Complex(big(Inf), big(1.0)), -big(2)^100) |> isequal(Complex(big(Inf), big(0.0)))

        # r + dr = 2 pi - t
        for t in (1.6, 2.5, 3.1415, Float64(pi), big(2.5))
            (r, dr) = PolyLog.twopi_minus(t)
            @test typeof(r) == typeof(dr) == typeof(t)
            @test abs(big(r) + big(dr) - (2*big(pi) - t)) <= eps(typeof(t))^2 + 8*eps(BigFloat)
        end
    end
end
