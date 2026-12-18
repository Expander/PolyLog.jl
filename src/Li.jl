const ComplexOrReal{T} = Union{T,Complex{T}}

"""
    reli(n::Integer, x::Real)

Returns the real n-th order polylogarithm
``\\Re[\\operatorname{Li}_n(x)]`` of a real number ``x`` of type
`Real` for all integers ``n``.

The implementation for ``n < 0`` is an adaptation of
[[arxiv:2010.09860](https://arxiv.org/abs/2010.09860)] and
[[D.C. Wood, The Computation of Polylogarithms, Technical Report 15-92,
University of Kent (1992)](https://www.cs.kent.ac.uk/pubs/1992/110/)].

For ``n \\le 0`` the function has a pole at ``x = 1``, where `Inf` is
returned.

Author: Alexander Voigt

License: MIT

# Example
```jldoctest; setup = :(using PolyLog)
julia> reli(10, 1.0)
1.0009945751278182

julia> reli(10, BigFloat("1.0"))
1.000994575127818085337145958900319017006019531564477517257788994636291465151908
```
"""
reli(n::Integer, x::Real) = _reli(signed_n(n), float(x))

_reli(n::Integer, x::Float16) = oftype(x, _reli(n, Float32(x)))

_reli(n::Integer, x::Float32) = oftype(x, _reli(n, Float64(x)))

function _reli(n::Integer, x::Real)
    isnan(x) && return oftype(x, NaN)
    isinf(x) && return reli_inf(n, x)
    iszero(x) && return x
    x == one(x) && return n <= 0 ? oftype(x, Inf) : zeta(n, typeof(x))
    x == -one(x) && return neg_eta(n, typeof(x))

    if n < 0
        if x < zero(x)
            l = Complex(log(-x), convert(typeof(x), pi))
            use_series_pole(n, l) && return real(li_series_pole(n, l))
        end
        # arXiv:2010.09860
        l2 = ln_sqr(x)
        if (2*pi)^2*x*x < l2
            s = li_series_taylor(n, x)
            # for x < 0 the terms alternate in sign, so the sign of
            # an overflowing partial sum may be wrong
            isfinite(s) || x > zero(x) ? s : real(li_series_pole(n, l))
        elseif l2 < (512/1000*2*pi)^2
            real(li_series_unity_neg(n, Complex(x)))
        else
            oddsgn(n, typeof(x))*li_series_taylor(n, inv(x))
        end
    elseif n == 0
        li0(x)
    elseif n == 1
        reli1(x)
    elseif n == 2
        reli2(x)
    elseif issimplefloat(x) && n == 3
        reli3(x)
    elseif issimplefloat(x) && n == 4
        reli4(x)
    else # n > 4, or n = 3, 4 for types other than Float16, Float32, Float64
        # transform x to [-1,1]
        (x, rest, sgn) = if x < -one(x)
            (inv(x), reli_rem(n, x), oddsgn(n, typeof(x)))
        elseif x < one(x)
            (x, zero(x), one(x))
        else # x > one(x)
            (inv(x), real(li_rem(n, Complex(x))), oddsgn(n, typeof(x)))
        end

        li = if n < 20 && x > 3/4
            li_series_unity_pos(n, x)
        else
            li_series_taylor(n, x)
        end

        rest + sgn*li
    end
end

"""
    li(n::Integer, z::Complex)

Returns the complex n-th order polylogarithm
``\\operatorname{Li}_n(z)`` of a complex number ``z`` of type
`Complex` for all integers ``n``.

The implementation for ``n < 0`` is an adaptation of
[[arxiv:2010.09860](https://arxiv.org/abs/2010.09860)] and
[[D.C. Wood, The Computation of Polylogarithms, Technical Report 15-92,
University of Kent (1992)](https://www.cs.kent.ac.uk/pubs/1992/110/)].

For ``n \\le 0`` the function has a pole at ``z = 1``, where `Inf` is
returned.

If only real arguments ``z\\in\\mathbb{R}`` are considered and one is
interested only in the real part of the polylogarithm,
``\\Re[\\operatorname{Li}_n(z)]``, refer to the function
[`reli`](@ref), which may be a faster alternative.

See also [`reli`](@ref).

Author: Alexander Voigt

License: MIT

# Example
```jldoctest; setup = :(using PolyLog)
julia> li(10, 1.0 + 1.0im)
0.9999619510320734 + 1.0019864330842578im

julia> li(10, BigFloat("1.0") + 1im)
0.9999619510320737590142881353792522311832737465811100255090656306086896548837863 + 1.001986433084258078428884002632749111102285607210811280673320176236792560588471im
```
"""
li(n::Integer, z::Complex) = _li(signed_n(n), float(z))

li(n::Integer, z::Real) = li(n, Complex(z))

_li(n::Integer, z::ComplexF16) = oftype(z, _li(n, ComplexF32(z)))

_li(n::Integer, z::ComplexF32) = oftype(z, _li(n, ComplexF64(z)))

function _li(n::Integer, z::Complex{T})::Complex{T} where T
    isnan(z) && return oftype(z, NaN)
    isinf(z) && return Complex(reli_inf(n, real(z)), zero(T))

    if iszero(imag(z))
        if real(z) <= one(typeof(real(z))) || n <= 0
            return Complex(reli(n, real(z)), imag(z))
        else
            return Complex(reli(n, real(z)), -convert(T, pi)*pow_inv_fac(log(real(z)), n - 1, T))
        end
    end

    if n < 0
        l = clog(z)
        use_series_pole(n, l) && return li_series_pole(n, l)
        l2 = abs2(l)
        if 4*convert(T, pi)^2*abs2(z) < l2
            s = li_series_taylor(n, z)
            # the signs of an overflowing partial sum may be wrong,
            # li_series_pole returns +-Inf with the correct signs
            isfinite(s) ? s : li_series_pole(n, l)
        elseif l2 < (512/1000*2*convert(T, pi))^2
            li_series_unity_neg(n, z)
        else
            # |z| > 1: Li(n,z) = (-1)^(n+1) Li(n,1/z) holds exactly
            # for n < 0
            oddsgn(n, T)*_li(n, inv(z))
        end
    elseif n == 0
        li0(z)
    elseif n == 1
        li1(z)
    elseif n == 2
        li2(z)
    elseif issimplefloat(T) && n == 3
        li3(z)
    elseif issimplefloat(T) && n == 4
        li4(z)
    elseif issimplefloat(T) && n == 5
        li5(z)
    elseif issimplefloat(T) && n == 6
        li6(z)
    elseif abs2(z) <= (3/4)^2
        li_series_taylor(n, z)
    elseif abs2(z) >= (7/5)^2
        oddsgn(n, typeof(real(z)))*li_series_taylor(n, inv(z)) + li_rem(n, z)
    else
        li_series_unity_pos(n, z)
    end
end

# returns -(-1)^n of type T
function oddsgn(n, ::Type{T})::T where T
    isodd(n) ? one(T) : -one(T)
end

# converts an unsigned order n to a signed integer type, such that
# expressions like n - j do not wrap around
signed_n(n::Integer) = n
signed_n(n::Unsigned) = n <= typemax(Int) ? Int(n) : BigInt(n)
signed_n(n::Bool) = Int(n)

# returns lim_{x -> ±Inf} Re[Li(n,x)]
reli_inf(n::Integer, x::Real) = n == 0 ? -one(x) : (n < 0 ? zero(x) : oftype(x, -Inf))

# returns r.h.s. of inversion formula for complex z:
#
# Li(n,-z) + (-1)^n Li(n,-1/z)
#    = -log(n,z)^n/n! + 2 sum(r=1:(n÷2), log(z)^(n-2r)/(n-2r)! Li(2r,-1))
li_rem(n::Integer, z::Complex{T}) where T = inv_rem(n, clog(-z), T)

# returns r.h.s. of inversion formula for real x < -1:
#
# Li(n,-x) + (-1)^n Li(n,-1/x)
#    = -log(n,x)^n/n! + 2 sum(r=1:(n÷2), log(x)^(n-2r)/(n-2r)! Li(2r,-1))
reli_rem(n::Integer, x::Real) = inv_rem(n, log(-x), typeof(x))

# returns r.h.s. of inversion formula, given l = log(-z):
#
# -l^n/n! + 2 sum(j=n-2,n-4,...,≥0, l^j/j! Li(n-j,-1))
#
# The powers l^j/j! are accumulated incrementally, such that no
# intermediate l^j or j! overflows.
function inv_rem(n::Integer, l::ComplexOrReal{T}, ::Type{T}) where T
    l2 = l*l
    (j0, q) = iseven(n) ? (0, one(l)) : (1, l) # q collects l^j/j!
    sum = zero(l)

    for j in j0:2:(n - 2)
        old_sum = sum
        sum += neg_eta(n - j, T)*q
        # for j > |l| the terms decrease monotonically
        j > abs(l) && sum == old_sum && return 2*sum
        q *= l2/(T(j + 1)*T(j + 2))
    end

    2*sum - q
end

# returns Li(n,z) using the series expansion of Li(n,z) for n > 0 and
# z ~ 1:
#
# Li(n,z) = sum(j=0:Inf, zeta(n-j) log(z)^j/j!)
#
# where
#
# zeta(1) = -log(-log(z)) + harmonic(n - 1)
#
# harmonic(n) = sum(k=1:n, 1/k)
function li_series_unity_pos(n::Integer, z::ComplexOrReal{T}) where T
    l = clog(z)
    sum = zeta(n, T)
    p = one(z) # collects l^j/j!

    for j in 1:(n - 2)
        p *= l/j
        old_sum = sum;
        sum += zeta(n - j, T)*p
        sum == old_sum && break
    end

    p *= l/(n - 1)
    sum += (harmonic(n - 1, T) - clog(-l))*p

    p *= l/n
    sum += zeta(0, T)*p

    p *= l/(n + 1)
    sum += zeta(-1, T)*p

    l2 = l*l

    for j in (n + 3):2:max_n(typeof(n))
        p *= l2/((j - 1)*j)
        old_sum = sum
        sum += zeta(n - j, T)*p
        sum == old_sum && break
    end

    sum
end

# returns Li(n,z) using the series expansion of Li(n,z) for n < 0 and
# z ~ 1
#
# Li(n,z) = gamma(1-n) (-ln(z))^(n-1)
#           + sum(k=0:Inf, zeta(n-k) ln(z)^k/k!)
function li_series_unity_neg(n::Integer, z::Complex{T})::Complex{T} where T
    l = clog(z)
    l2 = l*l
    sum = fac(-n, T)*(-l)^(n - 1)

    if iseven(n)
        kmin = 1
        lk = l
    else
        kmin = 2
        lk = l2
        sum += zeta(n, T)
    end

    old_term = zero(z)

    for k in kmin:2:max_n(typeof(n))
        term = zeta(n - k, T)*inv_fac(k, T)*lk
        !isfinite(term) && break
        sum_old = sum
        sum += term
        # For large |n| the first terms may be negligible compared to
        # the prefactor, but grow later.  Stop only once the terms
        # decrease.
        sum == sum_old && abs(term) < abs(old_term) && break
        old_term = term
        lk *= l2
    end

    sum
end

# Method of li_series_unity_neg for Float16, Float32 and Float64,
# where n! and zeta(n - k) overflow for large |n|.  The prefactor
# gamma(1-n) (-ln(z))^(n-1) and the series coefficients are therefore
# built up incrementally, and the whole sum is scaled by 2^(-e), where
# 2^e is the order of magnitude of the prefactor.  Thus, if Li(n,z)
# overflows, each of its parts is +-Inf with the correct sign.  The
# series coefficients are expressed via the functional equation
#
# zeta(-s) = 2 (-1)^((s+1)/2) s!/(2pi)^(s+1) zeta(s+1)   (s odd)
function li_series_unity_neg(n::Integer, z::Complex{T})::Complex{T} where {T<:SimpleFloat}
    m = -n # m > 0
    l = clog(z)
    l2 = l*l

    # prefactor m!/(-l)^(m+1) = 2^e sum
    (sum, e) = pole_prefactor(m, inv(-l))

    if iseven(n)
        kmin = 1
    else
        kmin = 2
        sum += ldexp_zeta_neg(m, e, T)
    end

    # c = 2^(-e) s!/(k! (2pi)^(s+1)) l^k with s = k + m odd
    s = kmin + m
    (cs, es) = fac_twopi(s, T)
    c = ldexp_nz(cs, es - e)*(kmin == 1 ? l : l2/2)
    sgn = iseven((s + 1)÷2) ? one(T) : -one(T)
    twopi = 2*convert(T, pi)
    l2twopi2 = l2/(twopi*twopi)

    for k in kmin:2:max_n(typeof(n))
        term = 2*sgn*zeta(s + 1, T)*c
        !isfinite(term) && break
        sum_old = sum
        sum += term
        !isfinite(sum) && break
        ratio = T(s + 1)*T(s + 2)/(T(k + 1)*T(k + 2))*l2twopi2
        # For large |n| the first terms may be negligible compared to
        # the prefactor, but grow later.  Stop only once the terms
        # decrease.
        sum == sum_old && abs(ratio) < 1 && break
        c *= ratio
        s += 2
        sgn = -sgn
    end

    ldexp_complex(sum, e)
end

# returns (c, e) with 2^e c = s!/(2pi)^(s+1), avoiding an overflow
function fac_twopi(s::Integer, ::Type{T}) where T
    twopi = 2*convert(T, pi)
    f = fac(s, T)
    p = twopi^(s + 1)
    isfinite(f) && isfinite(p) && return (f/p, 0)
    cmax = sqrt(sqrt(floatmax(T)))
    c = inv(twopi)
    e = 0
    for j in 1:s
        c *= T(j)/twopi
        if c > cmax
            ec = exponent(c)
            c = ldexp(c, -ec)
            e += ec
        end
    end
    (c, e)
end

# returns 2^(-e) zeta(-m) for odd m > 0, avoiding an overflow
function ldexp_zeta_neg(m::Integer, e::Integer, ::Type{T}) where T
    z = zeta(-m, T)
    isfinite(z) && return ldexp_nz(z, -e)
    (c, ec) = fac_twopi(m, T)
    sgn = iseven((m + 1)÷2) ? one(T) : -one(T)
    2*sgn*zeta(m + 1, T)*ldexp_nz(c, ec - e)
end

# returns 2^e x, faster than ldexp(x, e) for e = 0
ldexp_nz(x::Real, e::Integer) = iszero(e) ? x : ldexp(x, e)

# returns true if Li(n,z) for n < 0 should be calculated using
# li_series_pole, given l = ln(z).  This is the case if the Taylor
# series and the series around z = 1 suffer from cancellations: the
# terms of the Taylor series sum up to approximately
# (-n)!/|ln(|z|)|^(1-n), while |Li(n,z)| is approximately
# (-n)!/|ln(z)|^(1-n), so the Taylor series loses approximately
# log10(E) digits with
#
# E = (1 + arg(z)^2/ln(|z|)^2)^((1-n)/2)
#
# For -n < 4 the loss of precision is small for all z.
function use_series_pole(n::Integer, l::Complex{T})::Bool where T
    m = -n
    m < 4 && return false
    L = real(l)
    iszero(L) && return true
    (m + 1)/2*log1p((imag(l)/L)^2) > log(convert(T, 16))
end

# returns Li(n,z) for n < 0, given l = ln(z), from the sum over the
# residues of the contour integral representation of Li(n,z), see
# Eq. (13.1) in [D.C. Wood, The Computation of Polylogarithms,
# Technical Report 15-92, University of Kent, 1992]:
#
# Li(n,z) = (-n)! sum(k=-Inf:Inf, (2 pi i k - ln(z))^(n-1))
#         = P [1 + S(v) + S(-v)]
#
# with P = (-n)!/(-ln(z))^(1-n), v = 2 pi i/(-ln(z)) and
# S(v) = sum(k=1:Inf, (1 + k v)^(n-1)), see pole_side_sum.
function li_series_pole(n::Integer, l::Complex{T})::Complex{T} where T
    m = -n # m > 0
    winv = inv(-l)
    (Ps, e) = pole_prefactor(m, winv)
    v = Complex(zero(T), 2*convert(T, pi))*winv
    sum = 1 + pole_side_sum(v, m + 1) + pole_side_sum(-v, m + 1)
    ldexp_complex(Ps*sum, e)
end

# returns S(v) = sum(k=1:Inf, (1 + k v)^(-s)) for s > 1, where
# |1 + k v| increases with k.  The terms with k < N are summed
# explicitly until the remainder is negligible compared to 1.
# Otherwise the terms with k >= N are summed with the Euler-Maclaurin
# formula, see Eq. (13.2) in Wood (1992), where the Bernoulli numbers
# are expressed as B(2j)/(2j)! = (-1)^(j+1) 2 zeta(2j)/(2 pi)^(2j):
#
# sum(k=N:Inf, g(k)) = integral(N:Inf, g) + g(N)/2
#                      - sum(j=1:Inf, B(2j)/(2j)! g^(2j-1)(N))
#
# with g(t) = (1 + t v)^(-s), g^(r)(t) = (-1)^r (s)_r v^r g(t)/(1 + t v)^r
# and (s)_r the rising factorial.  For |v| <~ 1 the Euler-Maclaurin
# remainder is of order exp(-2 pi N).
function pole_side_sum(v::Complex{T}, s::Integer) where T
    twopi = 2*convert(T, pi)
    tol2 = (eps(T)/8)^2
    N = ceil(Int, -log(eps(T))/twopi) + 1
    # remainder estimate sum(j>k, |g(j)|) <~ |g(k)| (k + 1/|v|)/(s - 1),
    # using |g(t)| ~ (|v| (t + 1/|v|))^(-s)
    c0 = inv(abs(v))

    sum = zero(Complex{T})
    for k in 1:(N - 1)
        t = fast_inv(1 + k*v)^s
        sum += t
        abs2(t)*((k + c0)/(s - 1))^2 < tol2 && return sum
    end

    u = 1 + N*v
    uinv = fast_inv(u)
    g = uinv^s
    vu = v*uinv
    vu2 = vu*vu/(twopi*twopi)
    tail = u*g/((s - 1)*v) + g/2
    d = T(s)*vu*g/(twopi*twopi) # (s)_(2j-1) (v/u)^(2j-1) g/(2 pi)^(2j)
    twopi2j = one(T) # (2 pi)^(2j)
    for j in 1:max_n(Int)
        # zeta(2j) is tabulated for simple floats, otherwise it is
        # obtained from 2 zeta(2j) = |B(2j)|/(2j)! (2 pi)^(2j), using
        # the cached exact ratios B(2j)/(2j)!
        z2 = if issimplefloat(T)
            2*zeta(2*j, T)
        else
            twopi2j *= twopi*twopi
            r = abs(bernoulli_ratio(j))
            T(numerator(r))/T(denominator(r))*twopi2j
        end
        term = z2*d
        tail += isodd(j) ? term : -term
        abs2(term) < tol2 && break
        d_next = d*T(s + 2*j - 1)*T(s + 2*j)*vu2
        abs2(d_next) >= abs2(d) && break # asymptotic series diverges
        d = d_next
    end

    sum + tail
end

# returns 1/w, faster than inv(w), which avoids intermediate
# overflow and underflow also when |w|^2 is not representable
function fast_inv(w::Complex{T}) where T
    d = abs2(w)
    isfinite(d) && d >= floatmin(T) ? conj(w)*inv(d) : inv(w)
end

# returns (Ps, e) with 2^e Ps = m!/w0^(m+1), given winv = 1/w0, avoiding
# an overflow of m! and an intermediate overflow or underflow
function pole_prefactor(m::Integer, winv::Complex{T}) where T
    Ps = fac(m, T)*winv^(m + 1)
    a = max(abs(real(Ps)), abs(imag(Ps)))
    isfinite(a) && a >= floatmin(T) && return (Ps, 0)

    # m! winv^(m+1) = 2^(ew (m+1)) m! w^(m+1) with winv = 2^ew w and |w| ~ 1
    ew = exponent(max(abs(real(winv)), abs(imag(winv))))
    w = ldexp_complex(winv, -ew)
    # renormalize only if Ps leaves [amin, amax]
    amax = sqrt(sqrt(floatmax(T)))
    amin = inv(amax)
    Ps = w
    e = ew*(m + 1)
    for k in 1:m
        Ps *= T(k)*w
        a = max(abs(real(Ps)), abs(imag(Ps)))
        if !(amin <= a <= amax)
            (iszero(a) || !isfinite(a)) && return (Ps, e)
            ea = exponent(a)
            Ps = ldexp_complex(Ps, -ea)
            e += ea
        end
    end
    (Ps, e)
end

ldexp_complex(z::Complex, e::Integer) =
    iszero(e) ? z : Complex(ldexp(real(z), e), ldexp(imag(z), e))

# returns Li(n,x) using the Taylor series expansion of Li(n,x)
# for |x| < 1:
#
# Li(n,x) = sum(k=1:Inf, x^k/k^n)
function li_series_taylor(n::Integer, z::ComplexOrReal)
    sum = z
    zn = z*z
    term = z

    for k in 2:max_n(typeof(n))
        kf = oftype(real(z), k)
        p = kf^n
        term = if n < 0 && (iszero(p) || (issimplefloat(p) && issubnormal(p)))
            # k^n underflows for n < 0 although z^k/k^n is finite:
            # use the ratio of consecutive terms instead
            term*z*(kf/(k - 1))^(-n)
        else
            zn/p
        end
        !isfinite(term) && return sum + term
        old_sum = sum
        sum += term
        sum == old_sum && break
        zn *= z
    end

    sum
end

# returns upper bound on iteration index
function max_n(::Type{T}) where T
    if T in (Int8, Int16, Int32, Int64, Int128)
        typemax(promote_type(T, Int64))
    else
        typemax(Int64)
    end
end
