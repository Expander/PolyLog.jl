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
        n >= -3 && return with_guard_bits(li_rational, n, x)
        with_guard_bits(reli_neg_order, n, x)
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
    elseif x > one(x) && use_series_unity(n, x)
        # avoids cancellations in the inversion formula for even n
        li_series_unity_pos(n, x)
    else # n > 4, or n = 3, 4 for types other than Float16, Float32, Float64
        # transform x to [-1,1]
        x0 = x # not reassigned, such that the closures need not box it
        (x, rest, sgn) = if x < -one(x)
            (inv(x), log_guarded(() -> reli_rem(n, x0), n, x0), oddsgn(n, typeof(x)))
        elseif x < one(x)
            (x, zero(x), one(x))
        else # x > one(x)
            (inv(x), log_guarded(() -> inv_rem_pos_real(n, x0), n, x0), oddsgn(n, typeof(x)))
        end

        li = if x > 3/4 && is_taylor_slow(n, x, 1)
            li_series_unity_pos(n, x)
        elseif x < -9/10 && is_taylor_slow(n, x, 2)
            li_duplication(n, x)
        else
            li_series_taylor_guarded(n, x)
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

For ``n \\ge 1`` the function has a branch cut along the real axis for
``z > 1``.  On the cut, i.e. if the imaginary part of ``z`` is zero,
the value below the cut,
``\\lim_{\\varepsilon\\to 0^+}\\operatorname{Li}_n(z - i\\varepsilon)``,
is returned, independent of the sign of the zero.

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
            x = real(z)
            return Complex(reli(n, x), -log_guarded(() -> convert(T, pi)*pow_inv_fac(log(x), n - 1, T), n, x))
        end
    end

    if n < 0
        # Float64 only: one component of log(z) is subnormal or underflows
        is_log_tiny(z) && return li_wide(n, z)
        if n >= -6 && 4*abs2(one(T) - z) > 1
            return with_guard_bits(li_rational, n, z)
        end
        with_guard_bits(li_neg, n, z)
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
        # many terms are summed, where z^k has a relative rounding error of
        # order k eps
        li_series_taylor_guarded(n, z)
    elseif use_taylor_large(n, z)
        # The inversion formula and li_series_unity_pos have an absolute
        # error of order eps |Li(n,z)|, which is too large for the small
        # real part close to z = ±i r, Re(Li(n,z)) ~ -r^2/2^n.
        li_series_taylor_guarded(n, z)
    elseif abs2(z) >= (7/5)^2
        log_guarded(() -> oddsgn(n, T)*li_series_taylor(n, cinv(z)) + li_rem(n, z), n, z)
    elseif 2*real(z) < -abs(z)
        # z is close to the negative real axis, where Im(Li(n,z)) may be
        # small and must not be calculated from large cancelling terms
        (w, rest, sgn) = if abs2(z) <= one(T)
            (z, zero(z), one(T))
        else
            (cinv(z), log_guarded(() -> li_rem(n, z), n, z), oddsgn(n, T))
        end

        if is_taylor_slow(n, abs(w), 2)
            rest + sgn*li_duplication(n, w)
        else
            rest + sgn*li_series_taylor_guarded(n, w)
        end
    else
        li_series_unity_pos(n, z)
    end
end

# returns true if for n > 6 and |z| > 3/4 the Taylor series
# sum(k=1:Inf, z^k/k^n) is fast and precise.  Its terms are calculated
# with small relative errors, so for z ~ ±i it yields the small real
# part Re(Li(n,z)) ~ -|z|^2/2^n precisely, in contrast to
# li_series_unity_pos and the inversion formula.  For |z| > 1 the series
# is asymptotic: its terms decrease up to k ~ n/log(|z|), and from the
# integral representation
#
# Li(n,z) = 1/(n-1)! int(t=0:Inf, t^(n-1) z/(exp(t) - z))
#
# the truncated series differs from Li(n,z) by the contribution of
# t < log(|z|), which is of order log(|z|)^n/n!/|1 - exp(i arg(z))|.
# Therefore, for |z| > 1 the series is used only for |arg(z)| > pi/4,
# away from the branch cut, where |1 - exp(i arg(z))| > 0.765, and if
# (2 log(|z|))^n/n!/0.765 < eps |z|^2, such that the error is small
# compared to the real part.  Furthermore, the terms
# must become negligible compared to the real part, i.e. smaller than
# 2^(-p-n) with p guard bits included, well before they start to grow.
function use_taylor_large(n::Integer, z::Complex{T})::Bool where T
    a = abs(z)
    is_taylor_slow(n, a, 1) && return false
    a <= 1 && return true
    real(z) < abs(imag(z)) || return false
    nf = Float64(n)
    L = log(Float64(a))
    # Stirling: log(n!) >= n log(n) - n
    nf*log(2*L) - (nf*log(nf) - nf) - log(0.765) < log(Float64(eps(T))) + 2*L || return false
    # number of terms K with |z|^K/K^n < 2^(-p-n), where p includes the
    # guard bits of li_series_taylor_guarded
    p = Float64(precision(T)) + (issimplefloat(T) ? 0 : 32) + nf
    K = exp2(p/nf)
    for i in 1:4
        K = exp2((p + K*L/log(2.0))/nf)
    end
    K < nf/(2*L)
end

# returns true if Re(log(z)) or Im(log(z)) is subnormal or underflows to
# zero for Float64, although z is not on the real axis and z != ±i.
# Then the other component of Li(n,z) for n < 0 may be wrong, for
# example Re(Li(-1000,1 + 1e-200i)) = -0.0 instead of -Inf, because it is
# determined by the tiny component of log(z), see li_wide.
is_log_tiny(z::Complex) = false

function is_log_tiny(z::Complex{Float64})
    (x, y) = reim(z)
    tiny = floatmin(Float64)
    # avoid subnormal intermediate results, which are slow
    (x > 0 && abs(y)*inv(tiny) < x) ||            # Im(log(z)) ~ y/x
        (abs(x) == 1 && y*y < 2*tiny) ||          # Re(log(z)) ~ y^2/2
        (abs(y) == 1 && !iszero(x) && x*x < 2*tiny) # Re(log(z)) ~ x^2/2
end

# returns Li(n,z) for n < 0, calculated with BigFloat, whose exponent
# range is large enough to represent the tiny component of log(z), see
# is_log_tiny
@noinline function li_wide(n::Integer, z::Complex{Float64})::Complex{Float64}
    li = setprecision(() -> _li(n, Complex{BigFloat}(z)), BigFloat, 64)
    convert(Complex{Float64}, li)
end

# returns -(-1)^n of type T
function oddsgn(n, ::Type{T})::T where T
    isodd(n) ? one(T) : -one(T)
end

# converts the order n to a signed integer type, such that
# expressions like n - j do not wrap around
#
# Small signed types are widened, such that -n does not overflow for
# n = typemin(Int8) etc.  Large types are converted to Int if possible,
# such that the result is identical to the one for an Int order.
signed_n(n::Integer) = n
signed_n(n::Int) = n < typemin(Int)÷4 ? widen(n) : n
signed_n(n::Union{Int8,Int16,Int32}) = signed_n(Int(n))
signed_n(n::Union{Int128,BigInt}) = typemin(Int) <= n <= typemax(Int) ? signed_n(Int(n)) : BigInt(n)
signed_n(n::Unsigned) = n <= typemax(Int) ? Int(n) : BigInt(n)
signed_n(n::Bool) = Int(n)

# returns true if for x > 1 the series expansion of Li(n,x) around
# x = 1 should be used directly, without using the inversion formula
function use_series_unity(n::Integer, x::Real)
    issimplefloat(x) ? x < 10 : (3*x < 4 && is_taylor_slow(n, inv(x), 1))
end

# returns f(), calculated for BigFloat with additional guard bits, where
# f is a part of Li(n,z) that depends on l = log(z) or log(-z), such as
# the r.h.s. of the inversion formula.  The rounding error of l, which
# is of order eps |l|, is amplified by a factor of up to n, while the
# rounding error of z changes l only by order eps.  Thus, log2(|l|) +
# log2(n) guard bits are used, where log2(|l|) ~ log2(log2(|z|)).
log_guarded(f, n::Integer, z::ComplexOrReal) = f()

function log_guarded(f, n::Integer, z::ComplexOrReal{BigFloat})
    guard = 8 + ndigits(n, base = 2) + ndigits(exponent(maxabs(z)), base = 2)
    setprecision(f, BigFloat, precision(BigFloat) + guard)*one(BigFloat)
end

# returns lim_{x -> ±Inf} Re[Li(n,x)]
reli_inf(n::Integer, x::Real) = n == 0 ? -one(x) : (n < 0 ? zero(x) : oftype(x, -Inf))

# returns f(n, z), calculated for BigFloat with log2(-n) + 8 guard
# bits, because for n < 0 the rounding errors of log(z) are amplified by
# up to a factor 1 - n, for example in the phase of (-n)!/(-log(z))^(1-n),
# and the rational functions for -6 <= n <= -1 suffer from cancellations,
# for example in the Eulerian polynomials for z ~ -1
with_guard_bits(f, n::Integer, z::ComplexOrReal) = f(n, z)

function with_guard_bits(f, n::Integer, z::ComplexOrReal{BigFloat})
    guard = 8 + ndigits(n, base = 2)
    setprecision(() -> f(n, z), BigFloat, precision(BigFloat) + guard)*one(BigFloat)
end

# returns Li(n,z) for n < -6, or for -6 <= n < 0 and |1 - z| <= 1/2
function li_neg(n::Integer, z::Complex{T})::Complex{T} where T
    if real(z) < -abs(imag(z))
        q = neg_axis_distance(n, z)
        q < one(T)/10 && return li_neg_axis(n, z, q)
    elseif real(z) > abs(imag(z))
        q = pos_axis_distance(n, z)
        q < one(T)/10 && return li_pos_axis(n, z, q)
    end
    li_neg_order(n, z)
end

# returns Li(n,z) for n < 0.  The imaginary part is imprecise if z is
# close to the negative real axis, see li_neg_axis.
function li_neg_order(n::Integer, z::Complex{T})::Complex{T} where T
    l = clog(z)
    use_series_pole(n, l) && return li_series_pole(n, l)
    l2 = abs2(l)
    if 4*convert(T, pi)^2*abs2(z) < l2
        li_series_small(n, z, l)
    elseif l2 < (512/1000*2*convert(T, pi))^2
        is_unity_neg_imprecise(n, l, 15) ? li_series_pole(n, l) : li_series_unity_neg(n, z)
    else
        # |z| > 1: Li(n,z) = (-1)^(n+1) Li(n,1/z) holds exactly for n < 0
        oddsgn(n, T)*li_neg_order(n, cinv(z))
    end
end

# returns true if li_series_unity_neg is imprecise for n < 0, given
# l = ln(z) with |l| < 0.512*2pi, such that li_series_pole should be
# used instead.  The terms of li_series_unity_neg, which are given by
# the poles of Li(n,exp(l)) at l = 2 pi i k with k != 0, sum up to
# approximately 2 (-n)!/(2pi - |l|)^(1-n) in magnitude, while |Li(n,z)|
# is approximately (-n)!/|l|^(1-n).  Thus, for |l| > pi the precision
# is reduced by a factor (|l|/(2pi - |l|))^(1-n), which is allowed to
# be at most 4.  As in li_series_small, li_series_pole is used only
# if -n >= k |ln(|z|)|, where it is precise.
function is_unity_neg_imprecise(n::Integer, l::Complex{T}, k)::Bool where T
    a = abs(l)
    (1 - n)*log(a/(2*convert(T, pi) - a)) > log(convert(T, 4)) && -n >= k*abs(real(l))
end

# returns q = (1 - n)*|psi|/|c| for z = -r exp(i psi), where
# c = log(r) + i pi is the distance of log(-r) to the closest pole of
# Li(n,exp(l)) at l = 0.  For n < 0 the k-th term of the series in
# li_neg_axis_series is of the order q^k/k! for small k.
#
# Returns Inf if c is so large that the closest pole does not dominate.
# There, li_neg_order uses the Taylor series, which is precise.
function neg_axis_distance(n::Integer, z::Complex{T})::T where T
    c = Complex(log(abs(z)), convert(T, pi))
    use_series_pole(n, c) ? (1 - n)*abs(angle(-z))/abs(c) : convert(T, Inf)
end

# returns q = (1 - n)*|psi|/|log(r)| for z = r exp(i psi), see
# neg_axis_distance, if li_series_pole is used for all z because of a
# huge -n, see is_huge_order.  There, for small |psi| the imaginary part
# of li_series_pole is imprecise, because the imaginary parts of the
# side sums S(v) and S(-v) cancel.  Otherwise, Inf is returned.
function pos_axis_distance(n::Integer, z::Complex{T})::T where T
    L = log(abs(z))
    is_huge_order(-n, Complex(L, zero(T))) ? (1 - n)*abs(angle(z))/abs(L) : convert(T, Inf)
end

# returns Li(n,z) for n < 0 and z = exp(L + i psi) close to the positive
# real axis, with a precise imaginary part, given
# q = pos_axis_distance(n, z), using the Taylor expansion of
# Li(n,exp(l)) around l = L:
#
# Li(n,z) = sum(k=0:Inf, (i psi)^k/k! Li(n-k,exp(L)))
#
# Li(n-k,exp(L)) is calculated from L = Re(log(z)) directly, because
# for |z| ~ 1 the rounding error of exp(L) would be amplified by a factor
# of up to (1 - n)/|L|.  For real L, the side sums S(v) and S(-v) of
# li_series_pole are complex conjugates, so they do not cancel.  If the
# series overflows, the leading terms are returned, which dominate.
function li_pos_axis(n::Integer, z::Complex{T}, q::T)::Complex{T} where T
    l = clog(z)
    L = Complex(real(l), zero(T))
    psi = imag(l)
    f(k) = reli_series_pole(n - k, L)
    li = axis_series(f, n, psi, q)
    isfinite(li) && return li
    re = isfinite(real(li)) ? real(li) : f(0)
    im = isfinite(imag(li)) ? imag(li) : psi*f(1)
    Complex(re, im)
end

# returns Li(n,z) for n < 0 and z close to the negative real axis, with
# a precise imaginary part, given q = neg_axis_distance(n, z)
function li_neg_axis(n::Integer, z::Complex{T}, q::T)::Complex{T} where T
    li = li_neg_axis_series(n, z, q)
    isfinite(li) ? li : li_neg_order(n, z)
end

function li_neg_axis(n::Integer, z::Complex{BigFloat}, q::BigFloat)::Complex{BigFloat}
    p = precision(BigFloat)
    if q < exp2(-p/4)
        li_neg_axis_series(n, z, q) # at most 4 terms
    else
        # li_neg_order loses a factor 1/q in the imaginary part
        guard = 16 - exponent(q)
        li = setprecision(() -> li_neg_order(n, z), BigFloat, p + guard)
        li*one(BigFloat) # round to working precision
    end
end

# returns Li(n,z) for n < 0 and z = -r exp(i psi) using the Taylor
# expansion of Li(n,exp(l)) around l = log(-r):
#
# Li(n,z) = sum(k=0:Inf, (i psi)^k/k! Li(n-k,-r))
#
# For |z| ~ 1 the rounded r = |z| loses the relative precision of
# L = log(|z|), for example r = 1 for z = -1 + 1e-160i, where
# L = 5e-321.  This matters if Li(n-k,-r) is small, e.g. for even n - k
# and r ~ 1.  Therefore, for |r - 1| < sqrt(eps), Li(n-k,-exp(L)) is
# calculated to first order in d = L - log(r) as
# Li(n-k,-r) + d Li(n-k-1,-r).  Otherwise, the relative error of order
# eps/|L| is not larger than the one caused by a change of z by one ulp.
function li_neg_axis_series(n::Integer, z::Complex{T}, q::T)::Complex{T} where T
    r = abs(z)
    psi = angle(-z)
    if abs(r - 1) < sqrt(eps(T))
        d = real(clog(z)) - log(r)
        if !iszero(d)
            vals = T[] # vals[k+1] = Li(n-k,-r)
            function g(k)
                while length(vals) <= k
                    push!(vals, reli(n - length(vals), -r))
                end
                vals[k + 1]
            end
            function f(k)
                c = d*g(k + 1)
                isfinite(c) ? g(k) + c : g(k)
            end
            return axis_series(f, n, psi, q)
        end
    end
    axis_series(k -> reli(n - k, -r), n, psi, q)
end

# returns sum(k=0:Inf, (i psi)^k/k! f(k)) for n < 0, where f(k) is the
# real value Li(n-k,x), given q, see neg_axis_distance
function axis_series(f::F, n::Integer, psi::T, q::T)::Complex{T} where {F, T}
    re = f(0)
    im = psi*f(1)
    c = psi      # psi^k/k!
    bound = q    # upper bound of the k-th term, relative to the 0-th term

    for k in 2:max_n(typeof(n))
        c *= psi/k
        bound *= q*T(k - n)/(T(1 - n)*k)
        # real (imaginary) parts are compared to the 0-th (1-st) term
        bound < eps(T)/4*(iseven(k) ? one(T) : q) && break
        term = c*f(k)
        if iseven(k)
            re += k % 4 == 0 ? term : -term
        else
            im += k % 4 == 1 ? term : -term
        end
    end

    Complex(re, im)
end

# returns Li(n,x) for n < -3 and real x with |x| != 0, 1, Inf
function reli_neg_order(n::Integer, x::Real)
    if x < zero(x)
        l = Complex(log(-x), convert(typeof(x), pi))
        use_series_pole(n, l) && return reli_series_pole(n, l)
    elseif -n > huge_order(typeof(x))
        l = Complex(log(x), zero(x))
        is_huge_order(-n, l) && return reli_series_pole(n, l)
    end
    # arXiv:2010.09860
    l2 = ln_sqr(x)
    if (2*pi)^2*x*x < l2
        li_series_small(n, x, clog(Complex(x)))
    elseif l2 < (512/1000*2*pi)^2
        l = clog(Complex(x))
        if is_unity_neg_imprecise(n, l, 6)
            reli_series_pole(n, l)
        else
            real(li_series_unity_neg(n, Complex(x)))
        end
    else
        # Li(n,x) = (-1)^(n+1) Li(n,1/x) holds exactly for n < 0
        oddsgn(n, typeof(x))*reli_neg_order(n, inv(x))
    end
end

# returns Li(n,z) for -6 <= n <= -1 as a rational function, written in
# terms of t = (1 + z)/(1 - z) as
#
# Li(-m,z) = z/(1 - z)^2 F(m,t)
#
# where F(m,t) is a polynomial of degree m - 1 in t, which is even (odd)
# for odd (even) m, such that Li(-m,1/z) = (-1)^(m+1) Li(-m,z) holds
# exactly.  F(m,t) is evaluated in the product form
#
# F(m,t) = c t^(1 - m%2) prod(k, s - s_k),  s = t^2
#
# with real roots 0 < s_k < 1.  For |s - 1| < |s| the factors are
# calculated as q + (1 - s_k), where q = s - 1 = 4z/(1 - z)^2 is precise
# for z ~ 0.  In contrast to the Eulerian polynomials in
# Li(-m,z) = z P(m,z)/(1 - z)^(m + 1), there are no cancellations for
# z ~ -1, and in contrast to the series expansions, the imaginary part is
# precise for z close to the negative real axis.  Must not be used for
# complex z ~ 1, where t is large.
function li_rational(n::Integer, z::ComplexOrReal{T}) where T
    w = cinv(1 - z)
    t = rational_t(z, w)
    p = (z/(1 - z))*w # z/(1 - z)^2 = Li(-1,z), does not overflow
    n == -1 && return p
    n == -2 && return p*t
    s = t*t
    q = 4*p # s - 1
    useq = abs2(q) < abs2(s)
    f = if n == -3
        (useq ? fma_re(3, q, 2) : fma_re(3, s, -1))/2
    elseif n == -4
        t*(useq ? fma_re(3, q, 1) : fma_re(3, s, -2))
    elseif n == -5
        r = sqrt(convert(T, 105))
        s1 = (15 - r)/30 # 1 - s1 = s2
        s2 = (15 + r)/30 # 1 - s2 = s1
        convert(T, 15)/2*(useq ? (q + s2)*(q + s1) : (s - s1)*(s - s2))
    else # n == -6
        r = sqrt(convert(T, 540))
        s1 = (60 - r)/90
        s2 = (60 + r)/90
        if useq
            convert(T, 45)/2*(t*((q + (30 + r)/90)*(q + (30 - r)/90)))
        else
            convert(T, 45)/2*(t*((s - s1)*(s - s2)))
        end
    end
    p*f
end

# returns t = (1 + z)/(1 - z), given w = 1/(1 - z), where Im(t) = 2 Im(w)
# is precise for z close to the real axis, and Re(t) is precise for
# z ~ -1
rational_t(x::Real, w::Real) = (1 + x)*w
rational_t(z::Complex, w::Complex) = Complex((1 + real(z))*real(w) - imag(z)*imag(w), 2*imag(w))

# returns a*s + b, where the real part is rounded only once
fma_re(a, s::Real, b) = fma(convert(typeof(s), a), s, convert(typeof(s), b))
fma_re(a, s::Complex, b) = Complex(fma_re(a, real(s), b), a*imag(s))

# returns r.h.s. of inversion formula for complex z:
#
# Li(n,-z) + (-1)^n Li(n,-1/z)
#    = -log(n,z)^n/n! + 2 sum(r=1:(n÷2), log(z)^(n-2r)/(n-2r)! Li(2r,-1))
#
# For Re(z) > 0 the formula is expressed in terms of log(z), see
# inv_rem_pos.  There, only one term is discontinuous on the branch cut,
# such that the imaginary part is precise for z close to the cut.
function li_rem(n::Integer, z::Complex{T}) where T
    if real(z) > zero(T)
        (l, dl) = log_dl(z, false)
        (rem, qn, complete) = inv_rem_sum_q(zeta, n, l, T, dl)
        # If the summation in inv_rem_sum_q is complete, the precise
        # l^n/n! is returned, from which l^(n-1)/(n-1)! = n/l l^n/n! is
        # calculated consistently.  Otherwise it is negligible.
        # (n/l without a complex division, |l| >= log(7/5))
        p = complete ? qn*(n*conj(l)/abs2(l)) : pow_inv_fac(l, n - 1, T)
        jump = convert(T, pi)*p
        signbit(imag(z)) ? rem - jump*im : rem + jump*im
    else
        (l, dl) = log_dl(-z, true)
        inv_rem(n, l, T, dl)
    end
end

# returns the continuous part of the r.h.s. of the inversion formula for
# real x > 1, see inv_rem_pos
function inv_rem_pos_real(n::Integer, x::Real)
    (l, dl) = log_dl(x)
    inv_rem_pos(n, l, typeof(x), dl)
end

# returns r.h.s. of inversion formula for real x < -1:
#
# Li(n,-x) + (-1)^n Li(n,-1/x)
#    = -log(n,x)^n/n! + 2 sum(r=1:(n÷2), log(x)^(n-2r)/(n-2r)! Li(2r,-1))
function reli_rem(n::Integer, x::Real)
    (l, dl) = log_dl(-x)
    inv_rem(n, l, typeof(x), dl)
end

# returns (l, dl), where l = log(z) (clog(z) if c is true) and dl is the
# rounding error of Re(l), such that Re(l) + dl = log(|z|) with an
# absolute error of at most about eps/4, see log_hi_lo.  The absolute
# rounding error of l of order eps |l| is amplified by a factor of up to
# n/|l| in the inversion formula, while the rounding error of z changes
# log(z) by only eps/2.
# Therefore, dl is used to correct the inversion formula to first order,
# see inv_rem_sum.  dl is calculated only for Float64 and |z| > 3000,
# i.e. Re(l) > 8, and is zero otherwise.  For BigFloat, guard bits are
# used instead, see log_guarded.
log_dl(x::Real) = (log(x), zero(x))
log_dl(z::Complex, c::Bool) = (c ? clog(z) : log(z), zero(real(z)))

function log_dl(x::Float64)
    (x > 3e3 && isfinite(x)) || return (log(x), zero(x))
    log_hi_lo(x)
end

function log_dl(z::ComplexF64, c::Bool)
    r = abs(z)
    (r > 3e3 && isfinite(r)) || return (c ? clog(z) : log(z), zero(r))
    (hi, lo) = log_hi_lo(r)
    (x, y) = reim(z)
    # imaginary part as in log and clog
    a = c && iszero(y) ? (x > 0 ? zero(r) : convert(Float64, pi)) : angle(z)
    (Complex(hi, a), lo)
end

# returns (hi, lo) with log(r) = hi + lo for finite r > 0, using
# log(r) = e log(2) + log(m) with r = m 2^e and 1/sqrt(2) <= m < sqrt(2),
# where log(2) = LN2_HI + LN2_LO and LN2_HI has 32 significant bits, such
# that e LN2_HI is exact.  The absolute error is at most about eps/4,
# dominated by the rounding errors of log(m) and the fma, because
# |log(m)| <= log(2)/2.  This is independent of |log(r)|, in contrast to
# the error of order eps |log(r)| of log(r).
const LN2_HI = 6.93147180369123816490e-01
const LN2_LO = 1.90821492927058770002e-10

function log_hi_lo(r::Float64)
    e = exponent(r)
    m = significand(r) # 1 <= m < 2
    if m > sqrt(2.0)
        m /= 2
        e += 1
    end
    s1 = e*LN2_HI      # exact
    s2 = fma(e, LN2_LO, log(m))
    hi = s1 + s2
    (hi, (s1 - hi) + s2) # |s1| >= |s2| or s1 = 0
end

# returns r.h.s. of inversion formula, given l = log(-z):
#
# -l^n/n! + 2 sum(j=n-2,n-4,...,≥0, l^j/j! Li(n-j,-1))
inv_rem(n::Integer, l::ComplexOrReal{T}, ::Type{T}, dl = zero(T)) where T = inv_rem_sum(neg_eta, n, l, T, dl)

# returns the continuous part of the r.h.s. of the inversion formula,
# given l = log(z):
#
# Li(n,z) + (-1)^n Li(n,1/z)
#    = -l^n/n! + 2 sum(j=n-2,n-4,...,≥0, l^j/j! zeta(n-j))
#      +- i pi l^(n-1)/(n-1)!
#
# where the upper (lower) sign is for z above (below) the branch cut
inv_rem_pos(n::Integer, l::ComplexOrReal{T}, ::Type{T}, dl = zero(T)) where T = inv_rem_sum(zeta, n, l, T, dl)

# returns -l^n/n! + 2 sum(j=n-2,n-4,...,≥0, l^j/j! f(n-j))
#
# The powers l^j/j! are accumulated incrementally, such that no
# intermediate l^j or j! overflows.
#
# For large |l| and n, the rounding errors of l and l^2 are amplified by
# a factor of order n, because the computed powers are
# q(j) = l^j/j! (1 + j a + b), with a = e1 + e2/2, where e1 and e2 are
# the relative rounding errors of l and l^2, and b = 0 (-e2/2) for even
# (odd) n.  Therefore, for simple floats the sum R' with the terms
# weighted by j is calculated as well, and the result R is corrected as
# R - a R' - b R, given the error dl = l_exact - l, see log_dl.
inv_rem_sum(f::F, n::Integer, l::ComplexOrReal{T}, ::Type{T}, dl = zero(T)) where {F, T} =
    first(inv_rem_sum_q(f, n, l, T, dl))

# returns (r, q, complete), where r = inv_rem_sum(f, n, l, T, dl) and
# q = l^n/n! for the exact l + dl, if the summation is complete
function inv_rem_sum_q(f::F, n::Integer, l::ComplexOrReal{T}, ::Type{T}, dl = zero(T)) where {F, T}
    # only BigFloat can reach |l| > 1000
    abs(l) > 2*precision(T) + 1000 && return (inv_rem_sum_large(f, n, l, T), zero(l), false)
    issimplefloat(T) && abs(real(l)) > 8 && return inv_rem_sum_corr(f, n, l, T, dl)
    l2 = l*l
    (j0, q) = iseven(n) ? (0, one(l)) : (1, l) # q collects l^j/j!
    sum = zero(l)

    for j in j0:2:(n - 2)
        old_sum = sum
        sum += f(n - j, T)*q
        # for j > |l| the terms decrease monotonically
        j > abs(l) && sum == old_sum && return (2*sum, q, false)
        q *= l2/(T(j + 1)*T(j + 2))
    end

    (2*sum - q, q, true)
end

# inv_rem_sum_q for simple floats with the first-order correction of the
# rounding errors of l and l^2, see inv_rem_sum
function inv_rem_sum_corr(f::F, n::Integer, l::ComplexOrReal{T}, ::Type{T}, dl) where {F, T}
    (l2, e2) = square_err(l)
    (j0, q) = iseven(n) ? (0, one(l)) : (1, l) # q collects l^j/j!
    sum = zero(l)
    dsum = zero(l) # terms weighted by j
    complete = true

    for j in j0:2:(n - 2)
        old_sum = sum
        term = f(n - j, T)*q
        sum += term
        dsum += T(j)*term
        # for j > |l| the terms decrease monotonically
        if j > abs(l) && sum == old_sum
            complete = false
            break
        end
        q *= l2/(T(j + 1)*T(j + 2))
    end

    (r, dr) = complete ? (2*sum - q, 2*dsum - n*q) : (2*sum, 2*dsum)
    # dl/l without a complex division, |l| > 8
    a = e2/2 - dl*conj(l)/abs2(l)
    b = isodd(n) ? -e2/2 : zero(e2)
    # l^n/n! has the relative error n a + b
    (r - a*dr - b*r, q - (n*a + b)*q, complete)
end

# returns (s, e) with s = l^2 rounded and e = (s - l^2)/l^2 the relative
# rounding error of s, calculated from the exact errors of the products
function square_err(l::Real)
    s = l*l
    (s, -fma(l, l, -s)/s)
end

function square_err(l::Complex)
    (x, y) = reim(l)
    p1 = x*x; e1 = fma(x, x, -p1)
    p2 = y*y; e2 = fma(y, y, -p2)
    p3 = x*y; e3 = fma(x, y, -p3)
    re = p1 - p2
    t = re - p1
    e4 = (p1 - (re - t)) + (-p2 - t) # p1 - p2 = re + e4 exactly
    s = Complex(re, 2*p3)
    # division by s without a complex division
    (s, -Complex(e1 - e2 + e4, 2*e3)*conj(s)/abs2(s))
end

# returns -l^n/n! + 2 sum(j=n-2,n-4,...,≥0, l^j/j! f(n-j)) for |l| >> 1
# in O(min(sqrt(|l| p), p^2)) operations, where p is the precision,
# instead of O(min(n,|l|)) operations for the summation in inv_rem_sum.
# With a(j) = l^j/j! and c = lim f(m) = ±1 for m -> Inf:
#
# n ~ |l| >> p^2: sum(j=n-2,n-4,...,≥0, a(j) f(n-j)) =
#    c P(n-2,l) + sum(j=n-2,n-4,...,≥0, a(j) (f(n-j) - c))
#
#    where P(n-2,l) = sum(j=n-2,n-4,...,≥0, a(j)) is calculated from the
#    uniform asymptotic expansion of the incomplete gamma function, see
#    parity_exp_sum.  The terms of the 2nd sum decrease with decreasing j,
#    because f(m) - c ~ ±2^(-m).
#
# n - 2 <= |l|: the terms increase with j, so they are summed from
#    j = n - 2 downwards.
#
# n - 2 > |l|: sum(j=n-2,n-4,...,≥0, a(j) f(n-j)) =
#    c (A - sum(j=n,n+2,..., a(j))) + sum(j=n-2,n-4,...,≥0, a(j) (f(n-j) - c))
#
#    where A = cosh(l) (sinh(l)) for even (odd) n.  The terms of the 1st
#    sum decrease with j, and those of the 2nd sum decrease with
#    decreasing j for j < 2|l|.  For j > 2|l| they are negligible, because
#    |l| > 2p.
function inv_rem_sum_large(f::F, n::Integer, l::ComplexOrReal{T}, ::Type{T}) where {F, T}
    L = abs(l)
    l2 = l*l
    an = pow_inv_fac(l, n, T) # l^n/n!
    c = convert(T, sign(f(2, Float64))) # ±1

    if use_parity_exp_sum(n - 2, l)
        # n ~ |l|: the terms are significant in a range of width
        # O(sqrt(|l| p)) around j = n, see parity_exp_sum
        A = parity_exp_sum(n - 2, l)
        corr = inv_rem_corr(f, n, l2, an, c, eps(T)*abs(A), T)
        2*(c*A + corr) - an
    elseif n - 2 <= L
        sum = zero(l)
        a = an*(T(n)*T(n - 1))/l2 # l^(n-2)/(n-2)!
        for j in (n - 2):-2:0
            old_sum = sum
            sum += f(n - j, T)*a
            sum == old_sum && break
            a *= (T(j)*T(j - 1))/l2
        end
        2*sum - an
    else
        A = iseven(n) ? cosh(l) : sinh(l)
        tol = eps(T)*abs(A)

        tail = zero(l)
        a = an
        j = n
        while true
            tail += a
            abs(a) <= tol && break
            a *= l2/(T(j + 1)*T(j + 2))
            j += 2
        end

        corr = inv_rem_corr(f, n, l2, an, c, tol, T)
        2*(c*(A - tail) + corr) - an
    end
end

# returns sum(j=n-2,n-4,...,≥0, l^j/j! (f(n-j) - c)), given l2 = l^2 and
# an = l^n/n!, where the terms decrease with decreasing j for j < 2|l|
# and the summation stops at the first term with |term| <= tol
function inv_rem_corr(f::F, n::Integer, l2::ComplexOrReal{T}, an::ComplexOrReal{T}, c::T, tol::T, ::Type{T}) where {F, T}
    corr = zero(an)
    a = an*(T(n)*T(n - 1))/l2 # l^(n-2)/(n-2)!
    for j in (n - 2):-2:0
        term = (f(n - j, T) - c)*a
        corr += term
        abs(term) <= tol && break
        a *= (T(j)*T(j - 1))/l2
    end
    corr
end

# returns log(-l) for complex l and Re[log(-l)] for real l
log_minus(l::Complex) = clog(-l)
log_minus(l::Real) = log(abs(l))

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
#
# For real z > 1 the real part of Li(n,z) is returned.
li_series_unity_pos(n::Integer, z::ComplexOrReal) = li_series_unity_pos_sum(n, z)

# Method for BigFloat, calculated with guard bits, because the terms sum
# up to order exp(|log(z)|), while |Li(n,z)| may be smaller, for example
# for z ~ 0.9 exp(2 pi i/3), where up to 4 digits are lost
#
# For z close to the imaginary axis, the real part of Li(n,z) is of
# order |Re(z)| + 2^(-n) |z|, while the absolute error of the sum is of
# order eps |Li(n,z)|.  Therefore, min(n, log2(|z|/|Re(z)|)) additional
# guard bits are used.
function li_series_unity_pos(n::Integer, z::ComplexOrReal{BigFloat})
    guard = 8 + ceil(Int, 3/2*Float64(abs(clog(z)))) + unity_re_guard(n, z)
    li = setprecision(() -> li_series_unity_pos_sum(n, z), BigFloat, precision(BigFloat) + guard)
    li*one(BigFloat) # round to working precision
end

# returns the number of guard bits for the real part of Li(n,z) close
# to the imaginary axis, see li_series_unity_pos
unity_re_guard(n::Integer, x::Real) = 0

function unity_re_guard(n::Integer, z::Complex)
    (x, y) = (abs(Float64(real(z))), abs(Float64(imag(z))))
    x >= y && return 0
    iszero(x) && return Int(min(n, 4096))
    Int(min(n, max(0, ceil(Int, log2(y/x)))))
end

# returns Li(n,z) for n > 0 and z ~ 1, see li_series_unity_pos
function li_series_unity_pos_sum(n::Integer, z::ComplexOrReal{T}) where T
    l = clog(z)
    sum = zeta(n, T)
    p = one(z) # collects l^j/j!

    for j in 1:(n - 2)
        p *= l/T(j)
        old_sum = sum;
        sum += zeta(n - j, T)*p
        if sum == old_sum
            # Among the remaining terms only the one with log(-l) may
            # contribute, because Im[log(-l)] is not small if z is close
            # to the branch cut.
            return sum - log_minus(l)*pow_inv_fac(l, n - 1, T)
        end
    end

    p *= l/T(n - 1)
    sum += (harmonic(n - 1, T) - log_minus(l))*p

    p *= l/T(n)
    sum += zeta(0, T)*p

    p *= l/T(n + 1)
    sum += zeta(-1, T)*p

    l2 = l*l

    for j in (n + 3):2:max_n(typeof(n))
        p *= l2/T((j - 1)*j)
        old_sum = sum
        sum += zeta(n - j, T)*p
        sum == old_sum && break
    end

    sum
end

# returns true if the Taylor series of Li(n,x) for 3/4 < |x| <= 1 is
# slower than m evaluations of li_series_unity_pos
is_taylor_slow(n::Integer, x::Real, m) = n < 20

# The Taylor series needs approximately min(1/eps^(1/n), log(eps)/log(|x|))
# terms. The run-time of li_series_unity_pos in units of one term of
# li_series_taylor_guarded was measured to be between p/2 and 10 p for
# p = 128,...,1024 bits, depending on n.
function is_taylor_slow(n::Integer, x::BigFloat, m)
    p = Float64(precision(BigFloat)) # working precision, not the one of x
    nterms = min(exp2(p/n), p*log(2.0)/abs(log(abs(Float64(x))))) # Inf for |x| = 1
    nterms > m*p/2
end

# returns li_series_taylor(n, z), calculated with additional guard bits
# for BigFloat, because for |z| ~ 1 many slowly decreasing terms are
# summed
li_series_taylor_guarded(n::Integer, z) = li_series_taylor(n, z)

function li_series_taylor_guarded(n::Integer, z::ComplexOrReal{BigFloat})
    li = setprecision(() -> li_series_taylor(n, z), BigFloat, precision(BigFloat) + 32)
    li*one(BigFloat) # round to working precision
end

# returns Li(n,z) for n > 0 and z ~ -1 using the duplication formula
#
# Li(n,z) = 2^(1-n) Li(n,z^2) - Li(n,-z)
#
# where both z^2 and -z are close to 1
function li_duplication(n::Integer, z::ComplexOrReal{T}) where T
    convert(T, 2)^(1 - n)*li_series_unity_pos(n, z*z) - li_series_unity_pos(n, -z)
end

# Method for BigFloat, calculated with guard bits, because the two terms
# may partially cancel
function li_duplication(n::Integer, z::ComplexOrReal{BigFloat})
    li = setprecision(BigFloat, precision(BigFloat) + 8) do
        convert(BigFloat, 2)^(1 - n)*li_series_unity_pos(n, z*z) - li_series_unity_pos(n, -z)
    end
    li*one(BigFloat) # round to working precision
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
    e = 0 # Li(n,z) = 2^e sum

    # If the prefactor overflows (for z extremely close to 1), it is
    # calculated scaled.
    isfinite(sum) || ((sum, e) = pole_prefactor(-n, -l))

    if iseven(n)
        kmin = 1
        lk = l
    else
        kmin = 2
        lk = l2
        sum += ldexp_nz(zeta(n, T), -e)
    end

    old_term = zero(z)

    for k in kmin:2:max_n(typeof(n))
        term = ldexp_complex(zeta(n - k, T)*inv_fac(k, T)*lk, -e)
        !isfinite(term) && break
        sum_old = sum
        sum += term
        # For large |n| the first terms may be negligible compared to
        # the prefactor, but grow later.  Stop only once the terms
        # decrease, or once they underflow.
        (iszero(term) || sum == sum_old) && abs(term) <= abs(old_term) && break
        old_term = term
        lk *= l2
    end

    ldexp_complex(sum, e)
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
    (sum, e) = pole_prefactor(m, -l)

    if iseven(n)
        kmin = 1
    else
        kmin = 2
        # If zeta(n) overflows, it is negligible: for |l| < 0.512*2pi
        # it is smaller than the prefactor by a factor 2*0.512^(m+1)
        zn = zeta(n, T)
        isfinite(zn) && (sum += ldexp_nz(zn, -e))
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

# returns 2^e x, faster than ldexp(x, e) for e = 0
ldexp_nz(x::Real, e::Integer) = iszero(e) ? x : ldexp(x, sat_exp(e))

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
    is_huge_order(m, l) && return true
    L = real(l)
    iszero(L) && return true
    (m + 1)/2*log1p((imag(l)/L)^2) > log(convert(T, 16))
end

# returns true if Li(-m,exp(l)) should be calculated using
# li_series_pole for all l, because the run-time of the other series
# grows with m.  It is used only where it is precise, see
# li_series_small.  For simple floats Li(-m,exp(l)) overflows for all
# |l| < 1000 if m > 2^14.
function is_huge_order(m::Integer, l::Complex{T}) where T
    m > huge_order(T) && m >= 15*abs(real(l))
end

huge_order(::Type{T}) where T = issimplefloat(T) ? 2^14 : 200

# returns Li(n,z) for n < 0 and small |z|, given l = ln(z), using
# li_series_taylor or li_series_pole.
#
# The terms k^(-n) |z|^k of the Taylor series are maximal at
# k = -n/|ln(|z|)|, so for large -n many terms contribute and
# li_series_pole is faster.  It is used only where it is also precise:
#
# * |ln(|z|)| <= 3, because its error grows with |ln(|z|)|
# * k >= 6 for real z, because it suffers from cancellations for small k
# * k >= 15 for complex z, because for smaller k the imaginary part is
#   imprecise if z is close to the real axis
#
# If the Taylor series overflows, the signs of the partial sum may be
# wrong (except for z > 0), while li_series_pole returns +-Inf with the
# correct signs.
function li_series_small(n::Integer, z::ComplexOrReal{T}, l::Complex{T}) where T
    L = abs(real(l))
    k = z isa Real ? 6 : 15
    if !(issimplefloat(T) && L <= 3 && -n >= k*L)
        s = li_series_taylor(n, z)
        # for z > 0 all terms are positive, so an overflow is correct
        (isfinite(s) || (z isa Real && z > zero(z))) && return s
    end
    z isa Real ? reli_series_pole(n, l) : li_series_pole(n, l)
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
    use_half_sums(m, l) && return li_series_pole_neg(m, l)
    winv = cinv(-l)
    (Ps, e) = pole_prefactor(m, -l, winv)
    v = Complex(zero(T), 2*convert(T, pi))*winv
    # The side sums vanish for l -> 0, where v may not be representable.
    sum = isfinite(v) ? 1 + pole_side_sum(v, m + 1) + pole_side_sum(-v, m + 1) : one(Ps)
    ldexp_complex(Ps*sum, e)
end

# returns true if z is so close to the negative real axis that the two
# poles closest to l = ln(z) both contribute significantly to
# li_series_pole, i.e. if
#
# |(l - 2 pi i)/l|^(-m-1) > 1/100   (for Im(l) > 0)
function use_half_sums(m::Integer, l::Complex{T})::Bool where T
    t = abs(imag(l))
    twopi = 2*convert(T, pi)
    2*t > convert(T, pi) &&
        (m + 1)*log1p(twopi*(twopi - 2*t)/abs2(l)) < 2*log(convert(T, 100))
end

# returns Li(-m,z) for m > 0 and z close to the negative real axis,
# given l = ln(z).  The poles on both sides are summed separately:
#
# Li(-m,z) = H(l) + conj(H(conj(2 pi i - l)))   (for Im(l) > 0)
#
# see pole_half_sum.  Both sums may be similarly large and oscillate for
# large m, so the phases of both must be precise.
function li_series_pole_neg(m::Integer, l::Complex{T})::Complex{T} where T
    L = real(l)
    t = abs(imag(l))
    (t2, dt2) = twopi_minus(t)
    (h1, e1) = pole_half_sum(m, Complex(L, t), zero(T))
    (h2, e2) = pole_half_sum(m, Complex(L, t2), dt2)
    e = max(e1, e2)
    h = ldexp_complex(ldexp_complex(h1, e1 - e) + ldexp_complex(conj(h2), e2 - e), e)
    imag(l) < zero(T) ? conj(h) : h
end

# returns Li(n,x) for real x and n < 0, given l = ln(x), see
# li_series_pole.
#
# For x < 0, i.e. l = ln(-x) + i pi, the poles are pairs of complex
# conjugates, so only one half of them needs to be summed:
#
# Li(n,x) = 2 Re(H(l))
function reli_series_pole(n::Integer, l::Complex{T})::T where T
    iszero(imag(l)) && return real(li_series_pole(n, l))
    (h, e) = pole_half_sum(-n, l, pi_err(T))
    ldexp_nz(2*real(h), e)
end

# returns (h, e) with 2^e h = H(l + i dt) for Im(l) > 0, where
#
# H(l) = m! sum(k=0:Inf, (-l - 2 pi i k)^(-m-1))
#      = P [1 + S(-v)]
#
# with P, v and S(v) defined in li_series_pole.  Since H(l) oscillates
# for large m, the phase of P must be precise, see
# pole_prefactor_precise.
function pole_half_sum(m::Integer, l::Complex{T}, dt::T) where T
    (Ps, dPs, e) = pole_prefactor_precise(m, l, dt)
    v = Complex(zero(T), 2*convert(T, pi))*inv(-l)
    sum = 1 + pole_side_sum(-v, m + 1)
    (Ps*sum + dPs*sum, e)
end

# returns pi - T(pi), which is taken into account only for Float64
pi_err(::Type{T}) where T = T(T == Float64 ? 1.2246467991473532e-16 : 0)

# returns (r, dr) with r + dr = 2 pi - t for pi/2 < t <= pi
function twopi_minus(t::T) where T
    twopi = 2*convert(T, pi)
    r = twopi - t
    (r, ((twopi - r) - t) + 2*pi_err(T))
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
    isfinite(d) && d >= floatmin(T) ? conj(w)*inv(d) : cinv(w)
end

# returns 1/z.  For Complex{BigFloat}, Base.inv(z) = conj(z)/abs2(z)
# overflows or underflows if |z|^2 is not representable, so z is scaled
# by a power of 2, which does not change the result otherwise.
cinv(z::Complex) = inv(z)
cinv(x::Real) = inv(x)

function cinv(z::Complex{BigFloat})
    a = maxabs(z)
    (iszero(a) || !isfinite(a)) && return inv(z)
    e = exponent(a)
    w = ldexp_complex(z, -e)
    ldexp_complex(conj(w)/abs2(w), -e)
end

# returns (Ps, e) with 2^e Ps = m!/w0^(m+1), avoiding an overflow of m!
# and an intermediate overflow or underflow, also if winv = 1/w0 is not
# representable.  The exponent e is of a wide integer type, see
# wide_exp.
function pole_prefactor(m::Integer, w0::Complex{T}, winv::Complex{T} = cinv(w0)) where T
    p = winv^(m + 1)
    Ps = fac(m, T)*p
    a = maxabs(Ps)
    isfinite(a) && a >= floatmin(T) && maxabs(p) >= floatmin(T) && return (Ps, wide_exp(m, 0))

    # m! winv^(m+1) = 2^(ew (m+1)) m! w^(m+1) with winv = 2^ew w and |w| ~ 1
    (w, ew) = if isfinite(winv) && !iszero(winv)
        ew = exponent(maxabs(winv))
        (ldexp_complex(winv, -ew), ew)
    else # 1/w0 overflows or underflows
        e0 = exponent(maxabs(w0))
        (cinv(ldexp_complex(w0, -e0)), -e0)
    end
    e = wide_exp(m, ew)*(m + 1)

    if m > 2^14
        # for large m in O(log(m)) operations: 2^ep pw = w^(m+1) and
        # 2^ef f = m!
        (pw, ep) = pow_norm(w, m + 1)
        (f, ef) = fac_scaled(m, T)
        return (f*pw, e + ep + ef)
    end

    # renormalize only if Ps leaves [amin, amax]
    amax = sqrt(sqrt(floatmax(T)))
    amin = inv(amax)
    Ps = w
    for k in 1:m
        Ps *= T(k)*w
        a = maxabs(Ps)
        if !(amin <= a <= amax)
            (iszero(a) || !isfinite(a)) && return (Ps, e)
            ea = exponent(a)
            Ps = ldexp_complex(Ps, -ea)
            e += ea
        end
    end
    (Ps, e)
end

# returns (Ps, dPs, e) with 2^e (Ps + dPs) = m!/(-l - i dt)^(m+1)
function pole_prefactor_precise(m::Integer, l::Complex{T}, dt::T) where T
    (Ps, e) = pole_prefactor(m, -l)
    (Ps, zero(Ps), e)
end

# Method for Float64, where the rounding errors dPs of Ps and the error
# dt of Im(l) are taken into account to first order.  Otherwise, the
# relative error of 1/(-l) would be amplified by a factor m + 1.
function pole_prefactor_precise(m::Integer, l::Complex{Float64}, dt::Float64)
    w0 = -l
    dw0 = Complex(0.0, -dt)
    # w + dw = 1/(w0 + dw0)
    w = inv(w0)
    (p, dp) = mul_err(w, zero(w), w0, dw0)
    dw = w*((1 - p) - dp)

    # normalize w such that |w| ~ 1
    ew = exponent(max(abs(real(w)), abs(imag(w))))
    w = ldexp_complex(w, -ew)
    dw = ldexp_complex(dw, -ew)

    # p + dp = 2^(-e) (w + dw)^(m+1), by repeated squaring
    (p, dp, e) = (w, dw, wide_exp(m, 0))
    for i in (ndigits(m + 1, base=2) - 2):-1:0
        (p, dp) = mul_err(p, dp, p, dp)
        e *= 2
        isodd((m + 1) >> i) && ((p, dp) = mul_err(p, dp, w, dw))
        ep = exponent(max(abs(real(p)), abs(imag(p))))
        if abs(ep) > 256
            p = ldexp_complex(p, -ep)
            dp = ldexp_complex(dp, -ep)
            e += ep
        end
    end

    (f, ef) = fac_scaled(m, Float64)
    (f*p, f*dp, e + ef + wide_exp(m, ew)*(m + 1))
end

# returns (p, dp) with p + dp = (a + da)*(b + db) to first order in
# the errors, where p = a*b is rounded
function mul_err(a::Complex{Float64}, da::Complex{Float64}, b::Complex{Float64}, db::Complex{Float64})
    (re, dre) = mul_add_err(real(a), real(b), -imag(a), imag(b))
    (im, dim) = mul_add_err(real(a), imag(b), imag(a), real(b))
    (Complex(re, im), Complex(dre, dim) + (a*db + b*da))
end

# returns (r, dr) with r + dr = a*b + c*d, where r is rounded
function mul_add_err(a::Float64, b::Float64, c::Float64, d::Float64)
    x = a*b
    y = c*d
    r = x + y
    t = r - x
    (r, ((x - (r - t)) + (y - t)) + (fma(a, b, -x) + fma(c, d, -y)))
end

# returns 2^e z
function ldexp_complex(z::Complex, e::Integer)
    iszero(e) && return z
    e = sat_exp(e)
    Complex(ldexp(real(z), e), ldexp(imag(z), e))
end

# returns the exponent e clamped to [-E, E] with E = 3/4 typemax(Clong),
# as a Clong.  2^(+-E) overflows (underflows) in all floating-point
# types, including BigFloat, whose exponent range is about +-2^62 (+-2^30
# on Windows, where Clong has 32 bits), also if multiplied by a number of
# order 1.  For other integer types ldexp(::BigFloat, e) calculates
# x*exp2(e), which is NaN for x = 0 and huge e.
sat_exp(e::Integer) = Clong(clamp(e, -3*(typemax(Clong)÷4), 3*(typemax(Clong)÷4)))

# returns Li(n,x) using the Taylor series expansion of Li(n,x)
# for |x| < 1:
#
# Li(n,x) = sum(k=1:Inf, x^k/k^n)
function li_series_taylor(n::Integer, z::ComplexOrReal)
    sum = z
    zn = z
    ez = 0 # z^k = zn*2^ez
    nconst = 0 # number of subsequent terms that did not change the sum

    for k in 2:max_n(typeof(n))
        if n < 0 && issimplefloat(real(z)) && maxabs(zn) < 2.0^-500
            # z^k underflows for n < 0 although z^k/k^n may be finite
            e = exponent(maxabs(zn))
            zn = ldexp_cr(zn, -e)
            ez += e
        end
        zn *= z
        kf = oftype(real(z), k)
        p = kf^n
        term = if n < 0 && issimplefloat(p) && (iszero(p) || issubnormal(p))
            # k^n underflows for n < 0 although z^k/k^n may be finite
            if ez + exponent(maxabs(zn)) - n*log2(kf) > 1100
                # z^k/k^n overflows (pow_scaled would be slow for large -n)
                ldexp_cr(zn, 4096)
            else
                (ps, ep) = pow_scaled(kf, n)
                ldexp_cr(zn/ps, ez - ep)
            end
        else
            ldexp_cr(zn/p, ez)
        end
        !isfinite(term) && return sum + term
        old_sum = sum
        sum += term
        # For z = ±i r, every second term has an exactly vanishing real
        # or imaginary part, so a single unchanged sum is not sufficient.
        if sum == old_sum
            nconst += 1
            nconst >= 2 && break
        else
            nconst = 0
        end
    end

    sum
end

# returns (p, e) with k^n = p*2^e for k > 0 and n < 0, where k^n may
# underflow.  Since k = c*2^b with 1/2 <= c < 1 is split exactly, c^n
# is as precise as k^n.
function pow_scaled(k::T, n::Integer) where T
    b = exponent(k) + 1
    c = ldexp(k, -b)
    p = one(T)
    e = b*n
    while n < 0
        j = max(n, -1000) # c^j <= 2^1000
        p *= c^j
        n -= j
        ep = exponent(p)
        p = ldexp(p, -ep)
        e += ep
    end
    (p, e)
end

maxabs(z::ComplexOrReal) = max(abs(real(z)), abs(imag(z)))

ldexp_cr(z::Complex, e::Integer) = ldexp_complex(z, e)
ldexp_cr(x::Real, e::Integer) = ldexp_nz(x, e)

# returns upper bound on iteration index
function max_n(::Type{T}) where T
    if T in (Int8, Int16, Int32, Int64, Int128)
        typemax(promote_type(T, Int64))
    else
        typemax(Int64)
    end
end
