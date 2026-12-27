# approximation of Re[Li2(x)] for x in [0, 1/2]
#
# Li2(x) = x + x^2/4 + x^3 r(x),
#
# where r(x) = sum(k=0:Inf, x^k/(k+3)^2) is approximated by a minimax
# rational function in t = x - 1/4 (relative error < 1e-16).  Rounding
# errors of r(x) are suppressed by x^3 r(x)/Li2(x) < 1/25.
function reli2_approx(x::Float64)::Float64
    cp = (
        1.2976890129488684703e-01, -4.1684619639932891469e-01,
        4.7160167378154774774e-01, -2.1885744569765170665e-01,
        3.4423734409183559961e-02, -1.2129938270977557763e-04,
       -7.3386712860088045758e-06
    )
    cq = (
        1.0000000000000000000e+00, -3.9010111318292423053e+00,
        5.7668291594914818607e+00, -3.9881452935062684472e+00,
        1.2678735917089531288e+00, -1.4446171885217826361e-01
    )

    t = x - 0.25
    t2 = t*t
    t4 = t2*t2

    p = cp[1] + t * cp[2] + t2 * (cp[3] + t * cp[4]) +
        t4 * (cp[5] + t * cp[6] + t2 * cp[7])
    q = cq[1] + t * cq[2] + t2 * (cq[3] + t * cq[4]) +
        t4 * (cq[5] + t * cq[6])

    x + x*x*(1/4 + x*(p/q))
end


# approximation of Re[Li2(x)] for x in [0, 1/2] for other floating
# point types, e.g. BigFloat
function reli2_approx(x::T)::T where T
    sum = x
    xn = x*x

    for k in 2:typemax(Int64)
        term = xn/oftype(x, k)^2
        !isfinite(term) && break
        old_sum = sum
        sum += term
        sum == old_sum && break
        xn *= x
    end

    sum
end


# series expansion of Li2(z) for |z| <= 1 and Re(z) <= 0.5
# in terms of u = -log(1-z), precise for |u| <= 1.05
function li2_approx(u::ComplexF64)::ComplexF64
    B = (
        - 1.0/4,
          1.0/36,
        - 1.0/3600,
          1.0/211680,
        - 1.0/10886400,
          1.0/526901760,
        - 4.0647616451442255e-11,
          8.9216910204564526e-13,
        - 1.9939295860721076e-14,
          4.5189800296199182e-16
    )

    u2 = u*u
    u4 = u2*u2

    u +
    u2*(B[1] +
    u *(B[2] +
    u2*(
        B[3] +
        u2*B[4] +
        u4*(B[5] + u2*B[6]) +
        u4*u4*(B[7] + u2*B[8] + u4*(B[9] + u2*B[10]))
    )))
end


# series expansion of Li2(z) in terms of u = -log(1-z) for |u| <= 2,
# including terms up to u^31 (truncation error < 1e-17 for |u| <= 2)
function li2_approx_wide(u::ComplexF64)::ComplexF64
    B = (
        - 1.0/4,
          1.0/36,
        - 1.0/3600,
          1.0/211680,
        - 1.0/10886400,
          1.0/526901760,
        - 4.0647616451442255e-11,
          8.9216910204564526e-13,
        - 1.9939295860721076e-14,
          4.5189800296199182e-16,
        - 1.0356517612181247e-17,
          2.3952186210261867e-19,
        - 5.5817858743250093e-21,
          1.3091507554183213e-22,
        - 3.0874198024267403e-24,
          7.3159756527022034e-26
    )

    u2 = u*u
    u4 = u2*u2
    u8 = u4*u4

    u +
    u2*(B[1] +
    u *(B[2] +
    u2*(
        B[3] +
        u2*B[4] +
        u4*(B[5] + u2*B[6]) +
        u8*(B[7] + u2*B[8] + u4*(B[9] + u2*B[10])) +
        u8*u8*(B[11] + u2*B[12] + u4*(B[13] + u2*B[14]) + u8*(B[15] + u2*B[16]))
    )))
end


# series expansion of Li2(z) for |z| <= 1 and Re(z) <= 0.5
# in terms of u = -log(1-z) for other complex types, e.g. Complex{BigFloat}:
#
# Li2(z) = u - u^2/4 + sum(n=1:Inf, B(2n)/(2n)! u^(2n+1)/(2n+1)),
#
# where B(2n) are the Bernoulli numbers
function li2_approx(u::Complex{T})::Complex{T} where T
    u2 = u*u
    p = u*u2 # u^(2n+1)
    sum = zero(u)

    for n in 1:typemax(Int64)
        c = bernoulli_ratio(n)
        old_sum = sum
        sum += p*(T(numerator(c))/(T(denominator(c))*(2*n + 1)))
        sum == old_sum && break
        p *= u2
    end

    u - u2/4 + sum
end


"""
    reli2(x::Real)

Returns the real dilogarithm ``\\Re[\\operatorname{Li}_2(x)]`` of a
real number ``x`` of type `Real`.

For ``x`` of type `Float16`, `Float32` or `Float64` the implementation
is an adaptation of
[[arXiv:2201.01678](https://arxiv.org/abs/2201.01678)].

Author: Alexander Voigt

License: MIT

# Example
```jldoctest; setup = :(using PolyLog)
julia> reli2(1.0)
1.6449340668482264

julia> reli2(BigFloat("1.0"))
1.644934066848226436472415166646025189218949901206798437735558229370007470403202
```
"""
reli2(x::Real) = _reli2(float(x))

_reli2(x::Float16) = oftype(x, _reli2(Float32(x)))

_reli2(x::Float32) = oftype(x, _reli2(Float64(x)))

# for BigFloat the series of reli2_approx are summed with guard bits,
# such that the rounding errors of the many terms do not accumulate
function _reli2(x::BigFloat)
    li2 = setprecision(() -> reli2_impl(x), BigFloat, precision(BigFloat) + 8)
    li2*one(BigFloat) # round to working precision
end

_reli2(x::Real) = reli2_impl(x)

function reli2_impl(x::T)::T where T
    isinf(x) && return oftype(x, -Inf)

    # transform to [0, 1/2]
    if x < -one(x)
        l = log(one(x) - x)
        reli2_approx(inv(one(x) - x)) - zeta2(typeof(x)) + l*(one(x)/2*l - log(-x))
    elseif x == -one(x)
        -one(x)/2*zeta2(typeof(x))
    elseif x < zero(x)
        -reli2_approx(x/(x - one(x))) - one(x)/2*log1p(-x)^2
    elseif iszero(x)
        x
    elseif x < one(x)/2
        reli2_approx(x)
    elseif x == one(x)/2
        oftype(x, pi)^2/12 - log(oftype(x, 2))^2/2
    elseif x < one(x)
        -reli2_approx(one(x) - x) + zeta2(typeof(x)) - log(x)*log1p(-x)
    elseif x == one(x)
        zeta2(typeof(x))
    elseif x < 2*one(x)
        l = log(x)
        reli2_approx(one(x) - inv(x)) + zeta2(typeof(x)) - l*(log(one(x) - inv(x)) + one(x)/2*l)
    else
        -reli2_approx(inv(x)) + 2*zeta2(typeof(x)) - one(x)/2*log(x)^2
    end
end


"""
    li2(z::Complex)

Returns the complex dilogarithm ``\\operatorname{Li}_2(z)`` of a
complex number ``z`` of type `Complex`.

The function has a branch cut along the real axis for ``z > 1``.  On
the cut, i.e. if the imaginary part of ``z`` is zero, the value below
the cut,
``\\lim_{\\varepsilon\\to 0^+}\\operatorname{Li}_2(z - i\\varepsilon)``,
is returned, independent of the sign of the zero.

If only real arguments ``z\\in\\mathbb{R}`` are considered and one is
interested only in the real part of the dilogarithm,
``\\Re[\\operatorname{Li}_2(z)]``, refer to the function
[`reli2`](@ref), which may be a faster alternative.

See also [`reli2`](@ref).

Author: Alexander Voigt

License: MIT

# Example
```jldoctest; setup = :(using PolyLog)
julia> li2(1.0 + 1.0im)
0.6168502750680851 + 1.4603621167531196im

julia> li2(BigFloat(1) + 1im)
0.6168502750680849136771556874922594459571062129525494141508343360137528014012052 + 1.460362116753119547679775739491787597608795299373993707847946932920340157070418im
```
"""
li2(z::Complex) = _li2(float(z))

li2(z::Real) = li2(Complex(z))

_li2(z::ComplexF16) = oftype(z, _li2(ComplexF32(z)))

_li2(z::ComplexF32) = oftype(z, _li2(ComplexF64(z)))

# for BigFloat the series of li2_approx are summed with guard bits, see
# _reli2
function _li2(z::Complex{BigFloat})
    li2 = setprecision(() -> li2_impl(z), BigFloat, precision(BigFloat) + 8)
    li2*one(BigFloat) # round to working precision
end

_li2(z::Complex) = li2_impl(z)

function li2_impl(z::Complex{T})::Complex{T} where T
    isnan(z) && return oftype(z, NaN)
    isinf(z) && return oftype(z, -Inf)

    rz, iz = reim(z)

    if iszero(iz)
        if rz <= one(T)
            Complex(reli2(rz), iz)
        else # Re(z) > 1
            Complex(reli2(rz), -convert(T, pi)*log(rz))
        end
    else
        nz = abs2(z)

        if nz < eps(T)
            return z*(one(T) + one(T)/4*z)
        elseif issimplefloat(T)
            # the series in u is precise for |u| <= 2, also for |z| ~ 1
            # and Re(z) ~ 1/2, where the inversion formula below suffers
            # from cancellations
            # (|u| <= 2 requires |1 - z|^2 <= exp(4) ~ 54.6)
            if (one(T) - rz)^2 + iz^2 <= 54
                u = _li1(z)
                nu = abs2(u)
                nu <= 1.1 && return li2_approx(u)
                nu <= 4 && return li2_approx_wide(u)
            end
        elseif rz <= one(T)/2 && nz <= one(T)
            return li2_approx(_li1(z))
        end

        if rz > one(T)/2 && nz/2 <= rz # avoids overflow of 2*rz
            l = -clog(z)
            -li2_approx(l) - l*_li1(z) + zeta2(T)
        else # |z| > 1 and |z - 1| > 1
            -li2_approx(_li1(cinv(z))) - one(T)/2*clog(-z)^2 - zeta2(T)
        end
    end
end
