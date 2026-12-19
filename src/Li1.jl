"""
    reli1(x::Real)

Returns the real part of the 1st order polylogarithm
``\\Re[\\operatorname{Li}_1(x)] = -\\Re[\\ln(1 - z)]`` of a real number
``x`` of type `Real`.

Author: Alexander Voigt

License: MIT

# Example
```jldoctest; setup = :(using PolyLog)
julia> reli1(0.5)
0.6931471805599453

julia> reli1(BigFloat("0.5"))
0.6931471805599453094172321214581765680755001343602552541206800094933936219696955
```
"""
reli1(x::Real) = _reli1(float(x))

function _reli1(x::Real)
    if x == zero(x)
        x
    elseif x < one(x)
        -log1p(-x)
    elseif x == one(x)
        oftype(x, Inf)
    else # x > 1
        -log(x - one(x))
    end
end

"""
    li1(z::Complex)

Returns the complex 1st order polylogarithm
``\\operatorname{Li}_1(z) = -\\ln(1 - z)`` of a complex number
``z`` of type `Complex`.

The function has a branch cut along the real axis for ``z > 1``.  On
the cut, i.e. if the imaginary part of ``z`` is zero, the value below
the cut,
``\\lim_{\\varepsilon\\to 0^+}\\operatorname{Li}_1(z - i\\varepsilon)``,
is returned, independent of the sign of the zero.

If only real arguments ``z\\in\\mathbb{R}`` are considered and one is
interested only in the real part, ``\\Re[\\operatorname{Li}_1(z)]``,
refer to the function [`reli1`](@ref), which may be a faster
alternative.

See also [`reli1`](@ref).

Author: Alexander Voigt

License: MIT

# Example
```jldoctest; setup = :(using PolyLog)
julia> li1(1.0 + 1.0im)
-0.0 + 1.5707963267948966im

julia> li1(BigFloat("1.0") + 1im)
-0.0 + 1.570796326794896619231321691639751442098584699687552910487472296153908203143099im
```
"""
li1(z::Complex) = _li1(float(z))

_li1(z::ComplexF16) = oftype(z, _li1(ComplexF32(z)))

_li1(z::ComplexF32) = oftype(z, _li1(ComplexF64(z)))

# The real and imaginary part are calculated separately, such that both
# are precise even if one of them is much smaller than the other.
function _li1(z::Complex)
    isnan(z) && return oftype(z, NaN)
    isinf(z) && return oftype(z, -Inf)

    (x, y) = reim(z)

    if iszero(y)
        # x <= 1: keep the sign of imag(z), x > 1: value below the cut
        Complex(_reli1(x), x <= one(x) ? y : -oftype(x, pi))
    else
        Complex(-log_abs_1m(x, y), atan(y, one(x) - x))
    end
end

# returns ln(|1 - z|) for finite z = x + i y
function log_abs_1m(x::T, y::T) where T
    a = one(x) - x
    r2 = a*a + y*y

    if 1/2 < r2 < 3
        # |1 - z|^2 - 1 = x (x - 2) + y^2 may be close to 0, so the
        # rounding errors dd, dp, dq, ds of d = x - 2, p = x d, q = y^2
        # and s = p + q are taken into account to first order
        d = x - 2
        b = d - x
        dd = (x - (d - b)) - (2 + b)
        p = x*d
        dp = fma(x, d, -p)
        q = y*y
        dq = fma(y, y, -q)
        s = p + q
        c = s - p
        ds = (p - (s - c)) + (q - c)
        log1p(s + (ds + dp + dq + x*dd))/2
    else
        h = hypot(a, y)
        # h may overflow although z is finite
        isfinite(h) ? log(h) : log(hypot(a/2, y/2)) + log(oftype(x, 2))
    end
end

li1(z::Real) = li1(Complex(z))
