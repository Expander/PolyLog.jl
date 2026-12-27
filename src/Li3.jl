# Re[Li3(x)] for x in [-1,0]
#
# Li3(x) = x + x^2 r(x),
#
# where r(x) = sum(k=0:Inf, x^k/(k+2)^3) is approximated by a minimax
# rational function (relative error < 6e-17).  Rounding errors of r(x)
# are suppressed by x^2 r(x)/Li3(x), i.e. by a factor < 1/8.
function reli3_neg(x::Float64)::Float64
    cp = (
        1.2499999999999999306e-01, -2.5069603455307521538e-01,
        1.7200045145613093366e-01, -4.6722261000298195351e-02,
        4.1806050560253603072e-03, -2.7827403521299823861e-05,
       -5.0098662451527069667e-07
    )
    cq = (
        1.0000000000000000000e+00, -2.3018645727208760267e+00,
        1.9330375591233206914e+00, -7.2279688574627039877e-01,
        1.1625948186892512308e-01, -6.1040341339655174504e-03
    )

    x2 = x*x
    x4 = x2*x2

    p = cp[1] + x * cp[2] + x2 * (cp[3] + x * cp[4]) +
        x4 * (cp[5] + x * cp[6] + x2 * cp[7])
    q = cq[1] + x * cq[2] + x2 * (cq[3] + x * cq[4]) +
        x4 * (cq[5] + x * cq[6])

    x + x2*(p/q)
end

# Re[Li3(x)] for x in [0,1/2]
#
# Li3(x) = x + x^2 r(x), see reli3_neg, where r(x) is approximated in
# t = x - 1/4 (relative error < 4e-17)
function reli3_pos(x::Float64)::Float64
    cp = (
        1.3538233274517288559e-01, -4.0828894330640951331e-01,
        4.3311930185455826945e-01, -1.8926191991595628703e-01,
        2.9030498769830590150e-02, -4.5152425906264277425e-04,
       -1.4725702770099173446e-05
    )
    cq = (
        1.0000000000000000000e+00, -3.3608460824526326566e+00,
        4.1817642125226777687e+00, -2.3589869998673424387e+00,
        5.8525342764096621518e-01, -4.8680324294135753124e-02
    )

    t = x - 0.25
    t2 = t*t
    t4 = t2*t2

    p = cp[1] + t * cp[2] + t2 * (cp[3] + t * cp[4]) +
        t4 * (cp[5] + t * cp[6] + t2 * cp[7])
    q = cq[1] + t * cq[2] + t2 * (cq[3] + t * cq[4]) +
        t4 * (cq[5] + t * cq[6])

    x + x*x*(p/q)
end

"""
    reli3(x::Real)

Returns the real trilogarithm ``\\Re[\\operatorname{Li}_3(x)]`` of a
real number ``x`` of type `Real`.

For ``x`` of type `Float16`, `Float32` or `Float64` the implementation
is an adaptation of
[[arXiv:2308.11619](https://arxiv.org/abs/2308.11619)].
For ``x`` of a type other than `Float16`, `Float32` or `Float64`,
e.g. `BigFloat`, the general function [`reli`](@ref) is called as
`reli(3, x)`.

Author: Alexander Voigt

License: MIT

# Example
```jldoctest; setup = :(using PolyLog)
julia> reli3(1.0)
1.2020569031595942
```
"""
reli3(x::Real) = _reli3(float(x))

_reli3(x::Float16) = oftype(x, _reli3(Float32(x)))

_reli3(x::Float32) = oftype(x, _reli3(Float64(x)))

# other floating point types, e.g. BigFloat
_reli3(x::Real) = reli(3, x)

function _reli3(x::Float64)::Float64
    isinf(x) && return -Inf

    # transformation to [-1,0] and [0,1/2]
    if x < -1.0
        l = log(-x)
        reli3_neg(inv(x)) - l*(ZETA2_F64 + 1/6*l*l)
    elseif x == -1.0
        -0.75*ZETA3_F64
    elseif x < 0.0
        reli3_neg(x)
    elseif iszero(x)
        x
    elseif x < 0.5
        reli3_pos(x)
    elseif x == 0.5
        return 0.53721319360804020
    elseif x < 1.0
        l = log(x)
        -reli3_neg(1.0 - inv(x)) - reli3_pos(1.0 - x) + ZETA3_F64 + l*(ZETA2_F64 + l*(-0.5*log1p(-x) + 1/6*l))
    elseif x == 1.0
        ZETA3_F64
    elseif x < 2.0
        l = log(x)
        -reli3_neg(1.0 - x) - reli3_pos(1.0 - inv(x)) + ZETA3_F64 + l*(ZETA2_F64 + l*(-0.5*log(x - 1.0) + 1/6*l))
    else # x >= 2.0
        l = log(x)
        reli3_pos(inv(x)) + l*(2*ZETA2_F64 - 1/6*l*l)
    end
end

"""
    li3(z::Complex)

Returns the complex trilogarithm ``\\operatorname{Li}_3(z)`` of a
complex number ``z`` of type `Complex`.

The function has a branch cut along the real axis for ``z > 1``.  On
the cut, i.e. if the imaginary part of ``z`` is zero, the value below
the cut,
``\\lim_{\\varepsilon\\to 0^+}\\operatorname{Li}_3(z - i\\varepsilon)``,
is returned, independent of the sign of the zero.

If only real arguments ``z\\in\\mathbb{R}`` are considered and one is
interested only in the real part of the trilogarithm,
``\\Re[\\operatorname{Li}_3(z)]``, refer to the function
[`reli3`](@ref), which may be a faster alternative.

For ``z`` of a complex type other than `ComplexF16`, `ComplexF32` or
`ComplexF64`, e.g. `Complex{BigFloat}`, the general function
[`li`](@ref) is called as `li(3, z)`.

See also [`reli3`](@ref).

Author: Alexander Voigt

License: MIT

# Example
```jldoctest; setup = :(using PolyLog)
julia> li3(1.0 + 1.0im)
0.8711588834109381 + 1.267083441888924im
```
"""
li3(z::Complex) = _li3(float(z))

li3(z::Real) = li3(Complex(z))

_li3(z::ComplexF16) = oftype(z, _li3(ComplexF32(z)))

_li3(z::ComplexF32) = oftype(z, _li3(ComplexF64(z)))

# other floating point types, e.g. BigFloat
_li3(z::Complex) = li(3, z)

function _li3(z::ComplexF64)::ComplexF64
    isnan(z) && return oftype(z, NaN)
    isinf(z) && return oftype(z, -Inf)

    if iszero(imag(z))
        if real(z) <= 1.0
            Complex(reli3(real(z)), imag(z))
        else
            Complex(reli3(real(z)), -0.5*pi*log(real(z))^2)
        end
    else # Im(z) != 0
        u = log(z)

        if abs2(u) < 1.0
            C = (
                -3.4722222222222222e-03, 1.1574074074074074e-05,
                -9.8418997228521038e-08, 1.1482216343327454e-09,
                -1.5815724990809166e-11, 2.4195009792525152e-13,
                -3.9828977769894877e-15
            )

            u2 = u*u
            u4 = u2*u2
            u8 = u4*u4
            c0 = ZETA3_F64 + u*(ZETA2_F64 - 1/12*u2)
            # log (not clog), because Im(u) may be a signed zero when
            # Im(log(z)) underflows; its sign is the side of the branch cut
            c1 = 0.25*(3.0 - 2.0*log(-u))

            c0 +
            c1*u2 +
            u4*(C[1] + u2*C[2]) +
            u8*(C[3] + u2*C[4] + u4*(C[5] + u2*C[6])) +
            u8*u8*C[7]
        else
            B = (
                1.0, -3.0/8.0, 17.0/216.0, -5.0/576.0,
                1.2962962962962963e-04,  8.1018518518518519e-05,
               -3.4193571608537595e-06, -1.3286564625850340e-06,
                8.6608717561098513e-08,  2.5260875955320400e-08,
               -2.1446944683640648e-09, -5.1401106220129789e-10,
                5.2495821146008294e-11,  1.0887754406636318e-11,
               -1.2779396094493695e-12, -2.3698241773087452e-13,
                3.1043578879654623e-14,  5.2617586299125061e-15,
               -7.5384795499492653e-16, -1.1862322577752286e-16
            )

            (u, rest) = if real(u) <= 0.0 # |z| <= 1
                (_li1(z), 0.0 + 0.0im)
            else # |z| > 1
                # angle(-z) is precise for z close to the negative real
                # axis, in contrast to angle(z) +- pi
                lmz = Complex(real(u), angle(-z)) # log(-z)
                (_li1(inv(z)), -lmz*(1/6*lmz*lmz + ZETA2_F64))
            end

            u2 = u*u
            u4 = u2*u2
            u8 = u4*u4

            rest +
            u*B[1] +
            u2*(B[2] + u*B[3]) +
            u4*(B[4] + u*B[5] + u2*(B[6] + u*B[7])) +
            u8*(B[8] + u*B[9] + u2*(B[10] + u*B[11]) +
            u4*(B[12] + u*B[13] + u2*(B[14] + u*B[15]))) +
            u8*u8*(B[16] + u*B[17] + u2*(B[18] + u*B[19] + u2*B[20]))
        end
    end
end
