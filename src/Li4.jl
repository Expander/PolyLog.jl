# Re[Li4(x)] for x in [-1,0]
#
# Li4(x) = x + x^2 r(x),
#
# where r(x) = sum(k=0:Inf, x^k/(k+2)^4) is approximated by a minimax
# rational function (relative error < 5e-16).  Rounding errors of r(x)
# are suppressed by x^2 r(x)/Li4(x), i.e. by a factor < 1/16.
function reli4_neg(x::Float64)::Float64
    cp = (
        6.2499999999999972065e-02, -1.0686908701277330730e-01,
        6.0516754631061647226e-02, -1.2889654241953000610e-02,
        8.2441557163446311462e-04, -3.1357126500797164758e-06
    )
    cq = (
        1.0000000000000000000e+00, -1.9074362564017578535e+00,
        1.2825456062334927465e+00, -3.6596204365718620370e-01,
        4.1805038391488714159e-02, -1.3837795646912838752e-03
    )

    x2 = x*x
    x4 = x2*x2

    p = cp[1] + x * cp[2] + x2 * (cp[3] + x * cp[4]) +
        x4 * (cp[5] + x * cp[6])
    q = cq[1] + x * cq[2] + x2 * (cq[3] + x * cq[4]) +
        x4 * (cq[5] + x * cq[6])

    x + x2*(p/q)
end

# Re[Li4(x)] for x in [0,4/10]
#
# Li4(x) = x + x^2 r(x), see reli4_neg (relative error of r(x) < 4e-16)
function reli4_half(x::Float64)::Float64
    cp = (
        6.2499999999999979052e-02, -1.0962952333834606969e-01,
        6.1204273379354408303e-02, -1.1296449939540642945e-02,
        2.8551925458630197948e-04,  8.8675491605137769100e-06
    )
    cq = (
        1.0000000000000000000e+00, -1.9516032376112071694e+00,
        1.3022702481753552611e+00, -3.4160656448198333697e-01,
        2.8269624828559376106e-02
    )

    x2 = x*x
    x4 = x2*x2

    p = cp[1] + x * cp[2] + x2 * (cp[3] + x * cp[4]) +
        x4 * (cp[5] + x * cp[6])
    q = cq[1] + x * cq[2] + x2 * (cq[3] + x * cq[4]) +
        x4 * cq[5]

    x + x2*(p/q)
end

# Re[Li4(x)] for x in [4/10,8/10]
#
# Li4(x) = x + x^2/16 + x^3/81 + x^4 r(x),
#
# where r(x) = sum(k=0:Inf, x^k/(k+4)^4) is approximated by a minimax
# rational function in t = x - 6/10 (relative error < 3e-15).
function reli4_mid(x::Float64)::Float64
    cp = (
        5.2855157175714416809e-03, -2.8592392566481265870e-02,
        5.4269554564640803962e-02, -4.2159089954583624238e-02,
        1.1183137453472442868e-02, -1.4232358269389524977e-04,
       -1.1989031666083234748e-05
    )
    cq = (
        1.0000000000000000000e+00, -6.0482638336166774096e+00,
        1.3595804616070020998e+01, -1.3968196534199915249e+01,
        6.4146953887124915639e+00, -1.0209822037629505687e+00
    )

    t = x - 0.6
    t2 = t*t
    t4 = t2*t2

    p = cp[1] + t * cp[2] + t2 * (cp[3] + t * cp[4]) +
        t4 * (cp[5] + t * cp[6] + t2 * cp[7])
    q = cq[1] + t * cq[2] + t2 * (cq[3] + t * cq[4]) +
        t4 * (cq[5] + t * cq[6])

    x*(1 + x*(1/16 + x*(1/81 + x*(p/q))))
end

# Re[Li4(x)] for x in [8/10,1]
function reli4_one(x::Float64)::Float64
    l = log(x)
    l2 = l*l

    ZETA4_F64 +
    l*(ZETA3_F64 +
    l*(ZETA2_F64/2 +
    l*(11/36 - 1/6*log(-l) +
    l*(-1/48 +
    l*(-1/1440 +
    l2*(1/604800 - 1/91445760*l2))))))
end

"""
    reli4(x::Real)

Returns the real 4th order polylogarithm
``\\Re[\\operatorname{Li}_4(x)]`` of a real number ``x`` of type
`Real`.

For ``x`` of a type other than `Float16`, `Float32` or `Float64`,
e.g. `BigFloat`, the general function [`reli`](@ref) is called as
`reli(4, x)`.

Author: Alexander Voigt

License: MIT

# Example
```jldoctest; setup = :(using PolyLog)
julia> reli4(1.0)
1.0823232337111381
```
"""
reli4(x::Real) = _reli4(float(x))

_reli4(x::Float16) = oftype(x, _reli4(Float32(x)))

_reli4(x::Float32) = oftype(x, _reli4(Float64(x)))

# other floating point types, e.g. BigFloat
_reli4(x::Real) = reli(4, x)

function _reli4(x::Float64)::Float64
    isinf(x) && return -Inf

    # transform to [-1,1]
    (x, rest, sgn) = if x < -1.0
        l = log(-x)^2
        (inv(x), -7/4*ZETA4_F64 + l*(-ZETA2_F64/2 - 1/24*l), -1.0)
    elseif x == -1.0
        return -7/8*ZETA4_F64
    elseif x < 1.0
        (x, 0.0, 1.0)
    elseif x == 1.0
        return ZETA4_F64
    else # x > 1.0
        l = log(x)^2
        (inv(x), 2*ZETA4_F64 + l*(ZETA2_F64 - 1/24*l), -1.0)
    end

    if x < 0.0
        rest + sgn*reli4_neg(x)
    elseif iszero(x)
        x
    elseif x < 0.4
        rest + sgn*reli4_half(x)
    elseif x < 0.8
        rest + sgn*reli4_mid(x)
    else # x <= 1.0
        rest + sgn*reli4_one(x)
    end
end

"""
    li4(z::Complex)

Returns the complex 4th order polylogarithm
``\\operatorname{Li}_4(z)`` of a complex number ``z`` of type
`Complex`.

The function has a branch cut along the real axis for ``z > 1``.  On
the cut, i.e. if the imaginary part of ``z`` is zero, the value below
the cut,
``\\lim_{\\varepsilon\\to 0^+}\\operatorname{Li}_4(z - i\\varepsilon)``,
is returned, independent of the sign of the zero.

If only real arguments ``z\\in\\mathbb{R}`` are considered and one is
interested only in the real part of the 4th order polylogarithm,
``\\Re[\\operatorname{Li}_4(z)]``, refer to the function
[`reli4`](@ref), which may be a faster alternative.

For ``z`` of a complex type other than `ComplexF16`, `ComplexF32` or
`ComplexF64`, e.g. `Complex{BigFloat}`, the general function
[`li`](@ref) is called as `li(4, z)`.

See also [`reli4`](@ref).

Author: Alexander Voigt

License: MIT

# Example
```jldoctest; setup = :(using PolyLog)
julia> li4(1.0 + 1.0im)
0.9593189135784194 + 1.138039196676983im
```
"""
li4(z::Complex) = _li4(float(z))

li4(z::Real) = li4(Complex(z))

_li4(z::ComplexF16) = oftype(z, _li4(ComplexF32(z)))

_li4(z::ComplexF32) = oftype(z, _li4(ComplexF64(z)))

# other floating point types, e.g. BigFloat
_li4(z::Complex) = li(4, z)

function _li4(z::ComplexF64)::ComplexF64
    isnan(z) && return oftype(z, NaN)
    isinf(z) && return oftype(z, -Inf)

    if iszero(imag(z))
        if real(z) <= 1.0
            Complex(reli4(real(z)), imag(z))
        else
            Complex(reli4(real(z)), -pi/6*log(real(z))^3)
        end
    else
        u = log(z)

        if abs2(u) < 1.0
            C = (
                -6.9444444444444444e-04, 1.6534391534391534e-06,
                -1.0935444136502338e-08, 1.0438378493934049e-10,
                -1.2165942300622435e-12, 1.6130006528350101e-14,
                -2.3428810452879340e-16
            )

            u2 = u*u
            u4 = u2*u2
            u8 = u4*u4
            c1 = ZETA3_F64
            c2 = 0.82246703342411322
            # log (not clog), because Im(u) may be a signed zero when
            # Im(log(z)) underflows; its sign is the side of the branch cut
            c3 = 1/6*(11/6 - log(-u))
            c4 = -1/48

            ZETA4_F64 + u2*(c2 + u2*c4) + u*(
                c1 +
                c3*u2 +
                u4*(C[1] + u2*C[2]) +
                u8*(C[3] + u2*C[4] + u4*(C[5] + u2*C[6])) +
                u8*u8*C[7]
            )
        else
            B = (
                1.0                   , -7.0/16.0              ,
                1.1651234567901235e-01, -1.9820601851851852e-02,
                1.9279320987654321e-03, -3.1057098765432099e-05,
               -1.5624009114857835e-05,  8.4851235467732066e-07,
                2.2909616603189711e-07, -2.1832614218526917e-08,
               -3.8828248791720156e-09,  5.4462921032203321e-10,
                6.9608052106827254e-11, -1.3375737686445215e-11,
               -1.2784852685266572e-12,  3.2605628580248922e-13,
                2.3647571168618257e-14, -7.9231351220311617e-15,
               -4.3452915709984186e-16,  1.9236270062535920e-16
            )

            (u, rest, sgn) = if real(u) <= 0.0 # |z| <= 1
                (_li1(z), 0.0 + 0.0im, 1.0)
            elseif real(z) > 0.0 # |z| > 1
                # inversion formula in terms of u = log(z), where only the
                # last term is discontinuous on the branch cut
                u2 = u*u
                jump = copysign(pi/6, imag(z))*u*u2
                (_li1(inv(z)), 2*ZETA4_F64 + u2*(ZETA2_F64 - 1/24*u2) + jump*im, -1.0)
            else # |z| > 1
                # angle(-z) is precise for z close to the negative real axis
                lmz = Complex(real(u), angle(-z)) # log(-z)
                lmz2 = lmz*lmz
                (_li1(inv(z)), -7/4*ZETA4_F64 + lmz2*(-0.5*ZETA2_F64 - 1/24*lmz2), -1.0)
            end

            u2 = u*u
            u4 = u2*u2
            u8 = u4*u4

            rest + sgn*(
                u*B[1] +
                u2*(B[2] + u*B[3]) +
                u4*(B[4] + u*B[5] + u2*(B[6] + u*B[7])) +
                u8*(B[8] + u*B[9] + u2*(B[10] + u*B[11]) +
                u4*(B[12] + u*B[13] + u2*(B[14] + u*B[15]))) +
                u8*u8*(B[16] + u*B[17] + u2*(B[18] + u*B[19] + u2*B[20]))
            )
        end
    end
end
