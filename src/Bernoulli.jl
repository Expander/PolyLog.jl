# Cache of the exact ratios B(2j)/(2j)!, j = 1, 2, ..., where B(n) are
# the Bernoulli numbers.  The ratios do not depend on the floating
# point precision.  The cache is grown on demand.  Every access is
# guarded by a lock, because growing the vector may move its
# elements in memory while another thread reads them.
const BERNOULLI_RATIOS = Rational{BigInt}[]

@static if VERSION >= v"1.3"
    # ReentrantLock is thread-safe since Julia 1.3
    const BERNOULLI_LOCK = ReentrantLock()
    bernoulli_lock() = BERNOULLI_LOCK
else
    # Threads.Mutex wraps a native (libuv) mutex, which must not be
    # stored in the precompilation cache.  It is therefore created at
    # load time in init_bernoulli_cache().
    const BERNOULLI_LOCK = Ref{Threads.Mutex}()
    bernoulli_lock() = BERNOULLI_LOCK[]
end

# initializes the lock and the cache when the module is loaded, see
# __init__ in PolyLog.jl
function init_bernoulli_cache()
    @static if VERSION < v"1.3"
        BERNOULLI_LOCK[] = Threads.Mutex()
    end
    # BigInts are backed by native memory as well: never take them
    # over from the precompilation cache
    empty!(BERNOULLI_RATIOS)
    nothing
end

# returns B(2j)/(2j)! for j >= 1 as an exact rational number
function bernoulli_ratio(j::Integer)::Rational{BigInt}
    j < 1 && throw(DomainError(j, "bernoulli_ratio requires j >= 1"))
    lock(bernoulli_lock()) do
        # at least double the size, because all tangent numbers are
        # recalculated
        len = length(BERNOULLI_RATIOS)
        j > len && extend_bernoulli_ratios!(BERNOULLI_RATIOS, max(j, 2*len, 16))
        BERNOULLI_RATIOS[j]
    end
end

# extends c with c[j] = B(2j)/(2j)! up to j = nmax, using
#
# B(2j)/(2j)! = (-1)^(j+1) T(j)/(4^j (4^j - 1) (2j - 1)!)
#
# where T(j) are the tangent numbers
function extend_bernoulli_ratios!(c::Vector{Rational{BigInt}}, nmax::Integer)
    length(c) >= nmax && return c
    t = tangent_numbers(nmax)
    for j in (length(c) + 1):nmax
        p = big(4)^j
        push!(c, (isodd(j) ? t[j] : -t[j])//(p*(p - 1)*factorial(big(2*j - 1))))
    end
    c
end

# returns the tangent numbers T(1),...,T(n) for n >= 1, defined by
# tan(x) = sum(j=1:Inf, T(j) x^(2j-1)/(2j-1)!), using the in-place
# algorithm from [R.P. Brent, D. Harvey, Fast computation of Bernoulli,
# Tangent and Secant numbers, arXiv:1108.0286], which needs O(n^2)
# integer operations
function tangent_numbers(n::Integer)::Vector{BigInt}
    t = Vector{BigInt}(undef, n)
    t[1] = big(1)
    for k in 2:n
        t[k] = (k - 1)*t[k - 1]
    end
    for k in 2:n
        for j in k:n
            t[j] = (j - k)*t[j - 1] + (j - k + 2)*t[j]
        end
    end
    t
end
