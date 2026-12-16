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
    l = bernoulli_lock()
    lock(l)
    try
        j > length(BERNOULLI_RATIOS) && extend_bernoulli_ratios!(BERNOULLI_RATIOS, max(j, 16))
        BERNOULLI_RATIOS[j]
    finally
        unlock(l)
    end
end

# extends c with c[n] = B(2n)/(2n)! up to n = nmax, using
#
# c[n] = 1/(4^n (2n)!) - sum(j=0:n-1, c[j]/(4^(n-j) (2(n-j)+1)!)),
#
# with c[0] = 1, which follows from (x/2) coth(x/2) = sum(n=0:Inf,
# c[n] x^(2n)) and (x/2) coth(x/2) sinh(x/2)/(x/2) = cosh(x/2)
function extend_bernoulli_ratios!(c::Vector{Rational{BigInt}}, nmax::Integer)
    for n in (length(c) + 1):nmax
        cn = 1//(big(4)^n*factorial(big(2*n)))
        cn -= 1//(big(4)^n*factorial(big(2*n + 1))) # j = 0
        for j in 1:(n - 1)
            cn -= c[j]//(big(4)^(n - j)*factorial(big(2*(n - j) + 1)))
        end
        push!(c, cn)
    end
    c
end
