module PolyLog

include("Types.jl")
include("Bernoulli.jl")
include("Constants.jl")
include("Digamma.jl")
include("Eta.jl")
include("Factorial.jl")
include("Harmonic.jl")
include("Li0.jl")
include("Li1.jl")
include("Li2.jl")
include("Li3.jl")
include("Li4.jl")
include("Li5.jl")
include("Li6.jl")
include("Li.jl")
include("ExpSum.jl")
include("Log.jl")
include("Missing.jl")
include("Zeta.jl")

__init__() = init_bernoulli_cache()

export li0
export li1
export li2
export li3
export li4
export li5
export li6
export li

export reli1
export reli2
export reli3
export reli4
export reli

end
