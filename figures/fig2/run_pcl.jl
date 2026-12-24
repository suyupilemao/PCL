include(joinpath(@__DIR__, "..", "..", "src", "pcl_fixed_g.jl"))
output = isempty(ARGS) ? (@__DIR__) : mkpath(only(ARGS))
expn, etal, etar = (read_coefficients(joinpath(@__DIR__, name * ".dat"))
                     for name in ("expn", "etal", "etar"))
main(;expn, etal, etar, lmax=6, lamd=0.8, alph=1.0,
     dt=0.00125, tf=50.0, outfile=joinpath(output, "pcl.dat"))
