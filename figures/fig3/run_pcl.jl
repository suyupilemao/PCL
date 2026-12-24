include(joinpath(@__DIR__, "..", "..", "src", "pcl_fixed_g.jl"))
output = isempty(ARGS) ? (@__DIR__) : mkpath(only(ARGS))
expn, etal, etar = (read_coefficients(joinpath(@__DIR__, name * ".dat"))
                     for name in ("expn", "etal", "etar"))
for lambda in (0.1, 0.5, 1.0, 1.5)
    for dt in (0.00125, 0.0025)
        main(;expn, etal, etar, lmax=8, lamd=lambda, alph=1.0,
             dt, tf=50.0,
             outfile=joinpath(output, "pcl-lambda$(lambda)-dt$(dt).dat"))
    end
end
