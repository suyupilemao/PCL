using LinearAlgebra

# Each W[n+1,s+1] collects all contractions from source occupation s to n.
function vertex(limit, z, eta)
    W = zeros(ComplexF64, limit+1, limit+1)
    for n in 0:limit, s in 0:limit
        # p contractions and r=s-n+p uncontracted factors, m=p+r.
        for p in max(0,n-s):n
            r = s-n+p
            W[n+1,s+1] += (z*eta)^p * Float64(binomial(big(n),p)) *
                            z^r / Float64(factorial(big(r)))
        end
    end
    W
end

# Contract one hierarchy axis at a time. The first four entries in each
# hierarchy block represent rho11, rho21, rho12, rho22 (Julia column order).
function contract!(dest, src, tables, scratch)
    current = src
    stride = 4
    for (k,W) in pairs(tables)
        target = iseven(length(tables)-k) ? dest : scratch
        width = size(W,1)
        span = stride*width
        for offset in 0:span:length(src)-1, n in 1:width
            row = offset + (n-1)*stride
            @inbounds fill!(view(target,row+1:row+stride), 0)
            for s in 1:width
                col = offset + (s-1)*stride
                weight = W[n,s]
                @inbounds @simd for i in 1:stride
                    target[row+i] += weight * current[col+i]
                end
            end
        end
        current = target
        stride = span
    end
end

function rhs!(out, x, damp, tables, buffers, left, right)
    v, scratch = buffers
    @inbounds for a in eachindex(damp)
        i = 4*a-3
        d = damp[a]
        out[i] = d*x[i]
        out[i+1] = (d+2im)*x[i+1]
        out[i+2] = (d-2im)*x[i+2]
        out[i+3] = d*x[i+3]
    end
    # q=alpha*sigma_plus, H=diag(1,-1), as in the original calculation.
    for side in 1:4
        contract!(v,x,tables[side],scratch)
        @inbounds for i in 1:4:length(x)
            if side == 1
                out[i] += left*v[i+1]
                out[i+2] += left*v[i+3]
            elseif side == 2
                out[i+1] += left*v[i]
                out[i+3] += left*v[i+2]
            elseif side == 3
                out[i+2] += right*v[i]
                out[i+3] += right*v[i+1]
            else
                out[i] += right*v[i+2]
                out[i+1] += right*v[i+3]
            end
        end
    end
end

function read_coefficients(path)
    [parse(ComplexF64,replace(strip(line), '('=>"", ')'=>"", "j"=>"im"))
     for line in eachline(path) if !isempty(strip(line))]
end

function main(; expn, etal, etar, lmax=2, lamd=0.8, alph=1.0,
              ti=0.0, tf=100.0, dt=0.01,
              outfile="prop-rho-K$(length(expn))-L$(join(lmax isa Integer ? [lmax] : lmax,"_")).dat")
    K = length(expn)
    limits = lmax isa Integer ? fill(lmax,K) : collect(lmax)
    K > 0 && length(etal)==length(etar)==length(limits)==K ||
        error("Provide one left coefficient, right coefficient and cutoff per pole")
    all(l -> l isa Integer && l >= 0,limits) || error("Cutoffs are inclusive nonnegative integers")
    dt > 0 && tf >= ti || error("Require dt>0 and tf>=ti")
    steps = round(Int,(tf-ti)/dt)
    isapprox(ti+steps*dt,tf) || error("Time interval must be a multiple of dt")
    dims = Tuple(limits .+ 1)
    damp = [-sum((I[k]-1)*expn[k] for k in 1:K) for I in CartesianIndices(dims)]
    tables = [[vertex(limits[k],z,eta[k]) for k in 1:K]
              for (z,eta) in ((-im*lamd,etal),(im*lamd,etal),(-im*lamd,etar),(im*lamd,etar))]
    left = -im*alph*exp(-0.5*lamd^2*2.0724695473205292)
    right = im*alph*exp(-0.5*lamd^2*2.0724695473205292)
    x = zeros(ComplexF64,4*length(damp))
    x[1] = 1
    tmp,k1,k2,k3,k4,v,scratch = (similar(x) for _ in 1:7)
    args = (vec(damp),tables,(v,scratch),left,right)
    open(outfile,"w") do io
        for it in 0:steps
            all(isfinite,x) || error("Nonfinite hierarchy at step $it; check dt")
            print(io,ti+it*dt,"\t")
            for j in (1,3,2,4)
                print(io,real(x[j]),"  ",imag(x[j]),"  ")
            end
            println(io)
            it == steps && break
            rhs!(k1,x,args...)
            @. tmp = x + (dt/2)*k1
            rhs!(k2,tmp,args...)
            @. tmp = x + (dt/2)*k2
            rhs!(k3,tmp,args...)
            @. tmp = x + dt*k3
            rhs!(k4,tmp,args...)
            @. x += (dt/6)*(k1+2*k2+2*k3+k4)
        end
    end
    outfile
end

# julia main.jl [coefficient_directory [inclusive_L [dt [tf [output]]]]]
if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS)<=5 || error("Usage: julia main.jl [directory [L [dt [tf [output]]]]]")
    dir = length(ARGS)>=1 ? ARGS[1] : @__DIR__
    expn,etal,etar = (read_coefficients(joinpath(dir,name*".dat")) for name in ("expn","etal","etar"))
    lmax = length(ARGS)>=2 ? parse(Int,ARGS[2]) : 2
    dt = length(ARGS)>=3 ? parse(Float64,ARGS[3]) : 0.01
    tf = length(ARGS)>=4 ? parse(Float64,ARGS[4]) : 100.0
    outfile = length(ARGS)>=5 ? ARGS[5] : "prop-rho-K$(length(expn))-L$(lmax).dat"
    println(main(;expn,etal,etar,lmax,dt,tf,outfile))
end
