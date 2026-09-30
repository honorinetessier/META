include("loadSPP.jl")
include("setSPP.jl")
include("getfname.jl")
using LinearAlgebra

function resoudreSPP(fname)
    C, A = loadSPP(fname)
    @show C
    @show A
end



function admissible(x_out,x_in,couverture,A)
    new_couverture = couverture - A[:,x_out] + A[:,x_in]
    return maximum(new_couverture)<=1 
end

function recherche_locale(C,A,X_init)
    X = copy(X_init)
    couverture = A*X_init
    z=dot(C,X)
    amelioration = true

    while amelioration
        amelioration = false
        best_z=z
        x_out_best = 0 #julia commence à 1
        x_in_best = 0

        for x_out in 1:length(X)
            if(X[x_out]==1)
                for x_in in 1:length(X)
                    if(X[x_in]==0)
                        z_voisin = z - C[x_out] + C[x_in]
                        if (z_voisin > best_z && admissible(x_out,x_in,couverture,A))
                            best_z=z_voisin
                            x_out_best=x_out
                            x_in_best=x_in
                        end
                    end
                end
            end
        end

        if z<best_z
            X[x_out_best]=0
            X[x_in_best]=1
            couverture = couverture - A[:,x_out_best] + A[:,x_in_best]
            z = best_z
            amelioration = true
        end
    end

    return X,z
end

    
