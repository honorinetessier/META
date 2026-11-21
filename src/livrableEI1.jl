include("loadSPP.jl")
include("setSPP.jl")
include("getfname.jl")
using JuMP
using HiGHS
using LinearAlgebra

function solution_SPP(C,A)
    n,m=size(A)
    
    liste_Var = [Int[] for _ in 1:m]
    liste_Contrainte = [Int[] for _ in 1:n]
    Candidats = falses(m)
    Solutions = zeros(Int, m)
    nbContraintes = n

    for i in 1:n
        for j in 1:m
            if A[i, j] == 1  
                push!(liste_Var[j], i)          #ajout de la contrainte i a la variable j
                push!(liste_Contrainte[i], j)  #ajout de la variable j a la contrainte i
                Candidats[j]=true
            end
        end
    end

    while nbContraintes > 0 && any(Candidats)

        best=0
        u=0
        sol=0

        for x in 1:length(Candidats)

            if Candidats[x]==true && length(Candidats)!=0
        
                u = C[x]/length(liste_Var[x])

                if u > best 
                    best = u
                    sol = x
                end
            end 
        end

        if sol!= 0 
            Candidats[sol]=false

            Taille_contraintes_sol=length(liste_Var[sol])
            nbContraintes=nbContraintes - Taille_contraintes_sol

            for c in 1:Taille_contraintes_sol
                for v in liste_Contrainte[liste_Var[sol][c]]
                    Candidats[v]=false
                end
            end

            Solutions[sol]=1

        else
            break
        end

        
    end
    
    return Solutions
end


function admissible(x_out,x_in,couverture,A)
    new_couverture = couverture - A[:,x_out] + A[:,x_in]
    return maximum(new_couverture)<=1 
end

function recherche_locale_SPP(C,A,X_init)
    X = copy(X_init)
    couverture = A*X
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
                    if X[x_in]==0
                        z_voisin = z - C[x_out] + C[x_in]
                        if z_voisin > best_z && admissible(x_out,x_in,couverture,A)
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

function solution_exacte_SPP_HiGHS(C, A;X_start=nothing,time_limit=10.0)
    spp = setSPP(C, A)
    set_optimizer(spp, HiGHS.Optimizer)
    set_silent(spp)
    set_attribute(spp, "presolve", "off")

    set_time_limit_sec(spp, time_limit)

    if X_start !== nothing
    set_start_value.(spp[:x], X_start)
    end

    optimize!(spp)

    statut = termination_status(spp)
    if has_values(spp)
        X = round.(Int, value.(spp[:x]))
        return X, objective_value(spp), objective_bound(spp), relative_gap(spp), statut, solve_time(spp)
    else
        return nothing, nothing, nothing, nothing, statut, solve_time(spp)
    end
end

    
function resoudreSPP(fname)
    C, A = loadSPP(joinpath("..", "dat", fname))

    t = time()
    X_0 = solution_SPP(C, A)
    t_glouton = time() - t
    z_0 = dot(C, X_0)

    t = time()
    X, z = recherche_locale_SPP(C, A, X_0)
    t_ls = time() - t

    #résolution avec HiGHs
    t = time()
    X_opt, z_opt, borne, gap, statut, t_solve = solution_exacte_SPP_HiGHS(C, A; X_start=X, time_limit=10.0)    
    t_highs = time() - t


    println("----Résultat SPP $fname ----")
    #println("solution glouton : ",X_0)
    println("valeur de z glouton = ",z_0)
    #println("solution finale (après recherche locale) : ",X)
    println("valeur de z après recherche locale = ",z)
    #print le temps de résolution du glouton  
    println("CPUt Glouton      = ", round(t_glouton, digits=4), " s")
    #print le temps de résolution du glouton  
    println("CPUt LS      = ", round(t_ls, digits=4), " s")

    #print les valeurs avec HiGHS
    println("z HiGHS                  = ", z_opt, " (", statut, ")")
    println("borne sup | gap          = ", borne, " | ", gap)
    println("CPUt HiGHS (total)       = ", round(t_highs, digits=2), " s")
    println("CPUt HiGHS (solveur)     = ", round(t_solve, digits=2), " s")

end 

function experimentationSPP()
    fichiers = readdir("../dat")
    for f in fichiers 
        fname = f
        t_debut = time()
        resoudreSPP(fname)
        cpu_t = time() - t_debut
        println("Temps CPU (CPUt)   : ",cpu_t, " secondes")
    end
end



