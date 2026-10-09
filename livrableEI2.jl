include("loadSPP.jl")
include("setSPP.jl")
include("getfname.jl")
using JuMP
using HiGHS
using LinearAlgebra

function GRASP(C,A,alpha,i_max)
    n,m=size(A)
    x_best = zeros(Int,m)
    z_best = 0
    i=0
    while (i<i_max)
        i+=1
        x = greedyRandomizedConstruction(C,A,alpha)
        x_ameliore , z_ameliore = localSearchImprovement(C,A,x)
        if (z_ameliore > z_best)
            x_best = x_ameliore
            z_best = z_ameliore
        end
    end
    return z_best, x_best
end


function greedyRandomizedConstruction(C,A,alpha)
    n,m=size(A)
    
    liste_Var = [Int[] for _ in 1:m]
    liste_Contrainte = [Int[] for _ in 1:n]
    Candidats = falses(m)
    Solutions = zeros(Int, m)
    nbContraintes = n

    for i in 1:n
        for j in 1:m
            if A[i, j] == 1  
                push!(liste_Var[j], i)          
                push!(liste_Contrainte[i], j)  
                Candidats[j]=true
            end
        end
    end

    U = zeros(Float64,m)
    for i in 1:m
        U[i] = C[i]/length(liste_Var[i])
    end

    while nbContraintes > 0 && any(Candidats)
        Candidats_actif = findall(Candidats) #on enlève les anciens candidats 
        U_actif = U[Candidats_actif]


        u_min = minimum(U_actif)
        u_max = maximum(U_actif)
        u_limit = u_min + alpha*(u_max - u_min)
        RCL = Int[]

        sol=0

        for x in 1:length(Candidats)

            if Candidats[x]==true && U[x]>=u_limit
                push!(RCL,x)
            end 
        end

        if isempty(RCL)
            break
        end

        sol = rand(RCL)
        Solutions[sol] = 1
        Candidats[sol] = false 

        Taille_contraintes_sol=length(liste_Var[sol])
        nbContraintes=nbContraintes - Taille_contraintes_sol

        for c in 1:Taille_contraintes_sol
            for v in liste_Contrainte[liste_Var[sol][c]]
                Candidats[v]=false
            end
        end    
    end
    
    return Solutions
end

function admissible(x_out,x_in,couverture,A)
    new_couverture = couverture - A[:,x_out] + A[:,x_in]
    return maximum(new_couverture)<=1 
end


function localSearchImprovement(C,A,x)
    X = copy(x)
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

function resoudreSPP(fname)
    C, A = loadSPP(fname)
    z,X = GRASP(C,A,0.75,200)


    println("----Résultat SPP $fname ----")
    println("valeur de z GRASP = ",z)
end 


function experimentationSPP()
    fichiers = readdir("Data")
    for f in fichiers 
        fname=joinpath("Data", f)
        t_debut = time()
        resoudreSPP(fname)
        cpu_t = time() - t_debut
        println("Temps CPU (CPUt)   : ",cpu_t, " secondes")
    end
end