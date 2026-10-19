include("loadSPP.jl")
include("setSPP.jl")
include("getfname.jl")
using JuMP
using HiGHS
using LinearAlgebra

function GRASP(C,A,alpha,t_max)
    n,m=size(A)
    x_best = zeros(Int,m)
    z_best = 0
    
    tStart = time()
    iter = 0
    iterTotal=0

    while (time() - tStart) < t_max
        iter=iter+1
        iterTotal=iterTotal+1
        x = greedyRandomizedConstruction(C,A,alpha)
        x_ameliore , z_ameliore = localSearchImprovement(C,A,x)
        if (z_ameliore > z_best)
            x_best = x_ameliore
            z_best = z_ameliore
        end
    end
    return  x_best, z_best, iterTotal 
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


function reactivGRASP(C,A,listeAlpha,N,tmax)
    n=length(listeAlpha)
    zBest= -Inf
    zWorst= Inf
    memoire = [Float64[] for _ in 1:n] 
    meilleure_sol= nothing
    p = fill(1/n, n)
    q = zeros(n)

    tStart = time()
    iter = 0
    iterTotal=0

    while (time() - tStart) < tmax
        iter=iter+1
        iterTotal=iterTotal+1

        k=tirageAlpha(p) 

        S  = greedyRandomizedConstruction(C,A,listeAlpha[k])
        x_ameliore , z_ameliore = localSearchImprovement(C,A,S)

        push!(memoire[k],z_ameliore)

        zWorst = min(zWorst, z_ameliore)

        if zBest<z_ameliore
            zBest=z_ameliore
            meilleure_sol=x_ameliore
        end

        if iter % N == 0 && zBest > zWorst && all(!isempty, memoire) #all(!isempty, memoire) c'est pour eviter qu'on mette a jour les probas alors que des alphas n'ont pas encore été tester
            #on fait un modulo sur les iter car si on fait iter=N  et que une des 2  conditions n'est pas respecter on metteras jamais à jour q et p 
            iter=0
            cptQ=0 

            liste_zAVG=mis_a_jour_AVG(memoire)
            for k in 1:n 
                q[k] = (liste_zAVG[k] - zWorst) / (zBest - zWorst)
                cptQ= cptQ + q[k] 
            end

            if cptQ>0
                for k in 1:n 
                    p[k]= q[k] / cptQ
                end
            end
        end
        
    end

    return meilleure_sol, zBest , iterTotal

end

function tirageAlpha(p) 
    r= rand()
    pk_cumule= 0 
    for k in 1:length(p)
        pk_cumule=p[k] + pk_cumule
        
        if r <= pk_cumule 
            return k 
        end
    end
    return length(p) #au cas ou r = 0.99999999 et que donc r <= pk_cumule jamais satisfait a cause des erreurs d'arrondie cf algo num
end

function mis_a_jour_AVG(memoire) 
    liste_zAVG=zeros(length(memoire))
    for k in 1:length(memoire)
        m =length(memoire[k])
        for i in 1:m
            liste_zAVG[k]= liste_zAVG[k]+ memoire[k][i]
        end
        liste_zAVG[k]=liste_zAVG[k]/m
    end
    return liste_zAVG
end

function resoudreSPP(fname)
    C, A = loadSPP(fname)
    x ,z ,nb_iter = GRASP(C,A,0.75,10)

    x_RG, z_RG , nbIter = reactivGRASP(C,A,[0.5 , 0.75 , 0.87 ],100 , 10 )

    println("----Résultat SPP $fname ----")
    println("valeur de z GRASP = ",z)
    println("valeur de z reactiveGRASP = ",z_RG)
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


function influenceParametre()
    fichiers = readdir("Data")
    println("==================================================")
    println("   1. TEST INFLUENCE DE ALPHA (GRASP)   ")
    println("==================================================")

    alphas = [0.1, 0.3, 0.5, 0.75, 0.9]

    for f in fichiers
        fname = joinpath("Data", f)
        C, A = loadSPP(fname)
        println("\n--- Instance : $f ---")
        
        for alpha in alphas
            x_G, z_G, nbIter_G = GRASP(C, A, alpha, 10)
            println("alpha = $alpha | z_best = $z_G | iterations = $nbIter_G")
        end
    end

    println("\n==================================================")
    println("  2. TEST INFLUENCE DE N_ALPHA (REACTIVE GRASP)  ")
    println("==================================================")
    
    N_alphas = [20, 50, 100, 200]
    
    for f in fichiers
        fname = joinpath("Data", f)
        C, A = loadSPP(fname)
        println("\n--- Instance : $f ---")
        
        for N in N_alphas
            x_RG, z_RG, nbIter_RG = reactivGRASP(C, A, alphas, N, 10)
            println("n_alpha = $N | z_best = $z_RG | iterations = $nbIter_RG")
        end
    end
end