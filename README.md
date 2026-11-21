# Projet META — Métaheuristiques

Ce projet contient les codes Julia des exercices d'implémentation EI1 et EI2 sur le problème de Set Packing (SPP).

## Arborescence

```text
META-main/
├── dat/                    # Instances du problème SPP (.dat)
├── res/                    # Résultats des expérimentations
│   ├── influence_alpha_t-alpha/        #résultats de influenceParametre() pour EI2
│   └── resultat_experimentation.txt    #résultats de l'expérimentation pour EI2
└── src/                    # Codes sources Julia
    ├── livrableEI1.jl      # EI1 : glouton, recherche locale et résolution exacte
    ├── livrableEI2.jl      # EI2 : GRASP et Reactive GRASP
    ├── loadSPP.jl          
    ├── setSPP.jl           
    ├── getfname.jl         
    ├── parserRAIL.jl      
    ├── experiment.jl       
    └── main.jl             
```

## Exécution

Les codes sont chargés et exécutés depuis le dossier `src/` dans Julia :

```julia
include("livrableEI1.jl")  # ou include("livrableEI2.jl")
resoudreSPP("didactic.dat")
```

Les instances sont lues dans `dat/` et les résultats des expérimentations sont regroupés dans `res/`.

