import time
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# Assure-toi que ces fichiers sont bien présents dans le même dossier
load("test.sage")
load("generateur_eq.sage")

def generer_graphe_baisse_solutions():
    print("\n" + "="*60)
    print(" REPRODUCTION DU GRAPHE : CHUTE DU NOMBRE DE SOLUTIONS")
    print("="*60)

    # Les 4 nombres premiers exacts utilisés dans l'article
    primes_to_test = [2311, 1009, 317, 103]
    n_values = list(range(2, 12)) 

    plt.figure(figsize=(10, 6))

    for p_base in primes_to_test:
        K_base = randint(1, p_base-1)
        
        historique_solutions = [] 
        n_testes = []
        
        print(f"\n[*] Calcul pour p = {p_base} (K = {K_base})")

        for n in n_values:
            print(f"    n = {n}...", end=" ", flush=True)

            seq = generateur_b_i(p_base, K_base, n)
            
            # On génère le système AVEC les Field Equations
            eqs, R_mq = generer_equations_legendre(p_base, seq)
            
            # Filtrage des équations nulles
            eqs_valides = [R_mq(eq) for eq in eqs if R_mq(eq) != 0]
            I = R_mq.ideal(eqs_valides)

            t_start = time.time()
            try:
                # On calcule la base de Gröbner (msolve va très vite)
                _ = I.groebner_basis(algorithm='msolve')
                
                # On calcule la dimension, qui donne le nombre total de solutions du système
                dim_totale = I.vector_space_dimension()
                
                # On divise pour obtenir le nombre de clés K candidates possibles
                nb_solutions = dim_totale // (2**(n-1))
                
                historique_solutions.append(nb_solutions)
                n_testes.append(n)
                
                duree = time.time() - t_start
                print(f"Solutions: {nb_solutions} (Temps: {duree:.4f}s)")

            except Exception as e:
                print(f"Erreur : {e}")
                break

        # Tracé de la courbe pour ce nombre premier p
        if historique_solutions:
            plt.plot(n_testes, historique_solutions, marker='o', markersize=4, linestyle='-', label=f'p={p_base}')

    # --- CONFIGURATION DU GRAPHIQUE ---
    plt.title('Decreasing Number of Candidate Keys (Solutions)')
    plt.xlabel('Legendre PRF sequence length (n)')
    plt.ylabel('Number of solutions') 
    plt.yscale('log') # Indispensable pour voir la chute exponentielle
    plt.xticks(n_values)
    
    # Ajout d'une grille légère pour la lisibilité
    plt.grid(True, which="both", ls="--", alpha=0.5)
    plt.legend()
    
    # Sauvegarde
    filename = 'graphe_chute_solutions.png'
    plt.savefig(filename, dpi=300, bbox_inches='tight')
    print(f"\n[V] Succès ! Le graphique a été sauvegardé sous '{filename}'")

# Lancement de la fonction
generer_graphe_baisse_solutions()
