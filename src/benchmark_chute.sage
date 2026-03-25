import time
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# Assure-toi que ces fichiers sont bien chargés
load("test.sage")
load("generateur_eq.sage")

def generer_graphe_baisse_degre():
    print("\n" + "="*60)
    print(" REPRODUCTION DU GRAPHE : CHUTE DU DEGRÉ MAXIMAL (I_FE)")
    print("="*60)

    # Les 4 nombres premiers exacts de la légende de l'article
    primes_to_test = [2311, 1009, 317, 103]
    n_values = list(range(2, 12)) # Séquence de longueur 2 à 11

    plt.figure(figsize=(10, 6))

    for p_base in primes_to_test:
        K_base = randint(1, p_base-1)
        degres_max = []
        n_testes = []
        
        print(f"\n[*] Calcul pour p = {p_base} (K = {K_base})")

        for n in n_values:
            print(f"    n = {n}...", end=" ", flush=True)

            seq = generateur_b_i(p_base, K_base, n)
            
            # On génère le système AVEC les Field Equations (I_FE)
            eqs, R_mq = generer_equations_legendre(p_base, seq)
            
            # On filtre juste les zéros pour éviter les crashs de Sage
            eqs_valides = [R_mq(eq) for eq in eqs if R_mq(eq) != 0]
            I = R_mq.ideal(eqs_valides)

            t_start = time.time()
            try:
                # Calcul rapide avec msolve
                gb = I.groebner_basis(algorithm='msolve')
                
                # 1. On récupère la dimension totale (toutes les combinaisons de signes)
                dim_totale = I.vector_space_dimension()
                
                # 2. CORRECTION : On divise par 2^(n-1) pour annuler les signes des variables
                # On obtient le degré du polynôme univarié de la base Lexicographique
                deg_max = dim_totale // (2**(n-1))
                
                degres_max.append(deg_max)
                n_testes.append(n)
                
                duree = time.time() - t_start
                print(f"Degré: {deg_max} (Temps: {duree:.4f}s)")

            except Exception as e:
                print(f"Erreur : {e}")
                break

        # Tracé de la courbe pour ce nombre premier p
        if degres_max:
            plt.plot(n_testes, degres_max, marker='o', markersize=4, linestyle='-', label=f'p={p_base}')

    # Configuration du graphique pour coller à l'article
    plt.title('Number of Candidate Keys in the System')
    plt.xlabel('Legendre PRF sequence length')
    plt.ylabel('Solution Number')
    plt.yscale('log') # Échelle logarithmique indispensable pour l'axe Y
    plt.xticks(n_values)
    
    # Ajout d'une grille légère pour la lisibilité
    plt.grid(True, which="both", ls="--", alpha=0.5)
    plt.legend()
    
    # Sauvegarde
    filename = 'graphe_chute_degre_sol.png'
    plt.savefig(filename, dpi=300, bbox_inches='tight')
    print(f"\n[V] Succès ! Le graphique a été sauvegardé sous '{filename}'")

# Lancement de la fonction
generer_graphe_baisse_degre()