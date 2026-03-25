import time
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

load("test.sage")
load("generateur_eq.sage")

def generer_graphes_batons_corriges():
    print("\n" + "="*60)
    print(" REPRODUCTION DES GRAPHES EN BÂTONS (SOLUTIONS)")
    print("="*60)

    bits_values = list(range(4, 13)) # De 4 à 12 bits
    n_values = [7, 9]

    # Dictionnaires pour stocker les résultats finaux
    temps_calcul = {7: [], 9: []}
    historique_solutions = {7: [], 9: []} # Nom corrigé

    for bits in bits_values:
        p_base = random_prime(2^bits, lbound=2^(bits-1))
        K_base = randint(1, p_base-1)
        print(f"\n[*] Module p ~ {bits} bits (p={p_base})")

        for n in n_values:
            print(f"    n = {n}...", end=" ", flush=True)

            seq = generateur_b_i(p_base, K_base, n)
            eqs, R_mq = generer_equations_legendre(p_base, seq)
            
            eqs_valides = []
            for eq in eqs:
                poly = R_mq(eq)
                if poly != 0:
                    eqs_valides.append(poly)

            I = R_mq.ideal(eqs_valides)

            t_start = time.time()
            try:
                gb = I.groebner_basis(algorithm='msolve')
                duree = time.time() - t_start
                
                # Calcul de la valeur unique pour ce tour de boucle
                val_solution = I.vector_space_dimension() // (2**(n-1))
                
                # Ajout dans les dictionnaires
                temps_calcul[n].append(duree)
                historique_solutions[n].append(val_solution)
                
                print(f"{duree:.4f}s | Solution number: {val_solution}")

            except Exception as e:
                print(f"\n[!] Error: {e}")
                # En cas de crash msolve, on met 0 pour que le graphe ait la bonne taille
                temps_calcul[n].append(0)
                historique_solutions[n].append(0)

    # =========================================================
    # TRACÉ DU GRAPHE 1 : TEMPS DE CALCUL
    # =========================================================
    plt.figure(figsize=(10, 6))
    largeur = 0.35
    x_n7 = [b - largeur/2 for b in bits_values]
    x_n9 = [b + largeur/2 for b in bits_values]
    
    plt.bar(x_n7, temps_calcul[7], width=largeur, label='n = 7', color='red')
    plt.bar(x_n9, temps_calcul[9], width=largeur, label='n = 9', color='blue')

    plt.title('Running times of computing the Gröbner-bases')
    plt.xlabel('Bit-length of the prime modulus')
    plt.ylabel('Time (s)')
    plt.yscale('log')
    plt.xticks(bits_values)
    plt.grid(True, axis='y', linestyle='--', alpha=0.7)
    plt.legend()
    plt.savefig('graphe_baton_temps_sol.png', dpi=300, bbox_inches='tight')

    # =========================================================
    # TRACÉ DU GRAPHE 2 : NOMBRE DE SOLUTIONS
    # =========================================================
    plt.figure(figsize=(10, 6))
    
    # On utilise bien le dictionnaire historique_solutions corrigé
    plt.bar(x_n7, historique_solutions[7], width=largeur, label='n = 7', color='red')
    plt.bar(x_n9, historique_solutions[9], width=largeur, label='n = 9', color='blue')

    plt.title('Number of Candidate Keys in the System')
    plt.xlabel('Bit-length of the prime modulus')
    plt.ylabel('Solution Number')
    plt.xticks(bits_values)
    plt.grid(True, axis='y', linestyle='--', alpha=0.7)
    plt.legend()
    plt.savefig('graphe_baton_degre_sol.png', dpi=300, bbox_inches='tight')
    print("\n[V] Les deux graphes sont sauvegardés !")

generer_graphes_batons_corriges()