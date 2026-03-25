import time
import matplotlib
matplotlib.use('Agg') # Indispensable pour CachyOS/Linux sans GUI active
import matplotlib.pyplot as plt
import random

# Chargement de vos fichiers
load("test.sage")
load("generateur_eq.sage")

def generer_benchmark_n_final(bits_p_list=[13, 14], n_range=range(4, 11)):
    print("\n" + "="*50)
    print("      LANCEMENT DU BENCHMARK QUANTITATIF (CORRIGÉ)")
    print("="*50)
    
    plt.figure(figsize=(12, 7))
    plt.clf() # Nettoie le graphique précédent

    for bits in bits_p_list:
        temps_moyens = []
        n_testes = []
        
        # Un seul p par série pour la stabilité de la courbe
        p_base = random_prime(2^bits, lbound=2^(bits-1))
        K_base = randint(1, p_base-1)
        
        print(f"\n[*] Série pour p ~ {bits} bits (p={p_base})")
        
        for n in n_range:
            print(f"    n = {n}...", end=" ", flush=True)
            
            # 1. Génération & Modélisation
            seq = generateur_b_i(p_base, K_base, n)
            eqs, R_mq = generer_equations_legendre(p_base, seq)
            
            # 2. Mesure précise
            t_start = time.time()
            # On utilise l'algorithme par défaut (Singular) ou msolve
            # Pour utiliser msolve : I.groebner_basis(algorithm='msolve')
            _ = R_mq.ideal(eqs).groebner_basis()
            t_end = time.time()
            
            duree = t_end - t_start
            temps_moyens.append(duree)
            n_testes.append(n)
            print(f"{duree:.4f}s")
            
        # --- LA CORRECTION EST ICI ---
        # On trace la courbe une fois que n_range est terminé pour CE 'bits'
        if temps_moyens:
            plt.plot(n_testes, temps_moyens, marker='o', linestyle='-', label=f'p ~ {bits} bits')

    # Configuration finale
    plt.title('Analyse de la complexité temporelle de la résolution MQ (Gröbner)')
    plt.xlabel('Longueur de la séquence n (Nombre de variables)')
    plt.ylabel('Temps de résolution (s)')
    plt.yscale('log') # Très important pour voir la nature exponentielle
    plt.grid(True, which="both", ls="-", alpha=0.3)
    plt.legend()
    
    # Sauvegarde
    filename = 'analyse_quantitative_n_valide.png'
    plt.savefig(filename)
    print(f"\n[V] SUCCÈS : Le graphique est généré dans '{filename}'")

# Lancement
<<<<<<< HEAD
generer_benchmark_n_final()
=======
generer_benchmark_n_final()
>>>>>>> 24330a7a390612bc22bf798d3de3ef39bfde83e5
