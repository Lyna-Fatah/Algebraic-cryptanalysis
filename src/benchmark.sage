import time
import matplotlib.pyplot as plt
import random

# On charge vos briques logicielles (Objectif 1 : Modularisation)
load("test.sage")
load("generateur_eq.sage")

def generer_benchmark_n(bits_p_list=[7, 10], n_range=range(4, 11)):
    """
    Mesure précisément le temps de calcul pour chaque instance et étudie 
    l'évolution de la complexité en fonction de n.
    """
    print("\n" + "="*50)
    print("      LANCEMENT DU BENCHMARK QUANTITATIF")
    print("="*50)
    
    plt.figure(figsize=(12, 7))
    
    for bits in bits_p_list:
        temps_moyens = []
        # On génère un p aléatoire pour cette série de tests
        p_base = random_prime(2^bits, lbound=2^(bits-1))
        K_base = randint(1, p_base-1)
        
        print(f"\n[*] Série pour p ~ {bits} bits (p={p_base}):")
        
        for n in n_range:
            # 1. Génération de la séquence de Legendre
            seq = generateur_b_i(p_base, K_base, n)
            
            # 2. Modélisation MQ (Objectif 1)
            eqs, R_mq = generer_equations_legendre(p_base, seq)
            
            # 3. Mesure précise du temps (Objectif 2)
            t_start = time.time()
            # On force le calcul de la base de Gröbner (le cœur de l'attaque) [cite: 9, 237]
            _ = R_mq.ideal(eqs).groebner_basis()
            t_end = time.time()
            
            duree = t_end - t_start
            temps_moyens.append(duree)
            print(f"    n = {n} | Temps : {duree:.4f}s")
        break
            
        plt.plot(list(n_range), temps_moyens, marker='o', label=f'Module p ~ {bits} bits')

    # Configuration du graphique pour la synthèse des résultats
    plt.title('Analyse de la complexité temporelle de la résolution MQ (Gröbner)')
    plt.xlabel('Longueur de la séquence n (Nombre de variables)')
    plt.ylabel('Temps de résolution (s)')
    plt.yscale('log') # Indispensable pour visualiser la complexité exponentielle [cite: 269, 287]
    plt.legend()
    plt.grid(True, which="both", ls="-", alpha=0.3)
    
    # Sauvegarde de l'image pour votre rapport
    plt.savefig('analyse_quantitative_n.png')
    print(f"\n[+] Graphique 'analyse_quantitative_n.png' généré avec succès.")
    plt.show()

# Lancement du benchmark
generer_benchmark_n()