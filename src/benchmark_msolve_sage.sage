# On charge les fonctions de modélisation et de test 
load("generateur_eq.sage")
load("test.sage")

import time
import matplotlib.pyplot as plt

def benchmark_sage_vs_msolve(p_bits=16, n_range=range(4, 11)):
    """
    Compare les performances de SageMath (natif) et msolve. [cite: 9]
    Étudie l'évolution de la complexité temporelle en fonction de n.
    """
    print(f"\n" + "="*60)
    print(f"   BENCHMARK COMPARATIF : SAGE VS MSOLVE (p ~ {p_bits} bits)")
    print("="*60)
    
    # 1. Préparation de l'instance aléatoire
    p = random_prime(2^p_bits, lbound=2^(p_bits-1))
    K = randint(1, p-1)
    F = GF(p)
    
    # Recherche du non-résidu r [cite: 121]
    r = F(2)
    while legendre_symbol(r, p) != -1: r += 1
    
    temps_sage = []
    temps_msolve = []
    
    for n in n_range:
        print(f"[*] Analyse n={n}...", end=" ", flush=True)
        
        # 2. Génération de la séquence de Legendre [cite: 90]
        seq = generateur_b_i(p, K, n)
        
        # 3. Modélisation en système MQ (via votre fichier chargé) [cite: 6, 134]
        # On utilise ici les fonctions de generateur_eq.sage
        eqs, R = generer_equations_legendre(p, seq)
        I = R.ideal(eqs)
        
        # --- MESURE SAGE NATIF ---
        t_start = time.time()
        # Calcul de la base de Gröbner (algorithme par défaut) [cite: 147]
        _ = I.groebner_basis() 
        duree_sage = time.time() - t_start
        temps_sage.append(duree_sage)
        
        # --- MESURE MSOLVE ---
        try:
            t_start = time.time()
            # Utilisation de la librairie msolve [cite: 9, 11]
            # msolve est optimisé pour les systèmes polynomiaux sur Fp [cite: 11]
            _ = I.groebner_basis(algorithm='msolve')
            duree_msolve = time.time() - t_start
            temps_msolve.append(duree_msolve)
            print(f"Ok (Sage: {duree_sage:.2f}s | msolve: {duree_msolve:.2f}s)")
        except Exception as e:
            print(f"Erreur msolve (Non installé ou non détecté)")
            temps_msolve.append(None)

    # --- GÉNÉRATION DU GRAPHIQUE (Objectif 3) ---
    plt.figure(figsize=(10, 6))
    plt.plot(list(n_range), temps_sage, 'o-', label='Sage (Default)', color='blue')
    
    # On n'affiche msolve que si des mesures ont réussi
    if any(t is not None for t in temps_msolve):
        plt.plot(list(n_range), [t for t in temps_msolve if t is not None], 's-', label='msolve (F4/Linear Algebra)', color='red')
    
    plt.yscale('log') # Echelle logarithmique car la complexité est exponentielle [cite: 269, 287]
    plt.xlabel('Longueur de la séquence n (Nombre de variables)')
    plt.ylabel('Temps de résolution (secondes)')
    plt.title(f'Analyse quantitative : Complexité temporelle (p ~ {p_bits} bits)')
    plt.legend()
    plt.grid(True, which="both", ls="-", alpha=0.5)
    
    # Synthèse des résultats sous forme d'image
    plt.savefig('comparaison_performance_msolve.png')
    print("\n[+] Graphique 'comparaison_performance_msolve.png' généré.")
    plt.show()

# --- EXÉCUTION ---
# On peut faire varier p_bits pour voir l'impact du module sur la complexité [cite: 287]
benchmark_sage_vs_msolve(p_bits=14, n_range=range(4, 11))