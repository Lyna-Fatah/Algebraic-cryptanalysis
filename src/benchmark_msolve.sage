import time
import matplotlib.pyplot as plt

# Chargement de vos briques logicielles [cite: 8]
load("test.sage")
load("generateur_eq.sage")

def benchmark_n_unique_p(bits_p=16, n_range=range(4, 13)):
    """
    Analyse la complexité temporelle en fonction de n pour un p unique.
    Utilise msolve pour une résolution accélérée. [cite: 9, 25]
    """
    print("\n" + "="*60)
    print(f"   BENCHMARK RAPIDE : n variant de {n_range.start} à {n_range.stop-1}")
    print(f"   Paramètre : p d'environ {bits_p} bits")
    print("="*60)

    # Génération unique de p et K pour toute la série de tests
    p = random_prime(2^bits_p, lbound=2^(bits_p-1))
    K = randint(1, p-1)
    print(f"[*] Module p choisi : {p} (soit {p.nbits()} bits)")
    print(f"[*] Clé secrète K : {K}")

    temps_resolution = []
    n_testes = []

    for n in n_range:
        print(f"[*] Test n = {n}...", end=" ", flush=True)
        
        # 1. Génération de la séquence de Legendre [cite: 90]
        seq = generateur_b_i(p, K, n)
        
        # 2. Modélisation MQ (Système d'équations non-linéaires) [cite: 6, 134]
        eqs, R_mq = generer_equations_legendre(p, seq)
        I = R_mq.ideal(eqs)
        
        # 3. Mesure du temps de calcul de la base de Gröbner [cite: 237]
        t_start = time.time()
        try:
            # L'utilisation de msolve permet de diviser le temps de calcul
            # par rapport au solveur par défaut de Sage.
            _ = I.groebner_basis(algorithm='msolve')
            t_end = time.time()
            
            duree = t_end - t_start
            temps_resolution.append(duree)
            n_testes.append(n)
            print(f"Terminé en {duree:.4f}s")
            
            # Sécurité : Si n=10 prend déjà trop de temps, on peut stopper
            if duree > 60: 
                print("    [!] Temps de calcul trop élevé, arrêt du benchmark.")
                break
        except Exception as e:
            print(f"\n[!] Erreur avec msolve : {e}")
            break

    # --- GÉNÉRATION DU GRAPHIQUE ---
    plt.figure(figsize=(10, 6))
    plt.plot(n_testes, temps_resolution, 'o-', color='red', label=f'p ~ {bits_p} bits')
    
    # Échelle logarithmique indispensable pour voir la croissance exponentielle 
    plt.yscale('log')
    plt.xlabel('Nombre de variables (n)')
    plt.ylabel('Temps de résolution (secondes)')
    plt.title('Évolution de la complexité temporelle en fonction de n')
    plt.grid(True, which="both", ls="-", alpha=0.3)
    plt.legend()
    
    plt.savefig('complexite_n_rapide.png')
    print(f"\n[+] Graphique 'complexite_n_rapide.png' généré.")
    plt.show()

# Lancer le benchmark pour p=16 bits et n de 4 à 12
benchmark_n_unique_p(bits_p=16, n_range=range(4, 13))