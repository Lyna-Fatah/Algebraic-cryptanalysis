import time
import random
load("generateur_eq.sage")

def generer_sequence_legendre_aleatoire(n):
    return [random.choice([-1, 1]) for _ in range(n)]

def generer_sequence_legendre_vraie(p, n):
    F = GF(p)
    K = F(random.randint(0, p-1))
    sequence = [int(legendre_symbol(K + i, p)) for i in range(n)]
    return sequence, K

def comparer_vitesses_resolution(p, n, nb_tests=10):
    print(f"\n===========================================================")
    print(f" BENCHMARK : p = {p}, n = {n} | {nb_tests} itérations")
    print(f"===========================================================\n")
    
    # --- PHASE 1 : Séquences Aléatoires (Échec rapide attendu) ---
    print("[*] Test 1 : Séquences ALÉATOIRES (Bruit)")
    temps_total_random = 0
    rejets = 0
    
    for _ in range(nb_tests):
        seq_fake = generer_sequence_legendre_aleatoire(n)
        eqs, R = generer_equations_legendre(p, seq_fake)
        I = R.ideal(eqs)
        
        debut = time.perf_counter()
        base = I.groebner_basis(algorithm='msolve') # Ajoute algorithm='msolve' ici si Msolve est bien installé
        fin = time.perf_counter()
        
        temps_total_random += (fin - debut)
        if base == [1]:
            rejets += 1
            
    temps_moyen_random = temps_total_random / nb_tests
    print(f"    -> Taux de rejet (Idéal vide) : {rejets}/{nb_tests}")
    print(f"    -> Temps moyen de résolution  : {temps_moyen_random:.6f} secondes\n")

    # --- PHASE 2 : Vraies Séquences de Legendre (Calcul complet) ---
    print("[*] Test 2 : VRAIES Séquences de Legendre")
    temps_total_vrai = 0
    succes = 0
    
    for _ in range(nb_tests):
        seq_vraie, cle_reelle = generer_sequence_legendre_vraie(p, n)
        eqs, R = generer_equations_legendre(p, seq_vraie)
        I = R.ideal(eqs)
        
        debut = time.perf_counter()
        base = I.groebner_basis(algorithm='msolve') # Ajoute algorithm='msolve' ici si Msolve est bien installé
        fin = time.perf_counter()
        
        temps_total_vrai += (fin - debut)
        if base != [1]:
            succes += 1
            
    temps_moyen_vrai = temps_total_vrai / nb_tests
    print(f"    -> Taux de succès (Clé trouvée) : {succes}/{nb_tests}")
    print(f"    -> Temps moyen de résolution    : {temps_moyen_vrai:.6f} secondes\n")

    # --- BILAN ---
    print(f"===========================================================")
    print(f" RÉSULTAT DU COMPARATIF")
    print(f"===========================================================")
    if temps_moyen_random < temps_moyen_vrai:
        ratio = temps_moyen_vrai / temps_moyen_random
        print(f"[!] Le rejet d'une fausse séquence est {ratio:.2f} fois PLUS RAPIDE")
        print(f"    que l'extraction d'une vraie clé.")
    else:
        print("[!] Les temps sont trop similaires. Essayez avec un 'p' ou un 'n' plus grand.")

# ==========================================
# LANCEMENT DU TEST
# ==========================================
p_test = 1009  # Utiliser un premier assez grand pour rendre la mesure significative
n_test = 20    # Une longueur suffisante pour surdéterminer le système
nb_iterations = 10

comparer_vitesses_resolution(p_test, n_test, nb_iterations)