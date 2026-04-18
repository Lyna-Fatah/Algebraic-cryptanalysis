import time
import random
load("test.sage")
load("generateur_eq.sage")


def generer_equations_supplementaires(p, R, x):
    """
    Génère les équations supplémentaires basées sur la partie C du document.
    """
    F = GF(p)
    eqs_supp = []
    n = len(x)

    # Définition de sqrt_p(Z) selon la congruence de p (Eq 11)
    if p % 4 == 3:
        def sqrt_p(Z):
            return Z^((p+1)//4)
    elif p % 8 == 5:
        def sqrt_p(Z):
            return Z * (2*Z)^((p-5)//8) * (4*Z^((p-1)//4) - F(1))
    else:
        print(f"[*] INFO: p = {p} est congru à 1 mod 8. Impossible d'utiliser la formule déterministe.")
        return []

    for i in range(n - 1):
        j = i + 1
        Z = x[i]^2 * x[j]^2
        eqs_supp.append((x[i]*x[j])^2 - sqrt_p(Z)^2)

    return eqs_supp

def benchmark_comparatif_ideaux(p, n):
    print(f"\n{'='*60}")
    print(f" BENCHMARK : IDÉAL STANDARD vs IDÉAL ENRICHI (p={p}, n={n})")
    print(f"{'='*60}\n")
    
    # 1. Génération d'une vraie séquence
    F = GF(p)
    K = F(random.randint(0, p-1))
    sequence = [int(legendre_symbol(K + i, p)) for i in range(n)]
    
    # 2. Génération du système standard (Utilisation de ta fonction existante)
    eqs_standard, R = generer_equations_legendre(p, sequence)
    x = R.gens()
    
    # 3. Génération des équations supplémentaires
    eqs_supp = generer_equations_supplementaires(p, R, x)
    if not eqs_supp:
        return
        
    eqs_enrichies = eqs_standard + eqs_supp

    # --- TEST 1 : IDÉAL STANDARD ---
    print("[*] TEST 1 : Résolution avec l'Idéal Standard")
    I_standard = R.ideal(eqs_standard)
    
    debut = time.perf_counter()
    # Tu peux rajouter algorithm='msolve' si ton msolve est configuré
    base_standard = I_standard.groebner_basis() 
    fin = time.perf_counter()
    temps_standard = fin - debut
    
    try:
        taille_standard = len(I_standard.variety())
    except ValueError:
        taille_standard = "Infini (Système sous-déterminé)"

    print(f"    -> Temps d'exécution   : {temps_standard:.4f} s")
    print(f"    -> Nombre de solutions : {taille_standard}\n")

    # --- TEST 2 : IDÉAL ENRICHI ---
    print("[*] TEST 2 : Résolution avec l'Idéal Enrichi (Ajout Eq 11 & 12)")
    I_enrichi = R.ideal(eqs_enrichies)
    
    debut = time.perf_counter()
    base_enrichie = I_enrichi.groebner_basis()
    fin = time.perf_counter()
    temps_enrichi = fin - debut
    
    try:
        taille_enrichie = len(I_enrichi.variety())
    except ValueError:
        taille_enrichie = "Infini (Système sous-déterminé)"

    print(f"    -> Temps d'exécution   : {temps_enrichi:.4f} s")
    print(f"    -> Nombre de solutions : {taille_enrichie}\n")

    # --- CONCLUSION ---
    print(f"=== CONCLUSION ===")
    if temps_enrichi > temps_standard:
        print(f"L'ajout des polynômes de haut degré a RALENTI le calcul (x{temps_enrichi/temps_standard:.1f}).")
    else:
        print(f"L'ajout des polynômes a ACCÉLÉRÉ le calcul (x{temps_standard/temps_enrichi:.1f}).")
    print("La taille de l'espace des solutions devrait être identique car les équations ajoutées sont mathématiquement redondantes.")

# Lancement (Utilise un p = 3 mod 4 ou 5 mod 8, et pas trop grand !)
benchmark_comparatif_ideaux(p=103, n=10)