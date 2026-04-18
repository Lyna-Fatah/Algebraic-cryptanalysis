import random
load("generateur_eq.sage")
load("test.sage")

def test_tolerance_bruit(p, n):
    F = GF(p)
    K = F(random.randint(0, p-1))
    print(f"\n--- TEST : TOLÉRANCE AU BRUIT (p={p}, n={n}) ---")
    
    # 1. Séquence parfaite
    seq_vraie = generateur_b_i(p, K, n)
    eqs_parfaites, R = generer_equations_legendre(p, seq_vraie)
    
    print("[*] Résolution avec la séquence PARFAITE...")
    if R.ideal(eqs_parfaites).groebner_basis() != [1]:
        print("    -> Succès : La structure est cohérente.")
        
    # 2. Séquence avec UNE erreur (Bit-flipping)
    seq_bruitee = list(seq_vraie)
    index_erreur = random.randint(0, n-1)
    seq_bruitee[index_erreur] *= -1 # On inverse un seul signe
    
    print(f"\n[*] Résolution avec UNE erreur introduite à l'index {index_erreur}...")
    eqs_bruitees, R = generer_equations_legendre(p, seq_bruitee)
    base_bruitee = R.ideal(eqs_bruitees).groebner_basis()
    
    if base_bruitee == [1]:
        print("    -> Échec : Système incohérent [1].")
        print("    -> Conclusion : La cryptanalyse algébrique exige 100% d'exactitude.")

test_tolerance_bruit(103, 4)