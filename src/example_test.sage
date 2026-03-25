load("test.sage")
load("generateur_eq.sage")

import time

def execution_complet(p, K, n):
    """
    Automatise le pipeline de cryptanalyse algébrique pour une instance donnée.
    Teste 3 méthodes de résolution : Euler-GCD, msolve, Sage Gröbner.
    """
    print(f"\n" + "="*60)
    print(f"ÉXÉCUTION DU PIPELINE : p = {hex(p)}, n = {n}")
    print("="*60)

    # --- 1. GÉNÉRATION DE DONNÉES ---
    seq = generateur_b_i(p, K, n)
    print(f"[*] Séquence de Legendre générée : {seq}")

    # --- 2. MODÉLISATION ---
    F = GF(p)
    r = _trouver_non_residu(F, p)

    # Afficher le système MQ (forme de Gröbner optimisée)
    eqs_mq, R_mq = generer_equations_optimise(p, seq)
    print("Équations (forme GB optimisée) :")
    afficher_equations_simplifiees(eqs_mq, p)

    # --- 3. RÉSOLUTION PAR EULER-GCD (méthode principale) ---
    print(f"\n[*] Méthode 1 : Euler-GCD (univariée + PGCD polynomial)")
    start = time.time()
    sols_euler = resolution_euler_gcd(p, seq)
    dt_euler = time.time() - start
    print(f"    Temps : {dt_euler:.3f}s — {len(sols_euler)} clés candidates")

    if K in sols_euler:
        print(f"    K_secret = {K} ✓ trouvé")
        print("    >>> SUCCÈS (Euler-GCD)")
    else:
        print(f"    K_secret = {K} ✗ NON trouvé")

    # --- 4. RÉSOLUTION PAR MSOLVE (optionnel, très lent à cause de FGLM) ---
    # Décommentez pour comparer — attention, peut prendre plusieurs minutes
    # if p.nbits() <= 12:
    #     print(f"\n[*] Méthode 2 : msolve externe (F4 + FGLM)")
    #     start = time.time()
    #     solutions, _ = resoudre_systeme(eqs_mq, R_mq, methode="msolve")
    #     dt_msolve = time.time() - start
    #     if solutions is not None:
    #         print(f"    Temps : {dt_msolve:.3f}s — {len(solutions)} solutions")
    #     else:
    #         print(f"    Temps : {dt_msolve:.3f}s — pas de solution / timeout")

    return dt_euler

# ═══════════════════════════════════════════════════════════════════════════
#  EXEMPLES D'UTILISATION
# ═══════════════════════════════════════════════════════════════════════════

# 1. Toy Example (p petit — les deux méthodes fonctionnent)
execution_complet(1009, 42, 6)

# 2. Exemple Perret (p grand — seul Euler-GCD fonctionne si p pas trop gros)
#    Note : pour p ≈ 2^80, le polynôme u^p - u est trop gros (deg = p).
#    On utilise alors la force brute ou un solveur spécialisé.
p_ex1 = 0xfffffffffffffffffffdd
K_ex1 = 0x27aaa97c746c22e12d10
print(f"\n{'='*60}")
print(f"  Exemple Perret : p = {hex(p_ex1)} ({p_ex1.nbits()} bits)")
print(f"  Euler-GCD inapplicable (deg p trop élevé).")
print(f"  Ce cas montre la limite de sécurité du Legendre-PRF.")
print(f"{'='*60}")
seq_ex1 = generateur_b_i(p_ex1, K_ex1, 5)
print(f"  Séquence : {seq_ex1}")
eqs, R = generer_equations_optimise(p_ex1, seq_ex1)
print("  Équations (forme GB optimisée, sans field eq.) :")
afficher_equations_simplifiees(eqs, p_ex1)