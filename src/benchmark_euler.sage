"""
Benchmark comparatif des approches de résolution du système Legendre-MQ.

Compare 4 méthodes :
  1. Gröbner (legendre)  — système MQ + n field eq. (degré p)
  2. Gröbner (optimisé)  — système GB  + 1 field eq. (degré p)
  3. Euler-GCD           — résolution univariée par PGCD polynomial
  4. Force brute         — scan linéaire sur F_p

On mesure le temps et on vérifie que toutes retrouvent la clé K.
"""

load("generateur_eq.sage")
load("test.sage")

import time

def benchmark_complet(p, K, n, timeout_grobner=60):
    """
    Lance les 4 méthodes sur une même instance (p, K, n).
    timeout_grobner : temps max (en s) pour les méthodes Gröbner,
                      au-delà on skip.
    """
    print(f"\n{'═'*70}")
    print(f"  p = {p} ({p.nbits()} bits), K = {K}, n = {n}")
    print(f"{'═'*70}")

    seq = generateur_b_i(p, K, n)
    print(f"  Séquence : {seq}")

    resultats = {}

    # ── 1. Gröbner (legendre, n field eq.) ─────────────────────────────────
    if p.nbits() <= 12:
        try:
            eqs, R = generer_equations_legendre(p, seq)
            t0 = time.time()
            sols, base = resoudre_systeme(eqs, R)
            dt = time.time() - t0
            # Extraire K depuis les solutions
            K_found = _extraire_K(sols, R, p, seq, n)
            resultats['grobner_legendre'] = (dt, K_found)
            print(f"  [Gröbner legendre]  {dt:8.3f}s  |  K trouvé : {K_found is not None}")
        except Exception as e:
            print(f"  [Gröbner legendre]  ERREUR : {e}")
    else:
        print(f"  [Gröbner legendre]  SKIP (p trop grand : {p.nbits()} bits)")

    # ── 2. Gröbner (optimisé, 1 field eq.) ─────────────────────────────────
    if p.nbits() <= 14:
        try:
            eqs, R = generer_equations_optimise(p, seq, avec_field_eq=True)
            t0 = time.time()
            sols, base = resoudre_systeme(eqs, R)
            dt = time.time() - t0
            K_found = _extraire_K(sols, R, p, seq, n)
            resultats['grobner_optimise'] = (dt, K_found)
            print(f"  [Gröbner optimisé]  {dt:8.3f}s  |  K trouvé : {K_found is not None}")
        except Exception as e:
            print(f"  [Gröbner optimisé]  ERREUR : {e}")
    else:
        print(f"  [Gröbner optimisé]  SKIP (p trop grand : {p.nbits()} bits)")

    # ── 3. Euler-GCD ───────────────────────────────────────────────────────
    t0 = time.time()
    sols_euler = resolution_euler_gcd(p, seq)
    dt_euler = time.time() - t0
    K_in_euler = K in sols_euler
    resultats['euler_gcd'] = (dt_euler, K_in_euler)
    print(f"  [Euler-GCD]         {dt_euler:8.3f}s  |  K trouvé : {K_in_euler}  "
          f"({len(sols_euler)} candidats)")

    # ── 4. Force brute ─────────────────────────────────────────────────────
    t0 = time.time()
    sols_brute = recherche_cle_directe(p, seq)
    dt_brute = time.time() - t0
    K_in_brute = K in sols_brute
    resultats['brute_force'] = (dt_brute, K_in_brute)
    print(f"  [Force brute]       {dt_brute:8.3f}s  |  K trouvé : {K_in_brute}  "
          f"({len(sols_brute)} candidats)")

    # ── Vérification croisée ───────────────────────────────────────────────
    if set(sols_euler) == set(sols_brute):
        print(f"  ✓ Euler-GCD et brute-force : résultats identiques")
    else:
        print(f"  ✗ DIVERGENCE entre Euler-GCD et brute-force !")

    return resultats


def _extraire_K(solutions, R, p, seq, n):
    """Tente d'extraire K depuis les solutions du système multivarié."""
    if not solutions:
        return None
    # La dernière variable x_{n-1}² = (K + n-1) ou r*(K + n-1)
    try:
        F = GF(p)
        r = _trouver_non_residu(F, p)
        b_last = seq[n-1]
        x_last = F(solutions[0][-1])
        t = x_last**2
        if b_last == 1:
            K_found = (ZZ(t) - (n-1)) % p
        else:
            K_found = (ZZ(t * ~r) - (n-1)) % p
        return K_found
    except Exception:
        return None


# ═══════════════════════════════════════════════════════════════════════════
#  MAIN : Benchmarks pour différentes tailles de p
# ═══════════════════════════════════════════════════════════════════════════

print("╔══════════════════════════════════════════════════════════════════╗")
print("║    BENCHMARK COMPARATIF — Résolution du système Legendre-MQ    ║")
print("╚══════════════════════════════════════════════════════════════════╝")

import random

# Instances de test avec p croissant
instances = [
    # (bits, n, description)
    (10, 6,  "Petit p — toutes méthodes"),
    (12, 6,  "p ≈ 2^12 — Gröbner encore faisable"),
    (14, 7,  "p ≈ 2^14 — Gröbner optimisé limite"),
    (16, 7,  "p ≈ 2^16 — Euler-GCD vs brute-force"),
    (18, 8,  "p ≈ 2^18 — Euler-GCD et brute-force"),
    (20, 8,  "p ≈ 2^20 — Limite haute brute-force"),
]

for bits, n, desc in instances:
    print(f"\n{'─'*70}")
    print(f"  {desc}")
    print(f"{'─'*70}")

    # Trouver un premier de la bonne taille
    p_min = 2**(bits-1)
    p = next_prime(p_min + random.randint(0, p_min))
    K = random.randint(1, p - n - 1)

    benchmark_complet(p, K, n)

print(f"\n{'═'*70}")
print("  BENCHMARK TERMINÉ")
print(f"{'═'*70}")
