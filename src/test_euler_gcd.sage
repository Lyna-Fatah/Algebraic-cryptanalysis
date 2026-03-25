# Test du solveur Euler-GCD vs brute-force
load("generateur_eq.sage")

import time

def test_euler_gcd():
    print("="*60)
    print("  TEST : resolution_euler_gcd vs recherche_cle_directe")
    print("="*60)

    test_cases = [
        (1009, 42, 6),
        (2311, 100, 7),
        (317, 55, 8),
        (103, 17, 5),
        (random_prime(2^14, lbound=2^13), None, 6),
        (random_prime(2^16, lbound=2^15), None, 7),
    ]

    for p, K, n in test_cases:
        if K is None:
            K = randint(1, p-1)

        print(f"\n--- p={p} ({p.nbits()} bits), K={K}, n={n} ---")

        seq = []
        for i in range(n):
            seq.append(legendre_symbol(K + i, p))
        print(f"    Séquence : {seq}")

        # 1. Brute-force (référence)
        t0 = time.time()
        sols_bf = recherche_cle_directe(p, seq)
        t_bf = time.time() - t0
        print(f"    Brute-force : {len(sols_bf)} solutions en {t_bf:.4f}s")
        assert K in sols_bf, f"BUG: K={K} absent des solutions brute-force!"

        # 2. Euler-GCD
        t0 = time.time()
        sols_euler = resolution_euler_gcd(p, seq)
        t_euler = time.time() - t0
        print(f"    Euler-GCD   : {len(sols_euler)} solutions en {t_euler:.4f}s")

        # Vérification
        assert K in sols_euler, f"BUG: K={K} absent des solutions Euler-GCD!"
        assert set(sols_euler) == set(sols_bf), \
            f"MISMATCH: Euler={sorted(sols_euler)} vs BF={sorted(sols_bf)}"

        print(f"    ✓ Résultats identiques. K={K} retrouvé.")

    print("\n" + "="*60)
    print("  TOUS LES TESTS PASSENT !")
    print("="*60)

test_euler_gcd()
