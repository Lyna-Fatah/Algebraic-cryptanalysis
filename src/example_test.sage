load("test.sage")
load("generateur_eq.sage")

def execution_complet(p, K, n):
    """
    Automatise le pipeline de cryptanalyse algébrique pour une instance donnée.
    Objectif 1 : Modularisation et automatisation.
    """
    print(f"\n" + "="*60)
    print(f"ÉXÉCUTION DU PIPELINE : p = {hex(p)}, n = {n}")
    print("="*60)

    # --- 1. GÉNÉRATION DE DONNÉES ---
    # Génère la séquence de Legendre servant de base à l'attaque
    seq = generateur_b_i(p, K, n)
    print(f"[*] Séquence de Legendre générée : {seq}")

    # --- 2. MODÉLISATION ---
    # Recherche du premier non-résidu quadratique r pour la modélisation
    F = GF(p)
    r = F(0)
    for k in range(2, 2000):
        if legendre_symbol(k, p) == -1:
            r = F(k)
            break
    
    # Système 1 : Équations quadratiques sparses (Modélisation MQ)
    eqs_mq, R_mq = generer_equations_legendre(p, seq)
    print("Les équations ont été générées :")
    afficher_equations_simplifiees(eqs_mq, p)
    
    # ... (Résolution) ...
    import time 
    start = time.time()
    solutions, base = resoudre_systeme(eqs_mq, R_mq)
    end = time.time()
    solve_time = end - start
    print("La solution trouvée est :", solutions)
    
    res = verification_solution_autonome(R_mq, solutions, p, seq, r)
    
    # Gestion du retour tuple (est_valide, K_trouve)
    if isinstance(res, tuple):
        est_valide, K_trouve = res
        print(f"Le K_secret initial : {K} et le K trouvé : {K_trouve}")
        if K % p == K_trouve % p:
            print(">>> SUCCÈS : La clé correspond parfaitement !")
        else:
            print(">>> INFO : Une clé collisionnelle a été trouvée (K different mais b_i identiques).")
    else:
        print("[!] Aucune solution cohérente trouvée.")

    return solve_time

# --- EXEMPLES D'UTILISATION ---

# 1. Validation sur le Toy Example (p petit)
execution_complet(1009, 42, 6)

# 2. Validation sur l'Exemple 1 du document Perret (Grand p)
p_ex1 = 0xfffffffffffffffffffdd
K_ex1 = 0x27aaa97c746c22e12d10
execution_complet(p_ex1, K_ex1, 5)