import time

# ==========================================
# 1. LA CIBLE (Défense)
# ==========================================
class LegendrePRF:
    def __init__(self, p, K=None):
        self.p = p
        self.F = GF(p)
        self.K = self.F.random_element() if K is None else self.F(K)
            
    def evaluate(self, i):
        valeur = self.K + self.F(i)
        return kronecker(valeur, self.p) 

    def generate_sequence(self, n):
        return [self.evaluate(i) for i in range(n)]

# ==========================================
# 2. L'ATTAQUANT (Cryptanalyse Univariée)
# ==========================================
def attaque_euler_gcd(p, sequence_interceptee):
    F = GF(p)
    R.<u> = PolynomialRing(F)
    g = u^p - u # Initialisation avec tous les candidats possibles

    print("\n[*] Lancement de l'attaque Euler-GCD...")
    for i, b_i in enumerate(sequence_interceptee):
        # On construit le polynôme du critère d'Euler
        base = u + i
        exp = (p - 1) // 2
        h_i = pow(base, exp, g) - F(b_i)
        
        # On filtre les candidats par PGCD
        g = g.gcd(h_i)
        
        # Condition d'arrêt : on a trouvé une clé unique
        if g.degree() == 1:
            print(f"    -> Clé isolée avec succès après {i+1} itérations !")
            break
            
        elif g.degree() == 0:
            print(f"    -> Échec : Aucun candidat restant après {i+1} itérations.")
            break

    return g.roots(multiplicities=False)

# ==========================================
# 3. SCÉNARIO DE SIMULATION
# ==========================================
if __name__ == "__main__":
    # On choisit un très grand nombre premier (p proche de 2^20 comme dans votre rapport)
    # C'est ici que l'approche MQ (msolve/Gröbner) aurait complètement planté !
    p = 1048583 
    n_obs = 35 # Le nombre d'observations nécessaires est d'environ log2(p)
    
    print(f"=====================================================")
    print(f" SIMULATION CRYPTANALYSE : FONCTION PRF DE LEGENDRE")
    print(f"=====================================================")
    
    # 1. Instanciation de la victime
    cible = LegendrePRF(p)
    print(f"\n[VICTIME] Serveur initialisé avec p = {p}")
    print(f"[VICTIME] La clé secrète générée est K = {cible.K} (Cachée à l'attaquant)")
    
    # L'attaquant écoute le réseau et intercepte n_obs valeurs
    sequence_b = cible.generate_sequence(n_obs)
    print(f"\n[ATTAQUANT] Interception d'une séquence de {n_obs} bits...")
    # print(f"[ATTAQUANT] Séquence : {sequence_b}")
    
    # 2. L'attaquant lance son algorithme univarié
    t0 = time.time()
    cles_trouvees = attaque_euler_gcd(p, sequence_b)
    t1 = time.time()
    
    # 3. Vérification du résultat
    print(f"\n====================== RÉSULTAT =====================")
    print(f"Temps d'exécution de l'attaque : {t1 - t0:.4f} secondes")
    print(f"Clé(s) candidate(s) trouvée(s) : {cles_trouvees}")
    
    if cible.K in cles_trouvees:
        print(f"-> SUCCÈS TOTAL ! L'attaquant a retrouvé la clé secrète : {cible.K}")
    else:
        print(f"-> ÉCHEC de l'attaque.")
