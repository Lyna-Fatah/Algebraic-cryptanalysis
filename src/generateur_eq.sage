def generer_equations_legendre(p, sequence_symboles):
    F = GF(p)
    n = len(sequence_symboles)
    R = PolynomialRing(F, names = ['x%d' % i for i in range(n)], order = 'degrevlex')
    x = R.gens()
    
    r = F(0)
    for k in range(2, 2000):
        if legendre_symbol(k, p) == -1:
            r = F(k)
            break
    
    if r == 0:
        r = F.gen()
        while r.is_square():
            r = r + 1

    equations = []

    for i in range(n-1):
        b_curr = sequence_symboles[i]
        b_next = sequence_symboles[i+1]

        eq = 0

        if b_curr == 1 and b_next == 1:
            eq = x[i+1]**2 - x[i]**2 - 1
        
        elif b_curr == -1 and b_next == -1:
            eq = x[i+1]**2 - x[i]**2 - r
        
        elif b_curr == 1 and b_next == -1:
            eq = x[i+1]**2 - r*x[i]**2 - r
        
        elif b_curr == -1 and b_next == 1:
            eq = r*x[i+1]**2 - x[i]**2 - r
        
        equations.append(eq)

    field_eqs = []
 
    try:
        test_limite = x[0]**p

        for i in range(n):
            field_eqs.append(x[i]**p - x[i])
    except OverflowError:
        print(f"[*] INFO: p est trop grand (2^{p.nbits()}). Équations de corps ignorées pour éviter le crash.")
        pass
    
    return equations + field_eqs, R


def generer_equations_grobner(p, sequence_symboles):
    F = GF(p)
    n = len(sequence_symboles)
    R = PolynomialRing(F, names = ['x%d' % i for i in range(n)], order = 'degrevlex')
    x = R.gens()
    
    r = F(0)
    for k in range(2, 2000):
        if legendre_symbol(k, p) == -1:
            r = F(k)
            break
    
    if r == 0:
        r = F.gen()
        while r.is_square():
            r = r + 1

    equations = []

    b = sequence_symboles[n-1]

    for i in range(n-1):
        b_curr = sequence_symboles[i]

        eq = 0

        if b_curr == 1 and b == 1:
            eq = x[i]**2 - x[n-1]**2 + (n-1-i)
        
        elif b_curr == -1 and b == -1:
            eq = x[i]**2 - x[n-1]**2 + r*(n-1-i)
        
        elif b_curr == 1 and b == -1:
            eq = r*x[i]**2 - x[n-1]**2 + r*(n-1-i)
        
        elif b_curr == -1 and b == 1:
            eq = x[i]**2 - r*x[n-1]**2 + r*(n-1-i)
        
        equations.append(eq)

    field_eqs = []
 
    try:
        test_limite = x[0]**p

        for i in range(n):
            field_eqs.append(x[i]**p - x[i])
    except OverflowError:
        print(f"[*] INFO: p est trop grand (2^{p.nbits()}). Équations de corps ignorées pour éviter le crash.")
        pass
    
    return equations + field_eqs, R


# ═══════════════════════════════════════════════════════════════════════════
# FONCTIONS OPTIMISÉES — Résolution accélérée du système Legendre-MQ
# ═══════════════════════════════════════════════════════════════════════════

def _trouver_non_residu(F, p):
    """Trouve le plus petit non-résidu quadratique modulo p."""
    r = F(0)
    for k in range(2, 2000):
        if legendre_symbol(k, p) == -1:
            r = F(k)
            break
    if r == 0:
        r = F.gen()
        while r.is_square():
            r = r + 1
    return r


def generer_equations_optimise(p, sequence_symboles, avec_field_eq=True):
    """
    Système optimisé : forme de Gröbner (Thm 3.1, Seres et al.) + 1 SEULE
    équation de corps au lieu de n.

    Chaque eq. relie x_i² à x_{n-1}² (bivarié, degré 2).
    Une unique eq. x_{n-1}^p - x_{n-1} = 0 suffit à rendre le système 0-dim,
    car les n-1 eq. quadratiques propagent la contrainte à toutes les variables.

    Gain : on passe de n polynômes de degré p à UN SEUL.

    Comparaison :
        generer_equations_legendre : (n-1) eq. deg 2 + n eq. deg p  → 2n-1 eq.
        generer_equations_optimise : (n-1) eq. deg 2 + 1 eq. deg p  → n eq.
    """
    F = GF(p)
    n = len(sequence_symboles)
    R = PolynomialRing(F, names=['x%d' % i for i in range(n)], order='degrevlex')
    x = R.gens()

    r = _trouver_non_residu(F, p)
    r_inv = ~r

    equations = []
    b_last = sequence_symboles[n-1]

    for i in range(n-1):
        b_i = sequence_symboles[i]

        if b_last == 1 and b_i == 1:
            eq = x[i]**2 - x[n-1]**2 + F(n-1-i)
        elif b_last == 1 and b_i == -1:
            eq = x[i]**2 - r*x[n-1]**2 + r*F(n-1-i)
        elif b_last == -1 and b_i == 1:
            eq = x[i]**2 - r_inv*x[n-1]**2 + F(n-1-i)
        elif b_last == -1 and b_i == -1:
            eq = x[i]**2 - x[n-1]**2 + r*F(n-1-i)

        equations.append(eq)

    # UNE SEULE équation de corps sur x_{n-1} (le gain décisif)
    if avec_field_eq:
        try:
            _ = x[n-1]**p  # test overflow avant construction
            equations.append(x[n-1]**p - x[n-1])
        except OverflowError:
            print(f"[*] INFO: p trop grand (2^{p.nbits()}). Eq. de corps ignorée.")

    return equations, R


def recherche_cle_directe(p, sequence_symboles):
    """
    Recherche directe de K par scan sur F_p. Complexité O(p).
    Très rapide pour p petit/moyen (< ~2^20), sans aucun calcul de Gröbner.

    Retourne la liste des clés K candidates compatibles avec la séquence.
    """
    n = len(sequence_symboles)
    solutions = []

    for K_candidat in range(p):
        match = True
        for i in range(n):
            if legendre_symbol(K_candidat + i, p) != sequence_symboles[i]:
                match = False
                break
        if match:
            solutions.append(K_candidat)

    return solutions


# ═══════════════════════════════════════════════════════════════════════════
# APPROCHE EULER-GCD — Résolution univariée par critère d'Euler + PGCD
# ═══════════════════════════════════════════════════════════════════════════
#
# Idée : On remplace les field equations (degré p, multivariées) par des
# contraintes univariées basées sur le critère d'Euler :
#
#   (K+i)^((p-1)/2) ≡ b_i  (mod p)     (Euler's criterion)
#
# Avec le changement de variable u = K + (n-1), on obtient pour chaque i :
#   (u - (n-1-i))^((p-1)/2) ≡ b_i  (mod p)
#
# Ce sont des polynômes UNIVARIÉS en u de degré (p-1)/2.
# On intersecte leurs zéros par PGCD dans F_p[u] pour trouver K.
#
# Avantage : aucun calcul de base de Gröbner, complexité O(n·p·log²(p)).
# ═══════════════════════════════════════════════════════════════════════════

def generer_equations_euler(p, sequence_symboles):
    """
    Génère des équations basées sur le critère d'Euler (degré (p-1)/2)
    au lieu des field equations (degré p).

    Pour chaque position i, on a :
        (K + i)^((p-1)/2) = b_i  dans F_p

    Avec la substitution u = K + (n-1) :
        (u - c_i)^((p-1)/2) - b_i = 0   où c_i = n-1-i

    Retourne les polynômes univariés dans F_p[u].
    """
    F = GF(p)
    n = len(sequence_symboles)
    T = PolynomialRing(F, 'u')
    u = T.gen()

    equations = []
    for i in range(n):
        b_i = F(sequence_symboles[i])
        c_i = F(n - 1 - i)
        # (u - c_i)^((p-1)/2) - b_i = 0
        eq = (u - c_i)**((p-1)//2) - b_i
        equations.append(eq)

    return equations, T


def resolution_euler_gcd(p, sequence_symboles):
    """
    Résout le système Legendre-MQ par réduction univariée + PGCD polynomial.

    Méthode (critère d'Euler dans F_p[u]) :
    ──────────────────────────────────────
    1. Substitution u = K + (n-1) pour tout ramener à une seule inconnue
    2. Pour chaque symbole b_i, la contrainte d'Euler donne :
           (u - (n-1-i))^((p-1)/2) ≡ b_i   (mod p)
    3. On calcule ces puissances MODULO un polynôme accumulateur g
       (initialement g = u^p - u, dont les racines sont tout F_p)
    4. Le PGCD réduit g à chaque étape, ne gardant que les u compatibles
    5. Les racines du g final donnent les K candidats

    Complexité : O(n · p · log²(p)) — polynomial en p.
    Applicable pour p ≈ 2^20 à 2^25 (au-delà de la force brute).

    Retourne la liste des clés K candidates.
    """
    F = GF(p)
    n = len(sequence_symboles)
    e = (p - 1) // 2  # exposant d'Euler

    T = PolynomialRing(F, 'u')
    u = T.gen()

    # Polynôme initial : u^p - u (ses racines = tout F_p)
    g = u**p - u

    for i in range(n):
        b_i = F(sequence_symboles[i])
        c_i = F(n - 1 - i)

        # Contrainte : (u - c_i)^e ≡ b_i (mod g)
        # On calcule (u - c_i)^e mod g par exponentiation rapide
        f_i = u - c_i
        # pow(poly, exp, mod) fait l'exponentiation modulaire dans Sage
        h_i = pow(f_i, e, g) - b_i

        # Intersection : PGCD de g et h_i
        g = gcd(g, h_i)

        if g.degree() <= 0:
            break

        print(f"    [Euler-GCD] Contrainte {i+1}/{n} appliquée, "
              f"deg(g) = {g.degree()} (candidats restants)")

    # Extraction des racines u = K + (n-1)
    racines = g.roots(multiplicities=False)

    solutions = []
    for u_val in racines:
        K_cand = (ZZ(u_val) - (n - 1)) % p
        solutions.append(K_cand)

    return solutions