
def get_non_quadratic_residue(p):
    F = GF(p)
    for k in range(2, 2000):
        if legendre_symbol(k, p) == -1:
            return F(k)
    r = F.gen()
    while r.is_square():
        r = r + 1
    return r

def generer_sequence_legendre(p, K, longueur):
    sequence = []
    for i in range(longueur):
        sym = legendre_symbol(K + i, p)
        sequence.append(sym)
    return sequence

def generer_systeme_equations(p, sequence_symboles):
    n = len(sequence_symboles)
    F = GF(p)
    
    R = PolynomialRing(F, names=['x%d' % i for i in range(n)], order='degrevlex')
    x = R.gens()
    
    r = get_non_quadratic_residue(p)
    print(f"[*] Paramètre r utilisé (non-résidu) : {r}")

    equations = []

    for i in range(n - 1):
        b_curr = sequence_symboles[i]
        b_next = sequence_symboles[i+1]
        eq = 0

        # Cas 1: (1, 1) -> x_{i+1}^2 - x_i^2 = 1
        if b_curr == 1 and b_next == 1:
            eq = x[i+1]**2 - x[i]**2 - 1
        
        # Cas 2: (-1, -1) -> x_{i+1}^2 - x_i^2 = r
        elif b_curr == -1 and b_next == -1:
            eq = x[i+1]**2 - x[i]**2 - r
        
        # Cas 3: (1, -1) -> x_{i+1}^2 - r*x_i^2 = r
        elif b_curr == 1 and b_next == -1:
            eq = x[i+1]**2 - r*x[i]**2 - r
            
        # Cas 4: (-1, 1) -> x_{i+1}^2 - r^-1*x_i^2 = 1
        elif b_curr == -1 and b_next == 1:
            eq = r*x[i+1]**2 - x[i]**2 - r
            
        equations.append(eq)

    
    field_eqs = []
    if p.nbits() < 20: 
        print("[*] INFO: p est petit, ajout des équations de corps x^p - x.")
        for i in range(n):
            field_eqs.append(x[i]**p - x[i])
    else:
        print(f"[*] INFO: p est grand ({p.nbits()} bits). Équations de corps ignorées pour éviter OverflowError.")
        print("    -> La résolution repose sur le caractère surdéterminé du système quadratique.")

    return R, equations + field_eqs

def verification_exemple_1():
    print("\n--- DÉBUT VALIDATION EXEMPLE 1 ---")
    
    p_ex1 = 0xfffffffffffffffffffdd 
    K_ex1 = 0x27aaa97c746c22e12d10
    l_ex1 = 5
    
    print(f"p = {hex(p_ex1)}")
    print(f"K = {hex(K_ex1)}")
    
    seq = generer_sequence_legendre(p_ex1, K_ex1, l_ex1)
    
    seq_attendue = [1, 1, -1, -1, 1]
    
    print(f"Séquence générée : {seq}")
    print(f"Séquence attendue: {seq_attendue}")
    
    if seq == seq_attendue:
        print(">>> SUCCÈS : La séquence correspond parfaitement au document !")
    else:
        print(">>> ÉCHEC : La séquence ne correspond pas.")
        return

    print("\nGénération du système d'équations...")
    R, systeme = generer_systeme_equations(p_ex1, seq)
    
    print(f"Nombre d'équations générées : {len(systeme)}")
    print("Affichage des équations simplifiées (premières lignes) :")
    
    for i, eq in enumerate(systeme):
        print(f"Eq {i+1}: {eq}")

    print("--- FIN VALIDATION ---\n")

if __name__ == "__main__":
    verification_exemple_1()
