def generer_equations_legendre(p, sequence_symboles):
    F = GF(p)
    n = len(sequence_symboles)
    R = PolynomialRing(F, names = ['x%d' % i for i in range(n)], order = 'degrevlex')
    x = R.gens()
    
    r = F(0)
    for k in range(2, p):
        if legendre_symbol(k, p) == -1:
            r = F(k)
            break
    
    if r == 0:
        raise ValueError("No non-residue!")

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
            eq = x[i+1]**2 - (F(1)/r)*x[i]**2 - 1
        
        equations.append(eq)

    field_eqs = []
    for i in range(n):
        field_eqs.append(x[i]**p - x[i])
    
    return equations + field_eqs, R