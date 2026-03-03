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
            eq = x[i]**2 - x[n-1]**2 + r*(n-1-i)
        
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