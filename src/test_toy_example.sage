def test_toy_example():
    p = 1009
    n = 4
    K = 42
    F = GF(p)
    
    # génération de la séquence de Legendre 
    seq = [legendre_symbol(K + i, p) for i in range(n)]
    print(f"[*] Clé secrète K = {K}")
    print(f"[*] Séquence générée : {seq}")

    # recherche du non-résidu r
    r = F(2)
    while legendre_symbol(r, p) != -1:
        r += 1
        
    # l'ordre 'lex' est indispensable pour la forme triangulaire 
    R = PolynomialRing(F, names=['x%d' % i for i in range(n)], order='lex')
    x = R.gens()
    
    equations = []
    # construction des équations quadratiques
    for i in range(n - 1):
        if seq[i] == 1 and seq[i+1] == 1:
            equations.append(x[i+1]**2 - x[i]**2 - 1)
        elif seq[i] == -1 and seq[i+1] == -1:
            equations.append(x[i+1]**2 - x[i]**2 - r)
        elif seq[i] == 1 and seq[i+1] == -1:
            equations.append(x[i+1]**2 - r*x[i]**2 - r)
        elif seq[i] == -1 and seq[i+1] == 1:
            equations.append(r*x[i+1]**2 - x[i]**2 - r)

    # ajout des équations de corps (car p est petit)
    for i in range(n):
        equations.append(x[i]**p - x[i])
        
    print("\n[*] calcul de la base de Gröbner en cours...")
    I = R.ideal(equations)
    B = I.groebner_basis()
    
    print("\n[*] Base de Gröbner obtenue :")
    for poly in B:
        print(poly, "= 0")

test_toy_example()
