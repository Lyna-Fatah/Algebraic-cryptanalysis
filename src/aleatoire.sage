import random

load("test.sage")
load("generateur_eq.sage")

def generer_sequence_legendre_K_aleatoire(p, n):
    F = GF(p)
    K = F(random.randint(0, p-1))

    sequence = []
    
    for i in range(n):
        symbole = legendre_symbol(K+i, p)
        sequence.append(int(symbole))

    return sequence, K

def generer_sequence_legendre_aleatoire(p, n):
    sequence = []

    for i in range(n):
        k = random.choice([-1, 1])
        sequence.append(int(k))

    return sequence

def tester_sequence_brute(p, n):
    sequence_fake = [random.choice([-1, 1]) for _ in range(n)]
    
    print(f"[*] Test avec une séquence aléatoire de taille {n}")
    
    equations, R = generer_equations_legendre(p, sequence_fake)
    
    I = R.ideal(equations)
    base = I.groebner_basis(algorithm='msolve')
    
    if base == [1]:
        print("Le système est incohérent : aucune clé K ne correspond à ce hasard.")
    else:
        print("Attention : Une solution a été trouvée par pur hasard !")
        print(I.variety())



p = 1011
n = 40
for i in range(10):
    print("On rentre dans la boucle: ", i)
    tester_sequence_brute(p, n)