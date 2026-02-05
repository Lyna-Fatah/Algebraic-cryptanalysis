load("generateur_eq.sage")

p_test = 17
K_secret = 7
longueur = 5

seq_test = [legendre_symbol(K_secret + i, p_test) for i in range(longueur)]

print(f"Premier p: {p_test}")
print(f"Séquence observée: {seq_test}")

# Appel de votre fonction
systeme, Anneau = generer_equations_legendre(p_test, seq_test)

print(f"\nSystème d'équations généré ({len(systeme)} équations):")
for eq in systeme:
    print(f"{eq} = 0")