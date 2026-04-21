# Fichier : section_D_coniques.sage

def tester_genre_geometrique(max_n=6):
    """
    Calcule le genre de la courbe d'intersection des observations 
    pour prouver la perte de la structure de groupe abélien (Section D).
    """
    print("\n" + "="*60)
    print(" EXPLORATION GÉOMÉTRIQUE : SECTION D (CONIQUES DE PELL)")
    print("="*60)
    print("[*] Objectif : Vérifier si une structure de groupe (genre <= 1)")
    print("    est exploitable pour n observations.\n")

    for n in range(2, max_n + 1):
        # Pour n observations, on a n variables (x_0 à x_{n-1})
        # Pour faire de la géométrie algébrique propre et calculer le genre, 
        # on se place dans un espace projectif, ce qui ajoute une variable 
        # d'homogénéisation 'z'.
        # On utilise QQ (les rationnels) car le genre géométrique est un invariant 
        # algébrique et SageMath le calcule beaucoup plus vite sur QQ que sur F_p.
        P = ProjectiveSpace(QQ, n, 'v')
        vars = P.gens()
        x = vars[:-1] # Nos variables x_i
        z = vars[-1]  # La variable d'homogénéisation

        equations = []
        
        # On construit l'intersection des coniques (n-1 équations pour lier les n variables)
        for i in range(n - 1):
            # Équation de base : x_i^2 - x_{n-1}^2 = c_i
            # En projectif, on multiplie la constante par z^2
            c_i = (n - 1) - i 
            eq = x[i]^2 - x[n-1]^2 + c_i * z^2
            equations.append(eq)

        # Création de la courbe algébrique issue de l'intersection
        C = Curve(equations, P)
        
        try:
            g = C.genus()
            print(f"[*] n = {n} observations (Intersection de {len(equations)} quadriques)")
            print(f"    -> Genre géométrique calculé : g = {g}")
            
            if g == 0:
                print("    -> Conclusion : Courbe Rationnelle (n trop petit pour trouver K)")
            elif g == 1:
                print("    -> Conclusion : Courbe Elliptique (Loi de groupe OK, mais n trop petit)")
            else:
                print("    -> Conclusion : g > 1. IMPASSE (Perte de la structure de groupe abélien)")
            print("-" * 60)
        except Exception as e:
            print(f"    -> Erreur lors du calcul pour n={n} : {e}")

# Lancement du test de n=2 à n=6
tester_genre_geometrique(6)