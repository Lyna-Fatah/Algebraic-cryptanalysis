load("generateur_eq.sage")

def afficher_equations_simplifiees(equations, p):
    """
    Affiche les équations en convertissant les grands coefficients modulaires
    en petits entiers signés (ex: p-1 devient -1).
    """
    print(f"\n=== SYSTÈME SIMPLIFIÉ ===")

    if not isinstance(p, (Integer, int)):
        # On récupère la caractéristique du corps fini de l'anneau
        p = equations[0].base_ring().characteristic()
    
    if not equations:
        print("Aucune équation.")
        return

    R = equations[0].parent()
    vars_str = [str(v) for v in R.gens()]
    
    for idx, poly in enumerate(equations):
        # On récupère les coefficients sous forme de dictionnaire
        coeffs_dict = poly.dict()
        terms_to_print = []
        
        # On trie pour l'affichage (ordre décroissant des variables)
        sorted_exponents = sorted(coeffs_dict.keys(), reverse=True)
        
        for exp_tuple in sorted_exponents:
            val_modulaire = coeffs_dict[exp_tuple]
            
            # --- CORRECTION ICI : Conversion explicite en Entier (Z) ---
            coeff_int = ZZ(val_modulaire) 
            
            # Si le coeff est plus grand que p/2, on le considère négatif
            if coeff_int > p // 2:
                coeff_signed = coeff_int - p
            else:
                coeff_signed = coeff_int
            
            # --- Fin de la correction ---

            # Construction de la chaîne pour la variable (ex: x0^2)
            monome_str = ""
            has_var = False
            for i, power in enumerate(exp_tuple):
                if power > 0:
                    monome_str += f"{vars_str[i]}"
                    if power > 1:
                        monome_str += f"^{power}"
                    has_var = True
            
            # Formatage propre (gestion du + et du -)
            if coeff_signed == 0:
                continue
                
            term_str = ""
            
            # Gestion du signe
            if coeff_signed > 0:
                if terms_to_print: term_str += "+ " # Pas de + pour le 1er terme
                if coeff_signed != 1 or not has_var:
                    term_str += f"{coeff_signed}"
                    if has_var: term_str += "*"
            else:
                term_str += "- " # Le moins est explicite
                val_abs = abs(coeff_signed)
                if val_abs != 1 or not has_var:
                    term_str += f"{val_abs}"
                    if has_var: term_str += "*"
            
            term_str += monome_str
            terms_to_print.append(term_str)
            
        full_eq = "".join(terms_to_print)
        print(f"Eq {idx+1}: {full_eq} = 0")

def generateur_b_i(p, K, l):
    sequence = []
    for i in range(l):
        symbole = legendre_symbol(K + i, p)
        sequence.append(symbole)
    return sequence

def resoudre_systeme(equations, R):
    """
    Calcule la base de Gröbner et extrait les solutions si possible.
    """
    print(f"[*] Calcul de la base de Gröbner pour {R.ngens()} variables...")
    I = R.ideal(equations)
    # Calcul de la base (msolve peut être utilisé ici par Sage en tâche de fond)
    base = I.groebner_basis(algorithm='msolve')
    
    try:
        # Tente d'extraire les points si le système est de dimension 0
        solutions = I.variety()
        return solutions, base
    except:
        return None, base

def verification_solution_autonome(R, solutions, p, sequence, r):
    F = GF(p)
    inv_r = ~F(r)
    
    if not solutions:
        print("[!] Aucune solution à vérifier.")
        return False

    for idx, sol in enumerate(solutions):
        print(f"\n--- Analyse de la Solution n°{idx+1} ---")
        
        # ÉTAPE A : Extraire le K candidat à partir de x0
        # On sait que x0^2 = r^{L_K(0)} * K (où L_K(0) est 0 si b0=1, 1 sinon)
        x0_val = F(sol[R.gen(0)])
        b0 = sequence[0]
        
        if b0 == 1:
            K_candidat = (x0_val^2) % p
        else:
            K_candidat = (x0_val^2 * inv_r) % p
            
        print(f"[*] Clé potentielle extraite : {hex(K_candidat)}")
        
        # ÉTAPE B : Vérifier la cohérence de TOUS les autres x_i avec ce K
        coherence_totale = True
        for i in range(len(sequence)):
            xi_val = F(sol[R.gen(i)])
            bi = sequence[i]
            
            # Calcul de la valeur théorique que xi^2 devrait avoir pour ce K
            if bi == 1:
                attendu = F(K_candidat + i)
            else:
                attendu = F(r * (K_candidat + i))
            
            if xi_val^2 != attendu:
                print(f"  [X] Incohérence à x{i}: attendu {attendu}, obtenu {xi_val^2}")
                coherence_totale = False
                break
        
        if coherence_totale:
            print(f"  [V] SOLUTION COHÉRENTE : La clé retrouvée est {hex(K_candidat)}")
            return True, K_candidat # On retourne la clé trouvée
            
    return False, None