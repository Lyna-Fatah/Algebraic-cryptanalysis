load("generateur_eq.sage")

def afficher_equations_simplifiees(equations, p):
    """
    Affiche les équations en convertissant les grands coefficients modulaires
    en petits entiers signés (ex: p-1 devient -1).
    """
    print(f"\n=== SYSTÈME SIMPLIFIÉ (Lisible pour humains) ===")
    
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

# Exemple 1 de la page 4

p_ex1 = 0xfffffffffffffffffffdd
K_ex1 = 0x27aaa97c746c22e12d10
l_ex1 = 5
sequence_ex1 = generateur_b_i(p_ex1, K_ex1, l_ex1)

eq_ex1, R_ex1 = generer_equations_legendre(p_ex1, sequence_ex1)

afficher_equations_simplifiees(eq_ex1, p_ex1)