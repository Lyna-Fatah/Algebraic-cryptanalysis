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

def _appeler_msolve_externe(equations, R, timeout_sec=300):
    """
    Appelle le binaire msolve directement via la ligne de commande.
    Nécessaire car Sage < 9.7 ne supporte pas algorithm='msolve'.

    Retourne la sortie brute de msolve (str) ou None si échec.
    Note : msolve écrit la parametrisation dans le fichier -o UNIQUEMENT
    quand le calcul est terminé. On utilise -o dans /tmp pour fiabilité.
    """
    import subprocess, tempfile, os

    p = R.base_ring().characteristic()
    var_names = [str(v) for v in R.gens()]

    # Utiliser /tmp pour les fichiers (chemin natif Linux, plus rapide)
    infile = tempfile.mktemp(suffix='.ms', dir='/tmp')
    outfile = infile + '.out'

    with open(infile, 'w') as f_in:
        f_in.write(','.join(var_names) + '\n')
        f_in.write(str(p) + '\n')
        for i, eq in enumerate(equations):
            line = str(eq)
            if i < len(equations) - 1:
                line += ','
            f_in.write(line + '\n')

    try:
        result = subprocess.run(
            ['msolve', '-f', infile, '-o', outfile, '-v', '0'],
            capture_output=True, text=True, timeout=timeout_sec
        )
        if result.returncode != 0:
            print(f"[*] msolve erreur (code {result.returncode})")
            return None
        if os.path.exists(outfile) and os.path.getsize(outfile) > 0:
            with open(outfile, 'r') as f_out:
                return f_out.read().strip()
        return None
    except FileNotFoundError:
        return None
    except subprocess.TimeoutExpired:
        print(f"[*] msolve timeout ({timeout_sec}s)")
        return None
    finally:
        for f in (infile, outfile):
            if os.path.exists(f):
                os.unlink(f)


def _parser_sortie_msolve(output_str, R):
    """
    Parse la sortie de msolve (paramétrisation rationnelle sur F_p)
    et retourne une liste de dicts {var: val} compatible avec I.variety().

    Format msolve (dim 0, F_p) :
      [0, [p, nreal, ncomplex, [vars..., 'A'], [degs],
           [1, [[deg_elim, [coeffs_elim]],
                [deg_lc, [coeffs_lc]],
                [[[deg_i, [coeffs_i]]] ...]
           ]]]]
    Le polynôme éliminant w(A) a pour racines les valeurs de la dernière variable.
    Pour chaque racine a, x_i = param_i(a) / lc(a) mod p.
    """
    if output_str is None:
        return None

    # Cas sans solution
    if output_str.strip().startswith('[-1]'):
        return []

    # Cas dimension > 0
    if '-1,[]' in output_str:
        return None

    F = R.base_ring()
    p = F.characteristic()
    var_names = [str(v) for v in R.gens()]
    n = len(var_names)

    try:
        # Retirer le ':' final si présent
        s = output_str.rstrip().rstrip(':')
        data = sage_eval(s)

        if not isinstance(data, list) or data[0] != 0:
            return None

        info = data[1]
        # info = [p, nreal, ncomplex, [vars..., 'A'], [degs], [1, [parametrisation]]]
        param_block = info[5]  # [1, [...]]
        parametrisation = param_block[1]

        # parametrisation = [[deg_elim, coeffs], [deg_lc, coeffs], [[[deg, coeffs]]...]]
        elim_deg, elim_coeffs = parametrisation[0]
        lc_deg, lc_coeffs = parametrisation[1]
        var_params = parametrisation[2]  # liste de [[deg, coeffs]] pour chaque variable

        # Construire les polynômes dans F_p[A]
        T = PolynomialRing(F, 'A')
        A = T.gen()

        def coeffs_to_poly(coeffs):
            return T(coeffs)

        w = coeffs_to_poly(elim_coeffs)    # polynôme éliminant
        lc = coeffs_to_poly(lc_coeffs)     # dénominateur commun

        param_polys = []
        for vp in var_params:
            _, c = vp[0]  # chaque élément est [deg, coeffs]
            param_polys.append(coeffs_to_poly(c))

        # Trouver les racines du polynôme éliminant
        racines = w.roots(multiplicities=False)

        solutions = []
        for a in racines:
            lc_val = lc(a)
            if lc_val == 0:
                continue
            lc_inv = ~lc_val
            sol = {}
            for i in range(n):
                sol[R.gen(i)] = F(param_polys[i](a) * lc_inv)
            solutions.append(sol)

        return solutions

    except Exception as e:
        print(f"[*] Erreur parsing msolve: {e}")
        return None


def resoudre_systeme(equations, R, methode="auto"):
    """
    Calcule la base de Gröbner et extrait les solutions si possible.

    methode :
      "auto"    — essaie msolve externe, puis Sage par défaut
      "msolve"  — msolve externe uniquement
      "sage"    — algorithme par défaut de Sage uniquement
    """
    print(f"[*] Calcul de la base de Gröbner pour {R.ngens()} variables...")
    I = R.ideal(equations)

    # Tenter msolve externe
    if methode in ("auto", "msolve"):
        msolve_out = _appeler_msolve_externe(equations, R)
        if msolve_out is not None:
            print(f"[*] msolve externe : calcul terminé.")
            solutions = _parser_sortie_msolve(msolve_out, R)
            if solutions is not None:
                print(f"[*] msolve : {len(solutions)} solution(s) trouvée(s).")
                return solutions, None
            else:
                print(f"[*] msolve : parsing échoué, fallback Sage...")

        if methode == "msolve":
            print("[!] msolve indisponible ou échoué.")
            return None, None

    # Fallback : Gröbner par défaut de Sage
    print("[*] Calcul via Sage (algorithme par défaut)...")
    base = I.groebner_basis()

    try:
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