import re

LN10 = 2.302585092994046

ATOMIC_MASS = {
    "H": 1.008, "He": 4.0026, "Li": 6.94, "Be": 9.0122, "B": 10.81, "C": 12.011, "N": 14.007, "O": 15.999,
    "F": 18.998, "Ne": 20.180, "Na": 22.990, "Mg": 24.305, "Al": 26.982, "Si": 28.085, "P": 30.974, "S": 32.06,
    "Cl": 35.45, "Ar": 39.948, "K": 39.098, "Ca": 40.078, "Sc": 44.956, "Ti": 47.867, "V": 50.942, "Cr": 51.996,
    "Mn": 54.938, "Fe": 55.845, "Co": 58.933, "Ni": 58.693, "Cu": 63.546, "Zn": 65.38, "Ga": 69.723, "Ge": 72.630,
    "As": 74.922, "Se": 78.971, "Br": 79.904, "Kr": 83.798, "Rb": 85.468, "Sr": 87.62, "Y": 88.906, "Zr": 91.224,
    "Nb": 92.906, "Mo": 95.95, "Tc": 98.0, "Ru": 101.07, "Rh": 102.91, "Pd": 106.42, "Ag": 107.87, "Cd": 112.41,
    "In": 114.82, "Sn": 118.71, "Sb": 121.76, "Te": 127.60, "I": 126.90, "Xe": 131.29, "Cs": 132.91, "Ba": 137.33,
    "La": 138.91, "Ce": 140.12, "Pr": 140.91, "Nd": 144.24, "Pm": 145.0, "Sm": 150.36, "Eu": 151.96, "Gd": 157.25,
    "Tb": 158.93, "Dy": 162.50, "Ho": 164.93, "Er": 167.26, "Tm": 168.93, "Yb": 173.05, "Lu": 174.97, "Hf": 178.49,
    "Ta": 180.95, "W": 183.84, "Re": 186.21, "Os": 190.23, "Ir": 192.22, "Pt": 195.08, "Au": 196.97, "Hg": 200.59,
    "Tl": 204.38, "Pb": 207.2, "Bi": 208.98, "Po": 209.0, "At": 210.0, "Rn": 222.0, "Fr": 223.0, "Ra": 226.0,
    "Ac": 227.0, "Th": 232.04, "Pa": 231.04, "U": 238.03, "Np": 237.0, "Pu": 244.0, "Am": 243.0, "Cm": 247.0,
    "Bk": 247.0, "Cf": 251.0, "Es": 252.0,
}
PERIODIC = set(ATOMIC_MASS)

MAX_IC = 6
MAX_DC = 16

PSEUDO_KNOWN = {
    "Acetate": "Ace", "Adipate": "Adi", "Edta": "Edt", "Malonate": "Mal", "Phthalat": "Pht", "Phthalate": "Pht",
    "Pyrophos": "Pyr", "Succinat": "Suc", "Succinate": "Suc", "Suberate": "Sub", "Ox": "Oxa", "Oxalate": "Oxa",
    "Citrate": "Cit", "Gluconate": "Glu", "Thiocyanate": "Scn", "Selenocyanate": "Secn", "Cyanide": "Cyn",
    "Benzoate": "Bnz", "Fulvate": "Fulv", "Humate": "Hum", "Formate": "Fmt", "Propionate": "Prp", "Butyrate": "But",
    "Lactate": "Lac", "Glycine": "Gly", "Salicylate": "Sal", "Tartrate": "Tar", "Nitrilo": "Nta", "Dtpa": "Dtp",
}

ELEM_TOKEN = re.compile(r"\[[^\]]*\]|[A-Z][a-z_]*")
FORMULA_TOKEN = re.compile(r"\[[^\]]*\]|\(|\)|[A-Z][a-z_]*|\d+\.?\d*(?:[eE][-+]?\d+)?|\.\d+")


class FormulaError(ValueError):
    pass


CHARGE_RE = re.compile(r"(?:([+-])(\d+\.?\d*|\.\d+)|(\++|-+))$")


def split_charge(name):
    s = name.strip()
    m = CHARGE_RE.search(s)
    if not m or m.start() == 0:
        return s, 0.0
    if m.group(1):
        q = float(m.group(2))
        z = q if m.group(1) == "+" else -q
    else:
        run = m.group(3)
        z = float(len(run)) if run[0] == "+" else -float(len(run))
    return s[:m.start()], z


def charge_suffix(z):
    if z == 0:
        return ""
    q = abs(z)
    qs = "" if abs(q - 1) < 1e-12 else ("%d" % round(q) if abs(q - round(q)) < 1e-12 else ("%g" % q))
    return ("+" if z > 0 else "-") + qs


def canonical_species(name):
    s = re.sub(r"\s+", "", name)
    if s in ("e-", "e"):
        return "e-"
    body, z = split_charge(s)
    return body + charge_suffix(z)


def composition(formula):
    f = re.sub(r"\s+", "", formula)
    if f == "e-":
        return {}, -1.0
    body, z = split_charge(f)
    total = {}
    for k, part in enumerate(body.split(":")):
        if not part:
            raise FormulaError("empty part in %r" % formula)
        mult = 1.0
        if k > 0:
            m = re.match(r"^(\d+\.?\d*|\.\d+)(.*)$", part)
            if m:
                mult, part = float(m.group(1)), m.group(2)
        comp = _composition_tokens(part, formula)
        for e, n in comp.items():
            total[e] = total.get(e, 0.0) + mult * n
    return {e: n for e, n in total.items() if abs(n) > 1e-12}, z


def _composition_tokens(part, formula):
    toks = FORMULA_TOKEN.findall(part)
    if "".join(toks) != part:
        raise FormulaError("cannot parse formula %r (characters %r)" % (formula, re.sub(FORMULA_TOKEN, "", part)))
    stack = [{}]
    i = 0
    while i < len(toks):
        t = toks[i]
        if t == "(":
            stack.append({})
            i += 1
        elif t == ")":
            if len(stack) == 1:
                raise FormulaError("unbalanced ')' in %r" % formula)
            grp = stack.pop()
            n = 1.0
            if i + 1 < len(toks) and re.match(r"^[\d.]", toks[i + 1]):
                n = float(toks[i + 1])
                i += 1
            for e, v in grp.items():
                stack[-1][e] = stack[-1].get(e, 0.0) + n * v
            i += 1
        elif re.match(r"^[\d.]", t):
            raise FormulaError("misplaced number %r in %r" % (t, formula))
        else:
            n = 1.0
            if i + 1 < len(toks) and re.match(r"^[\d.]", toks[i + 1]):
                n = float(toks[i + 1])
                i += 1
            stack[-1][t] = stack[-1].get(t, 0.0) + n
            i += 1
    if len(stack) != 1:
        raise FormulaError("unbalanced '(' in %r" % formula)
    return stack[0]


def gems_formula(phreeqc_formula, icmap, neutral_aqueous=False):
    f = re.sub(r"\s+", "", phreeqc_formula)
    if f == "e-":
        return "-"
    body, z = split_charge(f)
    parts = body.split(":")
    out = _rename(parts[0], icmap)
    for p in parts[1:]:
        m = re.match(r"^(\d+\.?\d*|\.\d+)?(.*)$", p)
        n, grp = m.group(1), m.group(2)
        out += "(%s)%s" % (_rename(grp, icmap), "" if n in (None, "1", "1.0") else n)
    if z:
        out += charge_suffix(z)
    elif neutral_aqueous:
        out += "@"
    return out


def _rename(s, icmap):
    return ELEM_TOKEN.sub(lambda m: icmap.get(m.group(0), m.group(0)), s)


def gems_composition(formula):
    f = formula.strip()
    if f == "-":
        return {}, -1.0
    f = f.rstrip("@")
    f = re.sub(r"\|[^|]*\|", "", f)
    body, z = split_charge(f)
    return _composition_tokens(body, formula), z


def ic_symbols(elements):
    out, used = {}, set()
    for e in elements:
        if e in PERIODIC:
            out[e] = e
            used.add(e)
    for e in elements:
        if e in out:
            continue
        cands = []
        if e in PSEUDO_KNOWN:
            cands.append(PSEUDO_KNOWN[e])
        if re.fullmatch(r"[A-Z][a-z]*", e) and len(e) <= MAX_IC:
            cands.append(e)
        words = [w for w in re.split(r"_+", e) if w]
        if len(words) > 1:
            cands.append((words[0][:3] + "".join(w[:3] for w in words[1:])).capitalize()[:MAX_IC])
        letters = re.sub(r"[^A-Za-z]", "", e) or "X"
        base = letters[0].upper() + letters[1:].lower()
        for n in (3, 4, 5, 6):
            cands.append(base[:n])
        cands += [base[:2] + c for c in base[2:]]
        cands += [base[:3] + str(i) for i in range(2, 10)]
        sym = None
        for c in cands:
            if re.fullmatch(r"[A-Z][a-z]*", c) and len(c) <= MAX_IC and c not in used and c not in PERIODIC \
                    and c != "Zz":
                sym = c
                break
        if sym is None:
            raise FormulaError("no GEMS symbol possible for element %r" % e)
        out[e] = sym
        used.add(sym)
    return out


STATE_TAGS = ("cr", "am", "mcr", "ncr", "s", "g", "l", "aq", "syn", "nat", "alpha", "beta", "gamma", "c", "a",
              "d", "ss", "ord", "dis", "hyd")
SAFE = re.compile(r"[^A-Za-z0-9()+\-@_.]")
WORD_ABBREV = [("Montmorillonite", "Mont"), ("Clinoptilolite", "Clino"), ("Becquerelite", "Becq"),
               ("Berthierine", "Berth"), ("Beidellite", "Beid"), ("Hemicarboaluminate", "Hemicarb"),
               ("Monocarboaluminate", "Monocarb"), ("Monosulfoaluminate", "Monosulf"), ("Hydrotalcite", "Hydrotal"),
               ("Saponite", "Sap"), ("Vermiculite", "Verm"), ("Chlorite", "Chl"), ("Illite", "Ill"),
               ("Smectite", "Smec"), ("smectite", "Smec"), ("monoclinic", "mono"), ("hexagonal", "hex"),
               ("Kaolinite", "Kaol"), ("Nontronite", "Nontr"), ("Ettringite", "Ettr"), ("ettringite", "ettr"),
               ("Hydrogarnet", "Hgarnet"), ("Katoite", "Kato"), ("Clinochlore", "Clinochl"),
               ("Tobermorite", "Tob"), ("Jennite", "Jen"), ("Amesite", "Ames"), ("Daphnite", "Daph"),
               ("Greenalite", "Green"), ("alpha", "alp"), ("beta", "bet"), ("gamma", "gam"), ("_hyd", "_hd"),
               ("Sodium-", "Na-"), ("Potassium-", "K-"), ("Calcium-", "Ca-"), ("Magnesium-", "Mg-"),
               ("Rhodochrosite", "Rhodochros"), ("Schwertmannite", "Schwertmann"), ("Carbonate", "Carb"),
               ("carbonate", "carb"), ("Hydroxide", "Hydrox"), ("hydroxide", "hydrox"), ("Sulfate", "Sulf"),
               ("sulfate", "sulf"), ("Chloride", "Chlor"), ("chloride", "chlor"), ("Phosphate", "Phos"),
               ("phosphate", "phos"), ("Silicate", "Sil"), ("silicate", "sil"), ("Hydrate", "Hyd"),
               ("hydrate", "hyd"), ("Ferrihydrite", "Ferrihyd"), ("Amorphous", "Am"), ("amorphous", "am")]


def gems_symbol(name, kind, icmap, neutral=False):
    s = re.sub(r"\s+", "_", name.strip()) if kind != "aq" else re.sub(r"\s+", "", name.strip())
    tag = r"\((?:%s)(?:[_,][a-z]+)?\)$" % "|".join(STATE_TAGS)
    if kind == "gas":
        s = re.sub(r"\(g\)$", "", s, flags=re.I)
    if kind == "aq":
        s = ELEM_TOKEN.sub(lambda m: icmap.get(m.group(0), m.group(0)), s)
    else:
        for long, short in icmap.items():
            if long != short and len(long) > 2:
                s = re.sub(r"(?<![A-Za-z])%s(?![a-z])" % re.escape(long), short, s)
    s = re.sub(r":(\d*\.?\d*)\(?H2O\)?", lambda m: "w" + (m.group(1) or "1"), s)
    s = re.sub(r"\((\d*\.?\d*)H2O\)", lambda m: "w" + (m.group(1) or "1"), s)
    s = s.replace(":", "").replace(",", "_").replace("/", "-").replace("[", "").replace("]", "")
    s = SAFE.sub("", s)
    if neutral and kind == "aq" and not s.endswith("@"):
        s += "@"
    if len(s) > MAX_DC:
        for long, short in WORD_ABBREV:
            s = s.replace(long, short)
    if len(s) > MAX_DC:
        s = s.replace("_", "") if not re.search(tag, s) else re.sub(r"_(?![a-z]+\)$)", "", s)
    if len(s) > MAX_DC:
        s = re.sub(r"\((?!(?:%s)(?:[_,][a-z]+)?\)$)([^()]*)\)(?![\d.])" % "|".join(STATE_TAGS), r"\1", s)
    if len(s) > MAX_DC:
        for _ in range(2):
            s = re.sub(r"\((?!(?:%s)(?:[_,][a-z]+)?\)$)([^()]*)\)" % "|".join(STATE_TAGS), r"\1", s)
    if len(s) > MAX_DC:
        s = re.sub(r"\(([a-z_]+)\)$", r"_\1", s)
    if len(s) > MAX_DC:
        m = re.search(r"(_[a-z_]+|[+-]\d*|@)$", s)
        suf = m.group(1) if m else ""
        s = s[:len(s) - len(suf)][:MAX_DC - len(suf)] + suf
    return s or "X"


def uniquify(symbols):
    seen, out = set(), []
    for s in symbols:
        base, k = s, 1
        while s in seen or len(s) > MAX_DC:
            k += 1
            m = re.search(r"(_[a-z_]+|[+-]\d*|@)$", base)
            suf = m.group(1) if m else ""
            body = base[:len(base) - len(suf)]
            t = "_%d" % k
            s = body[:MAX_DC - len(suf) - len(t)] + t + suf
        seen.add(s)
        out.append(s)
    return out


def molar_mass(comp, emass):
    return sum(emass.get(e, ATOMIC_MASS.get(e, 0.0)) * n for e, n in comp.items())
