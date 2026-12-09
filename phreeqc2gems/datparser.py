import os
import re
from collections import OrderedDict

from .chem import canonical_species

LN10 = 2.302585092994046

KEYWORDS = {
    "solution_master_species", "solution_species", "phases", "exchange_master_species", "exchange_species",
    "surface_master_species", "surface_species", "rates", "pitzer", "sit", "llnl_aqueous_model_parameters",
    "named_expressions", "isotopes", "calculate_values", "isotope_ratios", "isotope_alphas", "knobs", "title",
    "database", "include$", "end", "solution", "mix", "reaction", "equilibrium_phases", "exchange", "surface",
    "gas_phase", "kinetics", "save", "use", "inverse_modeling", "print", "solid_solutions", "user_print",
    "user_punch", "user_graph", "selected_output", "incremental_reactions", "reaction_temperature",
    "reaction_pressure", "copy", "delete", "run_cells", "dump", "transport", "advection", "solution_spread",
    "mean_gamma", "mean_gammas", "gas_binary_parameters", "solution_s", "equilibrium_phases_raw",
    "solution_raw", "exchange_raw", "surface_raw", "gas_phase_raw", "kinetics_raw", "solid_solutions_raw",
    "reaction_modify", "solution_modify", "exchange_modify", "surface_modify", "kinetics_modify",
    "equilibrium_phases_modify", "gas_phase_modify", "solid_solutions_modify", "reaction_pressure_raw",
    "reaction_temperature_raw", "reaction_raw", "mix_raw", "isotopes_ratios", "pitzer_parameters",
    "species", "master_species", "rate_parameters_pk", "rate_parameters_svd", "rate_parameters_hermanska",
    "rate_parameters_hermanska", "pitzer_parameters",
}
KEYWORD_ALIASES = {"species": "solution_species", "master_species": "solution_master_species",
                   "isotopes_ratios": "isotope_ratios", "mean_gamma": "mean_gammas"}

SPECIES_OPTIONS = ["no_check", "check", "gamma", "mb", "mass_balance", "log_k", "logk", "delta_h", "deltah",
                   "analytical_expression", "a_e", "ae", "mole_balance", "llnl_gamma", "co2_llnl_gamma",
                   "activity_water", "add_logk", "add_log_k", "add_constant", "dw", "erm_ddl", "vm",
                   "viscosity", "millero", "dha", "debye_huckel_a"]
PHASE_OPTIONS = ["no_check", "check", "log_k", "logk", "delta_h", "deltah", "analytical_expression", "a_e", "ae",
                 "add_logk", "add_log_k", "add_constant", "t_c", "p_c", "omega", "vm", "delta_v", "deltav"]
NAMED_OPTIONS = ["log_k", "logk", "delta_h", "deltah", "analytical_expression", "a_e", "ae", "vm",
                 "add_logk", "add_log_k", "add_constant"]
LLNL_OPTIONS = ["temperatures", "temperature", "temp", "adh", "dh_a", "debye_huckel_a", "bdh", "dh_b",
                "debye_huckel_b", "bdot", "b_dot", "co2_coefs", "co2_coefficients"]
SIT_OPTIONS = ["epsilon", "epsilon1"]


class DatError(ValueError):
    pass


class Note:
    __slots__ = ("level", "where", "text")

    def __init__(self, level, where, text):
        self.level, self.where, self.text = level, where, text

    def __str__(self):
        return "%s %s: %s" % (self.level, self.where, self.text)


class LogK:
    __slots__ = ("log_k", "delta_h", "analytic", "add_logk", "add_constant")

    def __init__(self):
        self.log_k = None
        self.delta_h = None
        self.analytic = None     # [A1..A6]: A1 + A2 T + A3/T + A4 log10 T + A5/T^2 + A6 T^2
        self.add_logk = []
        self.add_constant = 0.0


class Species:
    def __init__(self, lhs, rhs, where, comment):
        self.lhs, self.rhs = lhs, rhs
        self.product = rhs[0][1]
        self.where, self.comment = where, comment
        self.logk = LogK()
        self.gamma = None
        self.llnl_gamma = None
        self.co2_llnl_gamma = False
        self.vm = None
        self.no_check = False
        self.mole_balance = None
        self.activity_water = False

    @property
    def is_identity(self):
        return len(self.lhs) == 1 and len(self.rhs) == 1 and self.lhs[0][1] == self.product \
            and abs(self.lhs[0][0] - 1.0) < 1e-12 and abs(self.rhs[0][0] - 1.0) < 1e-12


class Phase:
    def __init__(self, name, label, where):
        self.name, self.label, self.where = name, label, where
        self.formula = None
        self.terms = []
        self.logk = LogK()
        self.vm = None
        self.t_c = self.p_c = self.omega = None
        self.no_check = False
        self.comment = ""


class Named:
    def __init__(self, name, where):
        self.name, self.where = name, where
        self.logk = LogK()


class Database:
    def __init__(self, path):
        self.path = path
        self.masters = OrderedDict()
        self.species = OrderedDict()
        self.phases = OrderedDict()
        self.named = OrderedDict()
        self.llnl = {}
        self.sit = []
        self.pitzer = {}
        self.skipped = OrderedDict()
        self.notes = []
        self.blocks_seen = []

    def note(self, level, where, text):
        self.notes.append(Note(level, where, text))

    @property
    def activity_model(self):
        if self.pitzer:
            return "pitzer"
        if self.sit:
            return "sit"
        if self.llnl or any(s.llnl_gamma is not None for s in self.species.values()):
            return "llnl"
        if any(s.gamma is not None for s in self.species.values()):
            return "wateq"
        return "davies"


def _read_lines(path, seen=None):
    seen = seen or set()
    ap = os.path.abspath(path)
    if ap in seen:
        raise DatError("INCLUDE$ loop on %s" % path)
    seen.add(ap)
    raw = open(path, "rb").read()
    for enc in ("utf-8-sig", "cp1252", "latin-1"):
        try:
            text = raw.decode(enc)
            break
        except UnicodeDecodeError:
            continue
    lines = text.replace("\r\n", "\n").replace("\r", "\n").split("\n")
    buf, start = "", None
    name = os.path.basename(path)
    for i, line in enumerate(lines, 1):
        k = line.find("#")
        code, com = (line[:k], line[k + 1:].strip()) if k >= 0 else (line, "")
        if code.rstrip().endswith("\\"):
            buf += code.rstrip()[:-1] + " "
            start = start or i
            continue
        code = buf + code
        where = "%s:%d" % (name, start or i)
        buf, start = "", None
        first = code.split()[0].lower() if code.split() else ""
        if first == "include$":
            inc = code.split(None, 1)[1].strip() if len(code.split()) > 1 else ""
            incpath = inc if os.path.isabs(inc) else os.path.join(os.path.dirname(path), inc)
            yield from _read_lines(incpath, seen)
            continue
        for part in code.split(";"):
            yield where, part.rstrip(), com


def match_option(word, options):
    w = word.lower()
    if w.startswith("-"):
        w = w.lstrip("-")
        if w in options:
            return w
        cands = [o for o in options if o.startswith(w)] if w else []
        return cands[0] if len(cands) == 1 else None
    return w if w in options else None


def _num(x):
    try:
        return float(x.replace("D", "e").replace("d", "e"))
    except (ValueError, AttributeError):
        return None


def _numbers(fields):
    out = []
    for f in fields:
        v = _num(f)
        if v is None:
            break
        out.append(v)
    return out


def parse_equation(text, where="?"):
    s = re.sub(r"\s+", "", text)
    if s.count("=") != 1:
        raise DatError("%s: equation without exactly one '=': %r" % (where, text))
    lhs, rhs = s.split("=")
    return _side(lhs, text, where), _side(rhs, text, where)


SPECIES_START = re.compile(r"[A-Za-z(\[]")


def _side(s, text, where):
    terms, i, n = [], 0, len(s)
    if not s:
        raise DatError("%s: empty side in equation %r" % (where, text))
    while i < n:
        sign = 1.0
        if s[i] in "+-":
            sign = -1.0 if s[i] == "-" else 1.0
            i += 1
        elif terms:
            raise DatError("%s: missing '+' or '-' before %r in %r" % (where, s[i:], text))
        m = re.match(r"\d+\.?\d*(?:[eE][-+]?\d+)?|\.\d+", s[i:])
        coef = 1.0
        if m:
            coef = float(m.group(0))
            i += len(m.group(0))
        j, depth = i, 0
        while j < n:
            c = s[j]
            if c == "[":
                depth += 1
            elif c == "]":
                depth -= 1
            elif depth == 0 and c in "+-":
                break
            j += 1
        body = s[i:j]
        i = j
        if not body or not SPECIES_START.match(body):
            raise DatError("%s: cannot read a species at %r in %r" % (where, s[i - len(body):], text))
        charge = ""
        if i < n and s[i] in "+-":
            sg = s[i]
            # in 'O2+4H+' the '+4' is a separator and a coefficient, not a charge
            m = re.match(r"[+-](\d+\.?\d*|\.\d+)(?=$|[+-])", s[i:])
            if m:
                charge = m.group(0)
                i += len(m.group(0))
            else:
                k = i
                while k < n and s[k] == sg:
                    k += 1
                run = k - i
                if k < n and (SPECIES_START.match(s[k]) or s[k].isdigit() or s[k] == "."):
                    run -= 1
                charge = sg * run
                i += run
        if body == "e" and charge in ("-", "-1"):
            name = "e-"
        else:
            name = canonical_species(body + charge)
        terms.append((sign * coef, name))
    return terms


def _delta_h(fields, where, db):
    v = _num(fields[0]) if fields else None
    if v is None:
        db.note("WARNING", where, "delta_h without a value, ignored")
        return None
    unit = " ".join(fields[1:]).lower()
    if "kcal" in unit:
        return v * 4.184
    if "kj" in unit or not unit:
        return v
    if "cal" in unit:
        return v * 4.184e-3
    if unit.startswith("j") or "joule" in unit:
        return v * 1e-3
    return v


def _read_logk_option(opt, fields, logk, where, db):
    if opt in ("log_k", "logk"):
        v = _num(fields[0]) if fields else 0.0
        logk.log_k = 0.0 if v is None else v
        return True
    if opt in ("delta_h", "deltah"):
        logk.delta_h = _delta_h(fields, where, db)
        return True
    if opt in ("analytical_expression", "a_e", "ae"):
        vals = _numbers(fields)
        if not vals:
            db.note("WARNING", where, "-analytic without numbers, ignored")
            return True
        if len(vals) > 6:
            db.note("WARNING", where, "-analytic with %d terms, only 6 used" % len(vals))
        logk.analytic = (vals + [0.0] * 6)[:6]
        return True
    if opt in ("add_logk", "add_log_k"):
        if fields:
            c = _num(fields[1]) if len(fields) > 1 else 1.0
            logk.add_logk.append((fields[0], 1.0 if c is None else c))
        return True
    if opt == "add_constant":
        v = _num(fields[0]) if fields else None
        logk.add_constant += v or 0.0
        return True
    return False


def _vm_phase(fields, where, db):
    v = _num(fields[0]) if fields else None
    if v is None:
        return None
    unit = " ".join(fields[1:]).lower()
    if unit.startswith("dm3") or unit.startswith("l/") or unit.startswith("liter"):
        return v * 1e3
    if unit.startswith("m3"):
        return v * 1e6
    return v


def read_dat(path):
    db = Database(path)
    block = None
    cur = None
    llnl_opt = None
    sit_opt = None
    pitzer_opt = None
    for where, code, com in _read_lines(path):
        t = code.strip()
        if not t:
            continue
        fields = t.split()
        first = fields[0].lower()
        if first in KEYWORDS and not first.startswith("-"):
            block = KEYWORD_ALIASES.get(first, first)
            db.blocks_seen.append(block)
            cur = llnl_opt = sit_opt = pitzer_opt = None
            continue
        if block is None:
            continue
        try:
            if block == "solution_master_species":
                _master_line(db, fields, where)
            elif block == "solution_species":
                if match_option(first, SPECIES_OPTIONS) or (first.startswith("-") and "=" not in t):
                    cur = cur if isinstance(cur, Species) else None
                    _species_option(db, cur, fields, where)
                elif "=" in t:
                    lhs, rhs = parse_equation(t, where)
                    sp = Species(lhs, rhs, where, com)
                    if sp.product in db.species:
                        db.note("INFO", where, "species %s redefined (last definition kept, as PHREEQC)"
                                % sp.product)
                        del db.species[sp.product]
                    db.species[sp.product] = sp
                    cur = sp
                else:
                    db.note("WARNING", where, "line not understood in SOLUTION_SPECIES: %r" % t)
            elif block == "phases":
                is_opt = match_option(first, PHASE_OPTIONS) or (first.startswith("-") and "=" not in t)
                if is_opt:
                    _phase_option(db, cur if isinstance(cur, Phase) else None, fields, where)
                elif "=" in t:
                    if not isinstance(cur, Phase) or cur.formula is not None:
                        db.note("WARNING", where, "equation without phase name, ignored: %r" % t)
                        continue
                    lhs, rhs = parse_equation(t, where)
                    if abs(lhs[0][0] - 1.0) > 1e-12:
                        db.note("WARNING", where, "phase %s: coefficient %g on the phase, equation divided"
                                % (cur.name, lhs[0][0]))
                        f = lhs[0][0]
                        lhs = [(c / f, x) for c, x in lhs]
                        rhs = [(c / f, x) for c, x in rhs]
                        cur.scale = f
                    cur.formula = lhs[0][1]
                    cur.terms = list(rhs) + [(-c, x) for c, x in lhs[1:]]
                    cur.comment = com
                else:
                    name = fields[0]
                    if isinstance(cur, Phase) and cur.formula is None:
                        db.note("INFO", cur.where, "phase %s has no equation, ignored" % cur.name)
                        db.phases.pop(cur.name, None)
                    ph = Phase(name, t, where)
                    # phase names are case-insensitive: 'Hf(g)' redefines 'HF(g)' in llnl.dat
                    same = [k for k in db.phases if k.lower() == name.lower()]
                    for k in same:
                        db.note("WARNING" if k != name else "INFO", where,
                                "phase %s redefines %s (PHREEQC phase names are case-insensitive; last "
                                "definition kept, as PHREEQC)" % (name, k))
                        del db.phases[k]
                    db.phases[name] = ph
                    cur = ph
            elif block == "named_expressions":
                if first.startswith("-") or match_option(first, NAMED_OPTIONS):
                    if isinstance(cur, Named):
                        opt = match_option(first, NAMED_OPTIONS)
                        if opt == "vm":
                            pass
                        elif not (opt and _read_logk_option(opt, fields[1:], cur.logk, where, db)):
                            db.note("WARNING", where, "NAMED_EXPRESSIONS option %r ignored" % fields[0])
                else:
                    cur = Named(fields[0], where)
                    db.named[fields[0]] = cur
            elif block == "llnl_aqueous_model_parameters":
                if first.startswith("-") and _num(first) is None:
                    llnl_opt = match_option(first, LLNL_OPTIONS)
                    if llnl_opt is None:
                        db.note("WARNING", where, "LLNL option %r ignored" % fields[0])
                    vals = _numbers(fields[1:])
                else:
                    vals = _numbers(fields)
                if llnl_opt:
                    key = {"temperature": "temperatures", "temp": "temperatures", "dh_a": "adh",
                           "debye_huckel_a": "adh", "dh_b": "bdh", "debye_huckel_b": "bdh", "b_dot": "bdot",
                           "co2_coefficients": "co2_coefs"}.get(llnl_opt, llnl_opt)
                    db.llnl.setdefault(key, []).extend(vals)
            elif block == "sit":
                if first.startswith("-"):
                    sit_opt = match_option(first, SIT_OPTIONS)
                    if sit_opt is None:
                        db.note("WARNING", where, "SIT option %r not converted" % fields[0])
                    fields = fields[1:]
                    if not fields:
                        continue
                if sit_opt == "epsilon" and len(fields) >= 3:
                    vals = _numbers(fields[2:])
                    db.sit.append((canonical_species(fields[0]), canonical_species(fields[1]), vals))
                elif sit_opt == "epsilon1":
                    db.note("WARNING", where, "SIT -epsilon1 (log I dependence) not converted")
            elif block == "pitzer":
                if first.startswith("-"):
                    pitzer_opt = first.lstrip("-").upper()
                    db.pitzer.setdefault(pitzer_opt, 0)
                    continue
                db.pitzer[pitzer_opt or "?"] = db.pitzer.get(pitzer_opt or "?", 0) + 1
            else:
                db.skipped[block] = db.skipped.get(block, 0) + 1
        except DatError as err:
            db.note("ERROR", where, str(err))
            if block == "solution_species":
                cur = None
    _final_checks(db)
    return db


def _master_line(db, f, where):
    if len(f) < 2:
        db.note("WARNING", where, "SOLUTION_MASTER_SPECIES line too short: %r" % " ".join(f))
        return
    elt = f[0]
    gfw = None
    if len(f) > 4:
        gfw = _num(f[4])
    if gfw is None and len(f) > 3:
        gfw = _num(f[3])
    db.masters[elt] = dict(species=canonical_species(f[1]), alk=f[2] if len(f) > 2 else "",
                           gfw_formula=f[3] if len(f) > 3 else "", gfw=gfw, where=where)


def _species_option(db, sp, f, where):
    opt = match_option(f[0], SPECIES_OPTIONS)
    if sp is None:
        db.note("WARNING", where, "option %r without species, ignored" % f[0])
        return
    if opt is None:
        db.note("WARNING", where, "species %s: unknown option %r ignored" % (sp.product, f[0]))
        return
    a = f[1:]
    if _read_logk_option(opt, a, sp.logk, where, db):
        return
    if opt == "gamma":
        v = _numbers(a)
        sp.gamma = (v + [0.0, 0.0])[:2] if v else None
    elif opt == "llnl_gamma":
        v = _numbers(a)
        sp.llnl_gamma = v[0] if v else None
    elif opt == "co2_llnl_gamma":
        sp.co2_llnl_gamma = True
    elif opt == "vm":
        sp.vm = _numbers(a)
    elif opt == "no_check":
        sp.no_check = True
    elif opt == "check":
        sp.no_check = False
    elif opt in ("mole_balance", "mb", "mass_balance"):
        sp.mole_balance = a[0] if a else None
    elif opt == "activity_water":
        sp.activity_water = True


def _phase_option(db, ph, f, where):
    opt = match_option(f[0], PHASE_OPTIONS)
    if ph is None:
        db.note("WARNING", where, "option %r without phase, ignored" % f[0])
        return
    if opt is None:
        db.note("WARNING", where, "phase %s: unknown option %r ignored" % (ph.name, f[0]))
        return
    a = f[1:]
    if _read_logk_option(opt, a, ph.logk, where, db):
        return
    if opt in ("vm", "delta_v", "deltav"):
        ph.vm = _vm_phase(a, where, db)
    elif opt == "t_c":
        ph.t_c = _num(a[0]) if a else None
    elif opt == "p_c":
        ph.p_c = _num(a[0]) if a else None
    elif opt == "omega":
        ph.omega = _num(a[0]) if a else None
    elif opt == "no_check":
        ph.no_check = True
    elif opt == "check":
        ph.no_check = False


def _final_checks(db):
    for name, ph in list(db.phases.items()):
        if ph.formula is None:
            db.note("INFO", ph.where, "phase %s has no equation, ignored" % name)
            del db.phases[name]
    for blk, n in db.skipped.items():
        if blk in ("exchange_master_species", "exchange_species", "surface_master_species", "surface_species",
                   "rates", "isotopes", "calculate_values", "isotope_ratios", "isotope_alphas", "mean_gammas"):
            db.note("INFO", os.path.basename(db.path), "%s: %d lines not converted (no GEMS equivalent here)"
                    % (blk.upper(), n))
    if db.pitzer:
        db.note("WARNING", os.path.basename(db.path), "PITZER parameters (%s) are not converted: GEMS3K's "
                "Pitzer model uses another parameter layout; thermodynamic data only"
                % ", ".join("%s %d" % kv for kv in db.pitzer.items()))
