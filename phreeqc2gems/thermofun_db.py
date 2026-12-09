import csv
import json
import math
import os
import re
from collections import OrderedDict

from . import chem
from .datparser import read_dat

LN10 = chem.LN10
R = 8.31451
R_PHREEQC = 8.3147     # J/mol/K, PHREEQC van 't Hoff
TST, PST = 298.15, 1e5
V_H2O = 1.80687
# V_w/V_H2O = 1 + a0 dT + a1 dT^2 + a2 dT^3 + b3 dP + b3 dP2, fit for PHREEQC water density
VW_FIT = (2.796791e-04, 4.210711e-06, -1.355421e-08, -4.521381e-05, 5.116336e-09)
LOG_ATM = math.log10(1.01325)

WATER = {
    "symbol": "H2O@", "name": "H2O", "formula": "H2O@", "formula_charge": 0,
    "aggregate_state": {"4": "AS_AQUEOUS"}, "class_": {"3": "SC_AQSOLVENT"},
    "Tst": TST, "Pst": PST, "datasources": ["SUPCRT92 HGK water (as in GEMS)"],
    "TPMethods": [{"method": {"26": "water_diel_jnort91_gems"}},
                  {"method": {"29": "water_eos_hgk84_lvs83_gems"}}],
    "sm_gibbs_energy": {"values": [-237183.0], "units": ["J/mol"]},
    "sm_enthalpy": {"values": [-285881.0], "units": ["J/mol"]},
    "sm_entropy_abs": {"values": [69.923], "units": ["J/(mol*K)"]},
    "sm_heat_capacity_p": {"values": [75.3605], "units": ["J/(mol*K)"]},
    "sm_volume": {"values": [1.80684], "units": ["J/bar"]},
}
HKF_ZERO = {"method": {"2": "solute_hkf88_gems"},
            "eos_hkf_coeffs": {"names": ["a1", "a2", "a3", "a4", "c1", "c2", "wref"],
                               "units": ["cal/(mol*bar)", "cal/mol", "(cal*K)/(mol*bar)", "(cal*K)/mol",
                                         "cal/(mol*K)", "(cal*K)/mol", "cal/mol"],
                               "values": [0, 0, 0, 0, 0, 0, 0]}}


def val(v, units=None):
    d = {"values": [v]}
    if units:
        d["units"] = [units]
    return d


def logk_coeffs(lk, named, stack=()):
    if lk.analytic is not None:
        A = lk.analytic
        c, src = [A[0], A[1], A[2], A[3] / LN10, A[4], A[5], 0.0], "analytic"
    elif lk.delta_h:
        b = -lk.delta_h * 1000.0 / (R_PHREEQC * LN10)
        c, src = [(lk.log_k or 0.0) - b / TST, 0, b, 0, 0, 0, 0], "log_k + delta_h (van 't Hoff)"
    else:
        c, src = [lk.log_k or 0.0, 0, 0, 0, 0, 0, 0], "log_k"
    for name, coef in lk.add_logk:
        key = {k.lower(): k for k in named}.get(name.lower())
        if key is None:
            raise KeyError("named expression %r not defined" % name)
        if key in stack:
            raise KeyError("named expression loop on %r" % name)
        sub, _ = logk_coeffs(named[key].logk, named, stack + (key,))
        c = [x + coef * y for x, y in zip(c, sub)]
        src += " + %g %s" % (coef, key)
    if lk.add_constant:
        c[0] += lk.add_constant
        src += " + %g" % lk.add_constant
    return c, src


def logk_eval(c, T):
    return (c[0] + c[1] * T + c[2] / T + c[3] * math.log(T) + c[4] / T ** 2 + c[5] * T ** 2
            + c[6] / math.sqrt(T))


def phreeqc_logk(lk, named, T):
    c, _ = logk_coeffs(lk, named)
    return logk_eval(c, T)


def dh_ds(c, T=TST):
    dH = R * LN10 * (c[1] * T * T - c[2] + c[3] * T - 2 * c[4] / T + 2 * c[5] * T ** 3 - 0.5 * c[6] * T ** 0.5)
    dS = R * LN10 * (c[0] + 2 * c[1] * T + c[3] * (1 + math.log(T)) - c[4] / T ** 2 + 3 * c[5] * T ** 2
                     + 0.5 * c[6] / T ** 0.5)
    return dH, dS


def merge_terms(reactants):
    out = OrderedDict()
    for t in reactants:
        out[t["symbol"]] = out.get(t["symbol"], 0.0) + t["coefficient"]
    return [{"symbol": s, "coefficient": c} for s, c in out.items() if abs(c) > 1e-14]


def volume_method(reactants, v_product, product, water=True):
    nu_w = sum(t["coefficient"] for t in reactants if t["symbol"] == "H2O@") if water else 0.0
    vst = nu_w * V_H2O + sum(t["coefficient"] * v_product for t in reactants if t["symbol"] == product)
    if nu_w == 0 or abs(vst) < 1e-12:
        return vst, {"method": {"13": "dr_volume_constant"}}
    k = nu_w * V_H2O / vst
    a0, a1, a2, b3, b4 = VW_FIT
    return vst, {"method": {"12": "dr_volume_fpt"},
                 "dr_volume_fpt_coeffs": {"values": [k * a0, k * a1, k * a2, k * 2 * b3, k * 3 * b4]}}


def make_reaction(sym, reactants, coeffs, src, ref, equation, dV, vmethod, label):
    dH, dS = dh_ds(coeffs)
    lk = logk_eval(coeffs, TST)
    return {
        "symbol": sym, "name": sym, "equation": equation, "reactyp": {"1": "FE_FORMATION"},
        "Tst": TST, "Pst": PST, "reactants": reactants, "logKr": val(lk),
        "drsm_gibbs_energy": val(-R * TST * LN10 * lk, "J/mol"),
        "drsm_enthalpy": val(dH, "J/mol"), "drsm_entropy": val(dS, "J/(mol*K)"),
        "drsm_heat_capacity_p": val(0.0, "J/(mol*K)"), "drsm_volume": val(dV, "J/bar"),
        "TPMethods": [
            {"method": {"0": "logk_fpt_function"}, "logk_ft_coeffs": {"values": coeffs + [0.0] * 5},
             "limitsTP": {"lowerT": 273.15, "upperT": 623.15, "lowerP": 0, "upperP": 1e9}},
            vmethod],
        "datasources": [ref or label, "logK(T) from PHREEQC %s" % src],
    }


class Conversion:

    def __init__(self):
        self.files = {}
        self.counts = {}
        self.dropped = []
        self.notes = []
        self.symbol_of = {}
        self.icmap = {}
        self.activity_model = None

    def summary(self):
        c = self.counts
        return ("elements %d, aqueous species %d (%d primary masters), solids %d, gases %d, reactions %d; "
                "dropped %d" % (c["elements"], c["aqueous"], c["masters"], c["solids"], c["gases"],
                                c["reactions"], len(self.dropped)))


def _balance(terms, comp_of):
    tot = {}
    for c, s in terms:
        comp, z = comp_of[s]
        for e, n in comp.items():
            tot[e] = tot.get(e, 0.0) + c * n
        tot["charge"] = tot.get("charge", 0.0) + c * z
    return {k: v for k, v in tot.items() if abs(v) > 1e-6 * max(1.0, max(abs(c) for c, _ in terms))}


def convert(dat, outdir, name=None, gas_standard="atm", keep_unbalanced=False, masters=None, label=None):
    if gas_standard not in ("atm", "bar"):
        raise ValueError("gas_standard must be 'atm' or 'bar'")
    db = read_dat(dat)
    name = name or os.path.splitext(os.path.basename(dat))[0]
    label = label or os.path.basename(dat)
    os.makedirs(outdir, exist_ok=True)
    conv = Conversion()
    conv.notes = list(db.notes)
    conv.activity_model = db.activity_model
    drop = conv.dropped.append

    emass = OrderedDict()
    for e, m in db.masters.items():
        if "(" in e or e in ("E", "Alkalinity"):
            continue
        if not re.fullmatch(r"[A-Z][a-z_]*", e):
            conv.notes.append(_note("INFO", m["where"], "element %s (isotope or non-standard name) not converted" % e))
            continue
        mass = m["gfw"]
        if not mass:
            mass = chem.ATOMIC_MASS.get(e)
            if mass is None:
                try:
                    comp, _ = chem.composition(m["gfw_formula"])
                    mass = chem.molar_mass(comp, {})
                except chem.FormulaError:
                    mass = 0.0
            conv.notes.append(_note("INFO", m["where"], "element %s: gfw taken as %g" % (e, mass)))
        emass[e] = mass
    icmap = chem.ic_symbols(list(emass))
    conv.icmap = icmap

    comp_of = {"e-": ({}, -1.0)}
    for n in db.species:
        if n == "e-":
            continue
        try:
            comp_of[n] = chem.composition(n)
        except chem.FormulaError as err:
            comp_of[n] = None
            drop(("aqueous", n, "formula not understood: %s" % err))
    ok_aq = OrderedDict()
    for n, sp in db.species.items():
        if comp_of.get(n) is None:
            continue
        bad = [e for e in comp_of[n][0] if e not in emass]
        if bad:
            drop(("aqueous", n, "element(s) %s not in SOLUTION_MASTER_SPECIES" % ",".join(bad)))
            continue
        ok_aq[n] = sp
    if "H+" not in ok_aq and "H3O+" in ok_aq and ok_aq["H3O+"].is_identity:
        # proton written H3O+ (iso.dat): replaced by H+ + H2O, which leaves every log K unchanged
        def sub(terms):
            out = []
            for c, s in terms:
                out += [(c, "H+"), (c, "H2O")] if s == "H3O+" else [(c, s)]
            return out
        hp = ok_aq.pop("H3O+")
        hp.lhs, hp.rhs, hp.product = [(1.0, "H+")], [(1.0, "H+")], "H+"
        new = OrderedDict()
        for n, sp in ok_aq.items():
            new[n] = sp
            if n == "H2O":
                new["H+"] = hp
        if "H+" not in new:
            new["H+"] = hp
        for sp in new.values():
            if sp is not hp:
                sp.lhs, sp.rhs = sub(sp.lhs), [sp.rhs[0]] + sub(sp.rhs[1:])
        for ph in db.phases.values():
            ph.terms = sub(ph.terms)
        ok_aq = new
        comp_of["H+"] = ({"H": 1.0}, 1.0)
        conv.notes.append(_note("INFO", hp.where, "proton species H3O+ replaced by H+ + H2O (GEMS needs H+)"))
    if "H2O" not in ok_aq or "H+" not in ok_aq:
        raise ValueError("%s: H2O and H+ are not defined in SOLUTION_SPECIES (complement database meant to be "
                         "read after another one? use INCLUDE$ or concatenate the files)" % dat)
    if "e-" not in ok_aq:
        db.note("INFO", os.path.basename(dat), "no e- species: redox reactions must be written without e-")

    primary = [n for n, sp in ok_aq.items() if sp.is_identity]
    changed = True
    while changed:
        changed = False
        for n, sp in list(ok_aq.items()):
            if sp.is_identity:
                continue
            terms = [(-c, s) for c, s in sp.lhs] + list(sp.rhs)
            missing = [s for _, s in terms if s not in ok_aq]
            if missing:
                drop(("aqueous", n, "reaction uses undefined/dropped species %s" % ",".join(sorted(set(missing)))))
                del ok_aq[n]
                changed = True
                continue
            if any(t[1] == n for t in terms[:len(sp.lhs)]):
                drop(("aqueous", n, "species on both sides of its own reaction"))
                del ok_aq[n]
                changed = True
                continue
            imb = _balance(terms, comp_of)
            if imb and not keep_unbalanced:
                drop(("aqueous", n, "unbalanced reaction %s%s" % (_fmt_imb(imb),
                                                                  " (-no_check)" if sp.no_check else "")))
                del ok_aq[n]
                changed = True
                continue
            try:
                logk_coeffs(sp.logk, db.named)
            except KeyError as err:
                drop(("aqueous", n, str(err)))
                del ok_aq[n]
                changed = True
    for e in emass:
        if not any(e in comp_of[n][0] for n in ok_aq):
            conv.notes.append(_note("INFO", "elements", "element %s has no aqueous species, ignored" % e))
    used_el = [e for e in emass if any(e in comp_of[n][0] for n in ok_aq)]

    ok_ph = OrderedDict()
    for pname, ph in db.phases.items():
        try:
            comp = chem.composition(ph.formula)
        except chem.FormulaError as err:
            drop(("phase", pname, "formula not understood: %s" % err))
            continue
        if comp[1] != 0:
            drop(("phase", pname, "charged formula %s" % ph.formula))
            continue
        bad = [e for e in comp[0] if e not in used_el]
        if bad:
            drop(("phase", pname, "element(s) %s not available" % ",".join(bad)))
            continue
        missing = [s for _, s in ph.terms if s not in ok_aq]
        if missing:
            drop(("phase", pname, "reaction uses undefined/dropped species %s" % ",".join(sorted(set(missing)))))
            continue
        comp_of["@phase:" + pname] = comp
        imb = _balance([(-1.0, "@phase:" + pname)] + list(ph.terms), comp_of)
        if imb and not keep_unbalanced:
            drop(("phase", pname, "unbalanced reaction %s%s" % (_fmt_imb(imb), " (-no_check)" if ph.no_check
                                                                 else "")))
            continue
        try:
            logk_coeffs(ph.logk, db.named)
        except KeyError as err:
            drop(("phase", pname, str(err)))
            continue
        ok_ph[pname] = (ph, comp)

    aq_names = list(ok_aq)
    aq_syms = []
    for n in aq_names:
        if n == "H2O":
            aq_syms.append("H2O@")
        elif n == "e-":
            aq_syms.append("e-")
        else:
            aq_syms.append(chem.gems_symbol(n, "aq", icmap, neutral=comp_of[n][1] == 0))
    kinds = []
    for pname, (ph, comp) in ok_ph.items():
        gas = pname.lower().endswith("(g)") or ph.t_c is not None
        kinds.append("gas" if gas else "solid")
    ph_syms = [chem.gems_symbol(pname, k, icmap) for pname, k in zip(ok_ph, kinds)]
    allsyms = chem.uniquify(aq_syms + ph_syms)
    aq_syms, ph_syms = allsyms[:len(aq_syms)], allsyms[len(aq_syms):]
    sym_of = dict(zip(aq_names, aq_syms))
    conv.symbol_of = dict(sym_of)
    conv.symbol_of.update(dict(zip(ok_ph, ph_syms)))

    elements = []
    for e in used_el:
        rec = {"symbol": icmap[e], "name": e, "class_": {"0": "ELEMENT"},
               "atomic_mass": val(emass[e], "g/mol"), "entropy": val(0.0, "J/(mol*K)"),
               "datasources": [label]}
        if e not in chem.PERIODIC:
            rec["comment"] = "pseudo-element (PHREEQC element %s)" % e
        elements.append(rec)
    elements.append({"symbol": "Zz", "name": "charge", "class_": {"4": "CHARGE"},
                     "atomic_mass": val(0.0, "g/mol"), "entropy": val(0.0, "J/(mol*K)")})
    emass_gems = {icmap[e]: emass[e] for e in used_el}

    def mm(comp):
        return sum(emass[e] * n for e, n in comp.items())

    substances, reactions, mapping = [], [], []
    masters = masters or {}
    # PHREEQC leaves the water volume out of reaction volumes in LLNL databases
    water_volume = not db.llnl
    for n, sym in zip(aq_names, aq_syms):
        sp = ok_aq[n]
        comp, z = comp_of[n]
        if n == "H2O":
            w = json.loads(json.dumps(WATER))
            w["mass_per_mole"] = val(mm(comp), "g/mol")
            substances.append(w)
            mapping.append((n, "H2O@", "aqueous solvent", "H2O@", "", sp.where))
            continue
        formula = chem.gems_formula(n, icmap, neutral_aqueous=(z == 0 and n != "e-"))
        base = {"symbol": sym, "name": n, "formula": formula, "formula_charge": int(round(z)),
                "aggregate_state": {"4": "AS_AQUEOUS"}, "class_": {"2": "SC_AQSOLUTE"},
                "Tst": TST, "Pst": PST, "mass_per_mole": val(mm(comp), "g/mol"), "datasources": [label]}
        if abs(z - round(z)) > 1e-9:
            conv.notes.append(_note("WARNING", sp.where, "%s: non-integer charge %g" % (n, z)))
        if sp.is_identity:
            g, h, s = masters.get(n, (0.0, 0.0, 0.0))
            if n in ("H+", "e-"):
                g = h = s = 0.0
            rec = dict(base)
            rec.update({"TPMethods": [json.loads(json.dumps(HKF_ZERO))],
                        "sm_gibbs_energy": val(g, "J/mol"), "sm_enthalpy": val(h, "J/mol"),
                        "sm_entropy_abs": val(s, "J/(mol*K)"), "sm_heat_capacity_p": val(0.0, "J/(mol*K)"),
                        "sm_volume": val(0.0, "J/bar"), "comment": "PHREEQC primary master species"})
            substances.append(rec)
            mapping.append((n, sym, "primary master (aq)", formula, "%g" % g, sp.where))
            continue
        coeffs, src = logk_coeffs(sp.logk, db.named)
        reactants = [{"symbol": sym_of[r], "coefficient": -c} for c, r in sp.lhs]
        reactants += [{"symbol": sym_of[r], "coefficient": c} for c, r in sp.rhs[1:]]
        reactants.append({"symbol": sym, "coefficient": sp.rhs[0][0]})
        reactants = merge_terms(reactants)
        dV, vmeth = volume_method(reactants, 0.0, sym, water=water_volume)
        eq = "%s = %s" % (" + ".join("%g %s" % (c, r) for c, r in sp.lhs),
                          " + ".join("%g %s" % (c, r) for c, r in sp.rhs))
        reactions.append(make_reaction(sym, reactants, coeffs, src, sp.comment, eq, dV, vmeth, label))
        rec = dict(base)
        rec["reaction"] = sym
        rec["comment"] = "reaction-dependent (PHREEQC SOLUTION_SPECIES, %s)" % sp.where
        substances.append(rec)
        mapping.append((n, sym, "aqueous species", formula, "%.6f" % logk_eval(coeffs, TST), sp.where))

    n_solid = n_gas = 0
    for (pname, (ph, comp)), sym, kind in zip(ok_ph.items(), ph_syms, kinds):
        coeffs, src = logk_coeffs(ph.logk, db.named)
        scale = getattr(ph, "scale", 1.0)
        if scale != 1.0:
            coeffs = [x / scale for x in coeffs]
        fco = [-x for x in coeffs]
        if kind == "gas" and gas_standard == "atm":
            fco[0] += LOG_ATM
        reactants = [{"symbol": sym_of[r], "coefficient": -c} for c, r in ph.terms]
        reactants.append({"symbol": sym, "coefficient": 1})
        reactants = merge_terms(reactants)
        vm = ph.vm / 10.0 if (ph.vm and kind == "solid") else 0.0
        dV, vmeth = volume_method(reactants, vm, sym, water=water_volume)
        eq = "%s = %s" % (ph.formula, " + ".join("%g %s" % (c, r) for c, r in ph.terms))
        reactions.append(make_reaction(sym, reactants, fco, src, ph.comment, eq, dV, vmeth, label))
        f = chem.gems_formula(ph.formula, icmap)
        rec = {"symbol": sym, "name": pname, "formula": f, "formula_charge": 0, "Tst": TST, "Pst": PST,
               "mass_per_mole": val(mm(comp[0]), "g/mol"), "datasources": [label], "reaction": sym,
               "comment": "reaction-dependent (PHREEQC PHASES, %s, log K diss. 25 C = %.4f)"
                          % (ph.where, logk_eval(coeffs, TST))}
        if kind == "gas":
            n_gas += 1
            rec.update({"aggregate_state": {"0": "AS_GAS"}, "class_": {"1": "SC_GASFLUID"}})
            if ph.t_c is not None:
                rec["comment"] += "; PHREEQC Peng-Robinson T_c %s K, P_c %s atm, omega %s (GEMS: ideal gas)" % (
                    ph.t_c, ph.p_c, ph.omega)
        else:
            n_solid += 1
            rec.update({"aggregate_state": {"3": "AS_CRYSTAL"}, "class_": {"0": "SC_COMPONENT"}})
            if vm:
                rec["sm_volume"] = val(vm, "J/bar")
        if ph.label != pname:
            rec["comment"] += "; .dat line: %r" % ph.label
        substances.append(rec)
        mapping.append((pname, sym, kind, f, "%.6f" % logk_eval(coeffs, TST), ph.where))

    inv = {v: k for k, v in icmap.items()}
    for s in substances:
        if s["symbol"] in ("H2O@",):
            continue
        c, z = chem.gems_composition(s["formula"])
        c = {inv.get(e, e): v for e, v in c.items()}
        ref = comp_of.get(s["name"]) if "4" in s["aggregate_state"] else comp_of.get("@phase:" + s["name"])
        if ref is not None and (abs(z - ref[1]) > 1e-9 or any(abs(c.get(e, 0) - ref[0].get(e, 0)) > 1e-9
                                                                for e in set(c) | set(ref[0]))):
            raise AssertionError("formula translation error for %s: %s" % (s["name"], s["formula"]))

    out = OrderedDict()
    out["thermodataset"] = [name]
    out["datasources"] = ["Converted from %s with phreeqc2gems" % os.path.basename(dat)]
    out["comment"] = ("LMA convention: G0 = 0 for primary master species other than H2O@ (unless masters are "
                      "given): exact for equilibrium, not for absolute G0/H0/S0. Gas standard state: %s."
                      % ("1 atm (as PHREEQC)" if gas_standard == "atm" else "1 bar"))
    out["elements"] = elements
    out["substances"] = substances
    out["reactions"] = reactions
    base = os.path.join(outdir, name)
    conv.files["json"] = base + "-thermofun.json"
    with open(conv.files["json"], "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, ensure_ascii=False)
    conv.files["symbols"] = base + "-symbols.csv"
    with open(conv.files["symbols"], "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["phreeqc_name", "gems_symbol", "type", "gems_formula", "logK25_dat", "where"])
        w.writerows(mapping)

    act = OrderedDict()
    act["phreeqc_model"] = db.activity_model
    act["gas_standard"] = gas_standard
    act["water_volume_in_dV"] = water_volume
    act["species"] = OrderedDict()
    for n, sym in zip(aq_names, aq_syms):
        sp = ok_aq[n]
        act["species"][sym] = {"name": n, "charge": comp_of[n][1], "gamma": sp.gamma, "llnl_gamma": sp.llnl_gamma,
                               "co2_llnl_gamma": sp.co2_llnl_gamma}
    act["llnl"] = db.llnl
    act["sit"] = [[sym_of[a], sym_of[b], v] for a, b, v in db.sit if a in sym_of and b in sym_of]
    nsit_lost = len(db.sit) - len(act["sit"])
    if nsit_lost:
        conv.notes.append(_note("INFO", "SIT", "%d SIT pairs refer to species not converted" % nsit_lost))
    act["pitzer"] = db.pitzer
    act["elements"] = {e: icmap[e] for e in used_el}
    conv.files["activity"] = base + "-activity.json"
    with open(conv.files["activity"], "w", encoding="utf-8") as f:
        json.dump(act, f, indent=1)

    conv.counts = {"elements": len(used_el), "aqueous": len(aq_names), "masters": len(primary),
                   "solids": n_solid, "gases": n_gas, "reactions": len(reactions)}
    conv.files["report"] = base + "-conversion.txt"
    _write_report(conv, db, dat)
    return conv


def _note(level, where, text):
    from .datparser import Note
    return Note(level, where, text)


def _fmt_imb(imb):
    return "(" + ", ".join("%s %+g" % kv for kv in sorted(imb.items())) + ")"


def _write_report(conv, db, dat):
    L = []
    L.append("Conversion of %s (PHREEQC) to ThermoFun / GEMS with phreeqc2gems" % os.path.basename(dat))
    L.append("")
    L.append(conv.summary())
    L.append("PHREEQC aqueous activity model detected: %s" % conv.activity_model)
    L.append("GEMS element symbols changed: %s" % (", ".join("%s->%s" % kv for kv in conv.icmap.items()
                                                             if kv[0] != kv[1]) or "none"))
    n_vm = sum(1 for s in db.species.values() if s.vm)
    if n_vm:
        L.append("NOTE: %d aqueous species have -Vm: their volumes are not converted. log K are identical at "
                 "1 atm; above, the pressure effect of these species is missing." % n_vm)
    L.append("")
    L.append("Dropped (%d):" % len(conv.dropped))
    for kind, n, why in conv.dropped:
        L.append("  %-8s %-30s %s" % (kind, n, why))
    L.append("")
    L.append("Notes from the reader (%d):" % len(conv.notes))
    for nt in conv.notes:
        L.append("  " + str(nt))
    with open(conv.files["report"], "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")
