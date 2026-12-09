import csv
import json
import math
import os
import statistics
import time

from . import chem
from .iphreeqc import Phreeqc, PhreeqcError

LN10 = chem.LN10
LOG_ATM = math.log10(1.01325)


def _quiet():
    try:
        import xgems
        if hasattr(xgems, "ChemicalEngine"):
            pass
    except ImportError:
        pass


class Conv:

    def __init__(self, dbjson):
        self.json = dbjson
        self.db = json.load(open(dbjson, encoding="utf-8"))
        self.subs = {s["symbol"]: s for s in self.db["substances"]}
        self.reac = {r["symbol"]: r for r in self.db["reactions"]}
        act = dbjson.replace("-thermofun.json", "-activity.json")
        self.act = json.load(open(act, encoding="utf-8")) if os.path.exists(act) else {}
        self.gas_standard = self.act.get("gas_standard", "atm")
        self.emap = self.act.get("elements", {})
        self.erev = {v: k for k, v in self.emap.items()}
        self._eng = None

    @property
    def engine(self):
        if self._eng is None:
            import thermofun as fun
            self._eng = fun.ThermoEngine(fun.Database(self.json))
        return self._eng

    def electrons(self, s, _cache={}):
        key = (self.json, s)
        if key in _cache:
            return _cache[key]
        if s == "e-":
            v = 1.0
        elif s not in self.reac:
            v = 0.0
        else:
            r = self.reac[s]
            own = sum(t["coefficient"] for t in r["reactants"] if t["symbol"] == s)
            v = -sum(t["coefficient"] * self.electrons(t["symbol"]) for t in r["reactants"]
                     if t["symbol"] != s) / own
        _cache[key] = v
        return v

    def kind(self, s):
        st = list(self.subs[s]["aggregate_state"].values())[0]
        return {"AS_AQUEOUS": "aq", "AS_GAS": "gas"}.get(st, "solid")

    def composition(self, s):
        return chem.gems_composition(self.subs[s]["formula"])

    def logk_json(self, sym, TK, Pa, cache):
        r = self.reac[sym]
        dG = 0.0
        for t in r["reactants"]:
            k = (t["symbol"], TK, Pa)
            if k not in cache:
                cache[k] = self.engine.thermoPropertiesSubstance(TK, Pa, t["symbol"]).gibbs_energy.val
            dG += t["coefficient"] * cache[k]
        lk = -dG / (8.31451 * TK * LN10)
        if self.kind(sym) != "aq":
            lk = -lk
            if self.kind(sym) == "gas" and self.gas_standard == "atm":
                lk += LOG_ATM
        return lk


def check_logk(dat, dbjson, temps_C=(0.01, 25, 50, 75, 100), P_atm=1.0, out_csv=None, chunk=400):
    cv = Conv(dbjson)
    items = [s for s in cv.reac if s in cv.subs]
    try:
        pq = Phreeqc(dat)
    except PhreeqcError as err:
        return {"error": str(err).splitlines()[0][:300], "stats": {}, "worst": [], "missing": [], "n": len(items)}
    rows, cache = [], {}
    Pa = max(P_atm * 101325.0, 1e5) if P_atm > 1 else 1e5
    for T in temps_C:
        TK = T + 273.15
        for i0 in range(0, len(items), chunk):
            part = items[i0:i0 + chunk]
            lines = ["SOLUTION 1", " temp %g" % T, " pressure %g" % P_atm, "SELECTED_OUTPUT 1", " -reset false",
                     "USER_PUNCH 1", " -headings " + " ".join("k%d" % i for i in range(len(part)))]
            for i, s in enumerate(part):
                fn = "LK_SPECIES" if cv.kind(s) == "aq" else "LK_PHASE"
                lines.append(" %d PUNCH %s(\"%s\")" % (10 * (i + 1), fn, cv.subs[s]["name"]))
            lines.append("END")
            res = pq.run("\n".join(lines))
            for i, s in enumerate(part):
                lp = res["k%d" % i]
                lj = cv.logk_json(s, TK, Pa, cache)
                rows.append((s, cv.subs[s]["name"], cv.kind(s), T, lp, lj, lj - lp if lp > -999 else None))
    stats = {}
    for T in temps_C:
        d = [abs(r[6]) for r in rows if r[3] == T and r[6] is not None]
        stats[T] = (max(d) if d else 0.0, statistics.mean(d) if d else 0.0, len(d))
    missing = sorted({r[1] for r in rows if r[6] is None})
    worst = sorted([r for r in rows if r[6] is not None], key=lambda r: -abs(r[6]))[:10]
    if out_csv:
        with open(out_csv, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["symbol", "phreeqc_name", "kind", "T_C", "logK_PHREEQC", "logK_GEMS", "diff"])
            w.writerows(rows)
    return {"stats": stats, "worst": worst, "missing": missing, "P_atm": P_atm, "n": len(items)}


def clean_charge(cb, tol=1e-12):
    return 0.0 if abs(cb) < tol else cb


def phreeqc_bulk(pq, solution_lines, elements_phreeqc):
    so = ["SELECTED_OUTPUT 1", " -reset false", " -water true", " -totals " + " ".join(elements_phreeqc),
          "USER_PUNCH 1", " -headings totH totO cb", " 10 PUNCH TOTMOLE(\"H\"), TOTMOLE(\"O\"), CHARGE_BALANCE",
          "END"]
    r = pq.run("\n".join(list(solution_lines) + so))
    mw = r["mass_H2O"]
    b = {"H": r["totH"], "O": r["totO"], "Zz": clean_charge(r["cb"])}
    for e in elements_phreeqc:
        b[e] = r["%s(mol/kgw)" % e] * mw
    return b


def equilibrium_case(dat, dbjson, elements, T_C=25.0, pH=7.0, pe=4.0, nacl=0.01, trace=1e-6, carb=1e-4,
                     workdir="validation_gems", tag="case", aq_model="auto", fmt="j"):
    from .gems3k import make_system, robust_equilibrate
    cv = Conv(dbjson)
    els = [e for e in elements if e in cv.emap]
    for e in ("Na", "Cl", "C"):
        if e in cv.emap and e not in els:
            els.append(e)
    trace_el = [e for e in els if e not in ("H", "O", "Na", "Cl", "C")]
    sol = ["SOLUTION 1", " temp %g" % T_C, " units mol/kgw", " pH %g" % pH, " pe %g" % pe]
    if "Na" in els:
        sol.append(" Na %g" % nacl)
    if "Cl" in els:
        sol.append(" Cl %g charge" % nacl)
    if "C" in els:
        sol.append(" C %g" % carb)
    sol += [" %s %g" % (e, trace) for e in trace_el]
    ics = {cv.emap[e] for e in els} | {"H", "O", "Zz"}
    aq = [s for s in cv.subs if cv.kind(s) == "aq" and s != "e-" and set(cv.composition(s)[0]) <= ics]
    phs = [s for s in cv.subs if cv.kind(s) != "aq" and set(cv.composition(s)[0]) <= ics]
    pq = Phreeqc(dat)
    so = ["SELECTED_OUTPUT 1", " -reset false", " -pH true", " -pe true", " -ionic_strength true", " -water true",
          " -totals " + " ".join(e for e in els if e not in ("H", "O")),
          " -molalities " + " ".join(cv.subs[s]["name"] for s in aq if s != "H2O@"),
          "USER_PUNCH 1"]
    heads, punch = ["totH", "totO", "cb"], ["TOTMOLE(\"H\")", "TOTMOLE(\"O\")", "CHARGE_BALANCE"]
    for i, s in enumerate(aq):
        if s == "H2O@":
            continue
        heads += ["lg%d" % i, "lk%d" % i]
        punch += ["LG(\"%s\")" % cv.subs[s]["name"], "LK_SPECIES(\"%s\")" % cv.subs[s]["name"]]
    for i, s in enumerate(phs):
        heads += ["si%d" % i, "lkp%d" % i]
        punch += ["SI(\"%s\")" % cv.subs[s]["name"], "LK_PHASE(\"%s\")" % cv.subs[s]["name"]]
    so.append(" -headings " + " ".join(heads))
    for k in range(0, len(punch), 20):
        so.append(" %d PUNCH %s" % (10 + k, ", ".join(punch[k:k + 20])))
    so.append("END")
    t0 = time.time()
    try:
        ph = pq.run("\n".join(sol + so))
    except PhreeqcError as err:
        return {"tag": tag, "error": "PHREEQC: %s" % err}
    mw = ph["mass_H2O"]
    b = {"H": ph["totH"], "O": ph["totO"], "Zz": clean_charge(ph["cb"])}
    for e in els:
        if e not in ("H", "O"):
            b[cv.emap[e]] = ph["%s(mol/kgw)" % e] * mw
    TK = T_C + 273.15
    sysm = make_system(dbjson, sorted(ics - {"Zz"}), solids=[], gases=[], outdir=os.path.join(workdir, tag),
                       name=tag, T=TK, aq_model=aq_model, fmt=fmt)
    eng, code, gap, kw = robust_equilibrate(sysm.lst, [b.get(i, 0.0) for i in sysm.ics], TK)
    res = {"tag": tag, "T_C": T_C, "pH_set": pH, "pe_set": pe, "elements": len(els), "aq_species": len(sysm.aq),
           "code": code, "gap": gap, "ipm": kw, "aq_model": sysm.aq_model, "notes": sysm.notes}
    if code not in (2, 6):
        res["error"] = "GEMS did not converge (code %d)" % code
        return res
    mol, lna, lng = eng.speciesMolalities(), eng.lnActivities(), eng.lnActivityCoefficients()
    act = {d: lna[j] / LN10 for j, d in enumerate(sysm.dcs)}
    act["e-"] = -eng.pe()
    res.update(pH=(ph["pH"], eng.pH()), pe=(ph["pe"], eng.pe()), I=(ph["mu"], eng.ionicStrength()))
    cmp, gam, ma = [], [], []
    idx = {d: j for j, d in enumerate(sysm.dcs)}
    for i, s in enumerate(aq):
        if s == "H2O@":
            continue
        j = idx[s]
        mp = ph.get("m_%s(mol/kgw)" % cv.subs[s]["name"], 0.0)
        if mp > 1e-12:
            cmp.append((s, mp, mol[j], math.log10(max(mol[j], 1e-300)) - math.log10(mp)))
            gam.append((s, ph["lg%d" % i], lng[j] / LN10, lng[j] / LN10 - ph["lg%d" % i]))
        lk = ph["lk%d" % i]
        r = cv.reac.get(s)
        if r and lk > -999 and all(t["symbol"] in act and math.isfinite(act[t["symbol"]]) for t in r["reactants"]):
            ma.append((s, sum(t["coefficient"] * act[t["symbol"]] for t in r["reactants"]) - lk))
    si, cache = [], {}
    for i, s in enumerate(phs):
        r = cv.reac.get(s)
        lk, sp = ph["lkp%d" % i], ph["si%d" % i]
        if not r or lk <= -999 or sp <= -999:
            continue
        terms = [t for t in r["reactants"] if t["symbol"] != s]
        if not all(t["symbol"] in act and math.isfinite(act[t["symbol"]]) for t in terms):
            continue
        si_g = sum(-t["coefficient"] * act[t["symbol"]] for t in terms) - cv.logk_json(s, TK, 1e5, cache)
        si.append((s, sp, si_g, si_g - sp))
    # pe is fixed by the bulk composition only if some element has two redox states above 1e-8 mol/kgw
    cap = {}
    for s in aq:
        if s == "H2O@":
            continue
        m = ph.get("m_%s(mol/kgw)" % cv.subs[s]["name"], 0.0)
        comp = cv.composition(s)[0]
        ne = cv.electrons(s)
        for el, n in comp.items():
            if el in ("H", "O") and s not in ("H2@", "O2@"):
                continue
            key = round(ne / n, 3) if el not in ("H", "O") else "w"
            cap.setdefault(el, {}).setdefault(key, 0.0)
            cap[el][key] += m * n
    poise = 0.0
    for el, d in cap.items():
        vals = sorted(d.values(), reverse=True)
        poise = max(poise, d["w"] if el in ("H", "O") else (vals[1] if len(vals) > 1 else 0.0))
    poised = poise >= 1e-8
    redox = {x for x in cv.subs if abs(cv.electrons(x)) > 1e-9}
    res.update(molalities=cmp, gammas=gam, mass_action=ma, si=si, seconds=time.time() - t0, poise=poise,
               poised=poised, redox=redox)
    return res


def element_groups(dbjson, size=8, base=("Na", "Cl", "C")):
    cv = Conv(dbjson)
    els = [e for e in cv.emap if e not in ("H", "O") + tuple(base)]
    return [els[i:i + size] for i in range(0, len(els), size)]


def _stat(vals):
    vals = [abs(v) for v in vals]
    return (max(vals), statistics.median(vals)) if vals else (0.0, 0.0)


def validate(dat, outdir, dbjson=None, temps_C=(0.01, 25, 50, 75, 100), pressures_atm=(1.0,),
             cases=((25, 7, 4), (25, 10, -6), (60, 8, 0)), group_size=8, nacl=0.01, report=None,
             aq_model="auto", max_groups=None):
    if dbjson is None:
        cands = [f for f in os.listdir(outdir) if f.endswith("-thermofun.json")]
        if len(cands) != 1:
            raise ValueError("give dbjson (found %s)" % cands)
        dbjson = os.path.join(outdir, cands[0])
    vdir = os.path.join(outdir, "validation")
    os.makedirs(vdir, exist_ok=True)
    name = os.path.basename(dbjson).replace("-thermofun.json", "")
    L = ["# Validation of %s against PHREEQC" % name, "",
         "PHREEQC (IPhreeqc) reads `%s`; GEMS (xGEMS) reads `%s`." % (os.path.basename(dat),
                                                                     os.path.basename(dbjson)), ""]
    cv = Conv(dbjson)
    L += ["PHREEQC activity model: **%s**; gas standard state: %s." % (cv.act.get("phreeqc_model"),
                                                                       cv.gas_standard), ""]
    L += ["## 1. log K: PHREEQC engine vs ThermoFun G0", "",
          "| P (atm) | T (C) | reactions | max abs dlogK | mean |", "|---|---|---|---|---|"]
    lk_ok = True
    for P in pressures_atm:
        r = check_logk(dat, dbjson, temps_C, P, out_csv=os.path.join(vdir, "logK_P%g.csv" % P))
        if "error" in r:
            L += ["", "**PHREEQC (IPhreeqc) cannot read the .dat**: %s" % r["error"], ""]
            text = "\n".join(L) + "\n"
            with open(report or os.path.join(vdir, "validation.md"), "w", encoding="utf-8") as f:
                f.write(text)
            return text
        for T, (mx, mn, n) in r["stats"].items():
            L.append("| %g | %g | %d | %.1e | %.1e |" % (P, T, n, mx, mn))
            if P == 1.0 and mx > 1e-6:
                lk_ok = False
        if r["missing"]:
            L.append("")
            L.append("Unknown to PHREEQC (LK = -999): %s" % ", ".join(r["missing"][:20]))
        if P == 1.0 and r["worst"] and r["worst"][0][6] and abs(r["worst"][0][6]) > 1e-6:
            L.append("")
            L.append("Worst: " + "; ".join("%s %g C %.2e" % (w[1], w[3], w[6]) for w in r["worst"][:5]))
    L += ["", "Verdict log K at 1 atm: **%s**" % ("OK (< 1e-6)" if lk_ok else "DIFFERENCES"), ""]

    L += ["## 2. Equilibrium tests (trace elements in %g M NaCl, groups of %d elements)" % (nacl, group_size), "",
          "Data check (independent of the activity model): `mass action` = log IAP(GEMS activities) - log K "
          "(PHREEQC), `dSI` = SI from GEMS activities and GEMS log K - SI PHREEQC. Activity model: `dlog gamma` = "
          "GEMS - PHREEQC. `(np)`: redox not poised (no element in two redox states above 1e-8 mol/kgw): pe is "
          "not fixed by the bulk composition, redox species and redox phases are then left out of `dlog m` and "
          "`dSI`.",
          "", "| case | group | GEMS | dpH | dpe | max dlog m | max dlog gamma | max mass action | max dSI |",
          "|---|---|---|---|---|---|---|---|---|"]
    groups = element_groups(dbjson, group_size)
    if max_groups:
        groups = groups[:max_groups]
    allrows = []
    for (T, pH, pe) in cases:
        for gi, g in enumerate(groups):
            tag = "T%g_pH%g_pe%g_g%d" % (T, pH, pe, gi)
            try:
                r = equilibrium_case(dat, dbjson, g, T, pH, pe, nacl=nacl, workdir=os.path.join(vdir, "gems"),
                                     tag=tag, aq_model=aq_model)
            except Exception as err:      # noqa: BLE001
                r = {"tag": tag, "error": "%s: %s" % (type(err).__name__, err)}
            if "error" in r:
                L.append("| %g C pH %g pe %g | %s | %s | | | | | | |" % (T, pH, pe, ",".join(g), r["error"][:80]))
                continue
            np_ = not r["poised"]
            keep = (lambda x: x[0] not in r["redox"]) if np_ else (lambda x: True)
            dm = _stat(x[3] for x in r["molalities"] if keep(x))
            dg = _stat(x[3] for x in r["gammas"])
            dma = _stat(x[1] for x in r["mass_action"])
            dsi = _stat(x[3] for x in r["si"] if keep(x))
            L.append("| %g C pH %g pe %g | %s | %d (%s) | %.4f | %s | %.4f | %.4f | %.1e | %.4f |" % (
                T, pH, pe, ",".join(g), r["code"], r["aq_model"], r["pH"][1] - r["pH"][0],
                ("%.4f" % (r["pe"][1] - r["pe"][0])) + (" (np)" if np_ else ""), dm[0], dg[0], dma[0], dsi[0]))
            for x in r["molalities"]:
                allrows.append((tag, "molality", x[0], x[1], x[2], x[3]))
            for x in r["gammas"]:
                allrows.append((tag, "log_gamma", x[0], x[1], x[2], x[3]))
            for x in r["si"]:
                allrows.append((tag, "SI", x[0], x[1], x[2], x[3]))
    with open(os.path.join(vdir, "equilibrium.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["case", "quantity", "symbol", "PHREEQC", "GEMS", "diff"])
        w.writerows(allrows)
    L += ["", "Details: `validation/equilibrium.csv`, `validation/logK_P*.csv`.", ""]
    text = "\n".join(L) + "\n"
    with open(report or os.path.join(vdir, "validation.md"), "w", encoding="utf-8") as f:
        f.write(text)
    return text
