import json
import math
import os
import shutil

from . import chem

R = 8.31451
TR = 298.15


class GemsSystem:
    def __init__(self, **kw):
        self.__dict__.update(kw)

    def __repr__(self):
        return "GemsSystem(%s: %d ICs, %d DCs, model %s, %s)" % (self.name, len(self.ics), len(self.dcs),
                                                                  self.aq_model, self.lst)


def _load(dbjson):
    db = json.load(open(dbjson, encoding="utf-8"))
    act_path = dbjson.replace("-thermofun.json", "-activity.json")
    act = json.load(open(act_path, encoding="utf-8")) if os.path.exists(act_path) else {}
    return db, act


def psat_water(T):
    Tc, Pc = 647.096, 22.064e6
    if T >= Tc:
        return Pc
    t = 1 - T / Tc
    a = (-7.85951783, 1.84408259, -11.7866497, 22.6807411, -15.9618719, 1.80122502)
    e = (1, 1.5, 3, 3.5, 4, 7.5)
    return Pc * math.exp(Tc / T * sum(ai * t ** ei for ai, ei in zip(a, e)))


def _interp(xs, ys, x):
    if not xs:
        return None
    if x <= xs[0]:
        return ys[0]
    for i in range(1, len(xs)):
        if x <= xs[i]:
            f = (x - xs[i - 1]) / (xs[i] - xs[i - 1])
            return ys[i - 1] + f * (ys[i] - ys[i - 1])
    return ys[-1]


def sit_epsilon(coefs, T):
    a = (list(coefs) + [0.0] * 6)[:6]
    return (a[0] + a[1] * (1 / T - 1 / TR) + a[2] * math.log(T / TR) + a[3] * (T - TR)
            + a[4] * (T * T - TR * TR) + a[5] * (1 / T ** 2 - 1 / TR ** 2))


A25, B25 = 0.5114, 0.3288
I_TEST = (0.001, 0.01, 0.05, 0.1)


def _davies(z, I):
    return -A25 * z * z * (math.sqrt(I) / (1 + math.sqrt(I)) - 0.3 * I)


def _dh(z, I, a, b=0.0):
    return -A25 * z * z * math.sqrt(I) / (1 + B25 * a * math.sqrt(I)) + b * I


def davies_like_size():
    best = None
    for k in range(1, 2001):
        a = k * 0.005
        err = max(abs(_dh(1, I, a) - _davies(1, I)) for I in I_TEST)
        if best is None or err < best[1]:
            best = (a, err)
    return best[0]


A_DAVIES = davies_like_size()


def wateq_errors(spa, species):
    eD, e2 = [], []
    for s, z in species:
        g = spa.get(s, {}).get("gamma")
        for I in I_TEST:
            if z:
                ref = _dh(z, I, g[0], g[1]) if g else _davies(z, I)
                eD.append(_davies(z, I) - ref)
                e2.append(_dh(z, I, g[0] if g else A_DAVIES) - ref)
            else:
                ref = (g[1] if g else 0.1) * I
                eD.append(-ref)
                e2.append(0.0)
    rms = lambda v: math.sqrt(sum(x * x for x in v) / len(v)) if v else 0.0
    return rms(eD), rms(e2)


def make_system(dbjson, elements, solids=(), gases=(), outdir="gems3k", name="sys", T=298.15, P=1e5,
                aq_model="auto", fmt="j", grid_T=None, grid_P=None, exclude=(), bulk=None, default_a=4.0):
    import thermofun as fun
    db, act = _load(dbjson)
    notes = []
    subs = {s["symbol"]: s for s in db["substances"]}
    by_name = {}
    for s in db["substances"]:
        by_name.setdefault(s["name"], s["symbol"])
    emap = act.get("elements", {})
    emass = {e["symbol"]: e["atomic_mass"]["values"][0] for e in db["elements"]}
    ics = set()
    for e in elements:
        e2 = emap.get(e, e)
        if e2 not in emass:
            raise ValueError("element %r not in the database" % e)
        ics.add(e2)
    ics |= {"H", "O"}
    ics = sorted(ics - {"Zz"}) + ["Zz"]
    icset = set(ics)

    def comp_of(s):
        c, z = chem.gems_composition(subs[s]["formula"])
        c = dict(c)
        if z:
            c["Zz"] = z
        return c

    def pick(lst, state):
        if lst == "all":
            return sorted(s for s, r in subs.items() if state in r["aggregate_state"].values()
                          and s not in exclude and set(comp_of(s)) <= icset)
        out = []
        for x in lst or ():
            s = x if x in subs else by_name.get(x)
            if s is None:
                raise ValueError("phase %r not in the database" % x)
            if not set(comp_of(s)) <= icset:
                raise ValueError("%s contains elements outside %s" % (s, ics))
            out.append(s)
        return out

    aq = sorted(s for s, r in subs.items() if r["aggregate_state"].get("4") == "AS_AQUEOUS"
                and s not in ("e-", "H2O@", "H+") and s not in exclude and set(comp_of(s)) <= icset)
    aq += ["H+", "H2O@"]                               # water must be the last aqueous species
    sol = pick(solids, "AS_CRYSTAL")
    gas = pick(gases, "AS_GAS")
    dcs = aq + gas + sol
    phases = [("aq_gen", "a", aq)] + ([("gas_gen", "g", gas)] if gas else []) + [(m, "s", [m]) for m in sol]
    nPS = 1 + (1 if gas else 0)

    pm = act.get("phreeqc_model", "davies")
    spa = act.get("species", {})
    zof = [(s, r["formula_charge"]) for s, r in subs.items()
           if r["aggregate_state"].get("4") == "AS_AQUEOUS" and s not in ("H2O@", "e-")]
    if pm in ("wateq", "davies"):
        eD, e2 = wateq_errors(spa, zof)
        if aq_model == "auto":
            aq_model = "2" if e2 < eD else "D"
        notes.append("%s database: estimated RMS error on log gamma (I <= 0.1) %.4f with GEMS 'D' (Davies, neutral "
                     "gamma = 1), %.4f with GEMS '2' (Debye-Hueckel, individual a, neutral 0.1 I); '%s' used"
                     % ("WATEQ (-gamma a b for some ions, Davies for the others)" if pm == "wateq" else "Davies",
                        eD, e2, aq_model))
    if aq_model == "auto":
        aq_model = {"davies": "D", "llnl": "3", "sit": "S", "pitzer": "D"}.get(pm, "D")
    if pm == "pitzer":
        notes.append("Pitzer database: Pitzer parameters not converted, Davies used (low ionic strength only)")
    nA = len(aq)
    LsMdc, DMc, IPx = [0, 0, 0], [], []
    if aq_model == "D":
        LsMod, PMc = [2, 0, 4], [0.0, 0.0, 0.0, 1, 0, 0, 0, 0]
    elif aq_model in ("3", "2"):
        if aq_model == "3":
            L = act.get("llnl", {})
            Tc = [t for t in L.get("temperatures", [])]
            bdot = _interp(Tc, L.get("bdot", []), T - 273.15) if L.get("bdot") else 0.041
            LsMod, PMc = [2, 0, 4], [bdot, 3.72, 0, 1, 0, 0, 0, 0]
            notes.append("b-dot = %.4f (LLNL table at %.2f C; constant in GEMS)" % (bdot, T - 273.15))
        else:
            LsMod, PMc = [2, 0, 4], [0.0, 3.72, 1, 1, 0, 0, 0, 0]
        LsMdc = [2, 0, 0]
        miss = []
        for s in aq:
            p = spa.get(s, {})
            gw = p.get("gamma")
            a = p.get("llnl_gamma") if aq_model == "3" else (gw[0] if gw else None)
            z = chem.gems_composition(subs[s]["formula"])[1] if s != "H2O@" else 0
            if a is None:
                if z:
                    miss.append(s)
                # LLNL: an ion without -llnl_gamma has gamma = 1 in PHREEQC; a huge ion size mimics it
                a = 1e5 if aq_model == "3" else (A_DAVIES if pm in ("wateq", "davies") else default_a)
            bg = ((gw[1] if gw else 0.1) if (aq_model == "2" and z == 0 and s != "H2O@") else 0.0)
            DMc += [a, bg]
            if p.get("co2_llnl_gamma"):
                notes.append("%s: PHREEQC Drummond CO2 activity coefficient not available in GEMS (gamma = 1)" % s)
        if miss:
            notes.append("%d ions without ion size parameter (%s): %s" % (
                len(miss), "gamma ~ 1 as PHREEQC" if aq_model == "3" else
                ("a = %.3f, closest to Davies" % A_DAVIES if pm in ("wateq", "davies") else "a = %g" % default_a),
                ", ".join(miss[:10])))
    elif aq_model == "S":
        idx = {s: j for j, s in enumerate(aq)}
        pairs = []
        tdep = False
        for a, b, coefs in act.get("sit", []):
            if a in idx and b in idx and a != b:
                pairs.append((idx[a], idx[b], sit_epsilon(coefs, T)))
                tdep = tdep or any(abs(c) > 0 for c in coefs[1:])
        for i, j, e in pairs:
            IPx += [i, j]
        PMc = []
        for i, j, e in pairs:
            PMc += [e, 0.0]
        LsMod = [len(pairs), 2, 2]
        if tdep:
            notes.append("SIT epsilon(T) evaluated at %.2f C (constant in GEMS)" % (T - 273.15))
        notes.append("SIT: %d interaction pairs in the system; water activity from mole fraction in GEMS" % len(pairs))
    else:
        raise ValueError("aq_model must be auto, D, 2, 3 or S")

    ccDC = ["W" if d == "H2O@" else ("T" if d == "H+" else "S") for d in aq] + ["G"] * len(gas) + ["O"] * len(sol)
    A = []
    for d in dcs:
        c = comp_of(d)
        A.extend([c.get(i, 0.0) for i in ics])
    DCmm = [sum(emass.get(k, 0.0) * v for k, v in comp_of(d).items() if k != "Zz") / 1000 for d in dcs]
    ICmm = [emass.get(i, 0.0) / 1000 for i in ics]
    ccIC = ["z" if i == "Zz" else ("h" if i == "H" else ("o" if i == "O" else "e")) for i in ics]

    if fmt == "f":
        gT, gP = [T], [P]
    elif fmt == "j":
        gT = sorted(grid_T) if grid_T else [T]
        gP = sorted(grid_P) if grid_P else [P]
    else:
        raise ValueError("fmt must be 'f' or 'j'")
    eng = fun.ThermoEngine(fun.Database(dbjson))
    nT, nP = len(gT), len(gP)
    ng = nT * nP
    G0, H0, S0, Cp0, V0 = ([0.0] * (len(dcs) * ng) for _ in range(5))
    denW, epsW = [0.0] * (5 * ng), [0.0] * (5 * ng)
    for iP, p_ in enumerate(gP):
        for iT, t_ in enumerate(gT):
            k = iP * nT + iT
            for j, d in enumerate(dcs):
                pr = eng.thermoPropertiesSubstance(t_, p_, d)
                G0[j * ng + k] = pr.gibbs_energy.val
                H0[j * ng + k] = pr.enthalpy.val
                S0[j * ng + k] = pr.entropy.val
                Cp0[j * ng + k] = pr.heat_capacity_cp.val
                V0[j * ng + k] = pr.volume.val * 1e-5
            wp = eng.propertiesSolvent(t_, p_, "H2O@")
            we = eng.electroPropertiesSolvent(t_, p_, "H2O@")
            for q, v in enumerate((wp.density.val, wp.densityT.val, wp.densityTT.val, wp.densityP.val * 1e5,
                                   wp.densityPP.val)):
                denW[q * ng + k] = v
            for q, v in enumerate((we.epsilon.val, we.epsilonT.val, we.epsilonTT.val, we.epsilonP.val,
                                   we.epsilonPP.val)):
                epsW[q * ng + k] = v
    Psat = [psat_water(t_) for t_ in gT]

    nIC, nDC, nPH = len(ics), len(dcs), len(phases)
    dch = {"nIC": nIC, "nDC": nDC, "nPH": nPH, "nPS": nPS, "nDCs": sum(len(p[2]) for p in phases[:nPS]),
           "nICb": nIC, "nDCb": nDC, "nPHb": nPH, "nPSb": nPS, "nTp": nT, "nPp": nP, "iGrd": 0, "fAalp": 1,
           "mLook": 0, "xic": list(range(nIC)), "xdc": list(range(nDC)), "xph": list(range(nPH)),
           "ICNL": ics, "ccIC": ccIC, "ICmm": ICmm, "DCNL": dcs, "ccDC": ccDC, "DCmm": DCmm,
           "PHNL": [p[0] for p in phases], "ccPH": [p[1] for p in phases],
           "nDCinPH": [len(p[2]) for p in phases], "A": A, "Ttol": 0.1 if nT > 1 else 1, "TKval": gT,
           "Psat": Psat, "Ptol": 1000 if nP > 1 else 50000, "Pval": gP, "denW": denW,
           "denWg": [0.0] * (5 * ng), "epsW": epsW, "epsWg": [1.0 if q < ng else 0.0 for q in range(5 * ng)],
           "V0": V0, "G0": G0, "H0": H0, "S0": S0, "Cp0": Cp0}
    sMod = ["%sNNSNNNN" % aq_model] + (["INNINNNN"] if gas else [])
    ipm = {"ID_key": "%s G  %s  0  0  1  25  0" % (name, name), "pa_PE": 1, "PV": 1, "PSOL": 0, "PAalp": "+",
           "PSigm": "+", "Lads": 0, "FIa": 0, "FIat": 0, "pa_DB": 1e-17, "pa_DHB": 1e-15, "pa_EPS": 1e-10,
           "pa_DK": 1e-06, "pa_DS": 1e-20, "pa_DF": 0.01, "pa_DFM": 0.01, "pa_DP": 130, "pa_IIM": 9999,
           "pa_PD": 2, "pa_PRD": -5, "pa_AG": 1, "pa_DGC": 0, "pa_PSM": 1, "pa_GAR": 1, "pa_GAH": 1000,
           "pa_XwMin": 1e-13, "pa_ScMin": 1e-13, "pa_DcMin": 1e-33, "pa_PhMin": 1e-20, "pa_ICmin": 1e-05,
           "pa_PC": 2, "pa_DFYw": 1e-05, "pa_DFYaq": 1e-05, "pa_DFYid": 1e-05, "pa_DFYr": 1e-05,
           "pa_DFYh": 1e-05, "pa_DFYc": 1e-05, "pa_DFYs": 1e-06, "pa_DW": 1, "pa_DT": 0, "pa_GAS": 0.001,
           "pa_DG": 1000, "pa_DNS": 12.05, "pa_IEPS": 0.001, "pKin": 0, "pa_DKIN": 1e-10, "pa_PLLG": 30000,
           "tMin": 0, "sMod": sMod, "LsMod": LsMod + ([0, 0, 0] if gas else [])}
    if IPx:
        ipm["IPxPH"] = IPx
    if PMc:
        ipm["PMc"] = PMc
    ipm["LsMdc"] = LsMdc + ([0, 0, 0] if gas else [])
    if DMc:
        ipm["DMc"] = DMc
    ipm.update({"LsMdc2": [0, 0, 0] * nPS, "LsPhl": [0, 0] * nPH,
                "SorMc": [0] * (16 * nPS), "LsISmo": [0] * (4 * nPS), "LsESmo": [0] * (4 * nPS),
                "kMod": ["NNNNNN"] * nPH, "LsKin": [0] * (6 * nPH), "PfFact": [1] * nPH, "LsUpt": [0] * (2 * nPS),
                "B": bulk or [0.0] * nIC, "Pparc": [1] * nDC, "fDQF": [0] * nDC, "lnGmf": [0] * nDC,
                "RLC": ["B"] * nDC, "RSC": ["M"] * nDC, "DLL": [0] * nDC, "DUL": [1e6] * nDC,
                "Aalp": [0] * nPH, "Sigw": [0] * nPH, "Sigg": [0] * nPH, "YOF": [0] * nPH,
                "dcMod": [("HWF" if d == "H2O@" else "HKF") for d in aq] + ["CSN"] * len(gas) + ["CSC"] * len(sol),
                "mui": list(range(nIC)), "muk": list(range(nPH)), "muj": list(range(nDC))})
    dbr = {"NodeHandle": 0, "NodeTypeHY": 0, "NodeTypeMT": 0, "NodeStatusFMT": -1, "NodeStatusCH": 1,
           "IterDone": 0, "TK": T, "P": P, "Vs": 0, "Vi": 0, "Ms": 0, "Mi": 0, "Hs": 0, "Hi": 0, "Gs": 0,
           "IS": 0, "pH": 0, "pe": 0, "Eh": 0, "Tm": 0, "dt": 0, "bIC": bulk or [0.0] * nIC,
           "rMB": [0] * nIC, "uIC": [0] * nIC, "bSP": [0] * nIC, "xDC": [0] * nDC, "gam": [1] * nDC,
           "dll": [0] * nDC, "dul": [1e6] * nDC, "aPH": [0] * nPH, "xPH": [0] * nPH, "vPS": [0] * nPS,
           "mPS": [0] * nPS, "xPA": [0] * nPS, "amru": [1e6] * nPS, "amrl": [0] * nPS, "omPH": [0] * nPH,
           "bPS": [0] * (nIC * nPS)}
    os.makedirs(outdir, exist_ok=True)

    def w(fn, key, obj):
        with open(os.path.join(outdir, fn + ".json"), "w") as f:
            json.dump([{"_key": fn, "set": name, key: obj}], f, indent=1)
    w(name + "-dch", "dch", dch)
    w(name + "-ipm", "ipm", ipm)
    w(name + "-dbr-0-0000", "dbr", dbr)
    lst = os.path.join(outdir, name + "-dat.lst")
    with open(lst, "w") as f:
        if fmt == "f":
            shutil.copy(dbjson, os.path.join(outdir, name + "-fun.json"))
            f.write('-f "%s-dch.json" "%s-ipm.json" "%s-fun.json" "%s-dbr-0-0000.json"\n' % ((name,) * 4))
        else:
            f.write('-j "%s-dch.json" "%s-ipm.json" "%s-dbr-0-0000.json"\n' % ((name,) * 3))
    if fmt == "j" and (T < gT[0] - 1e-6 or T > gT[-1] + 1e-6):
        notes.append("T = %g K outside the grid %g-%g K: GEMS3K extrapolates" % (T, gT[0], gT[-1]))
    return GemsSystem(lst=lst, ics=ics, dcs=dcs, aq=aq, solids=sol, gases=gas, aq_model=aq_model,
                      phreeqc_model=pm, notes=notes, name=name, outdir=outdir, fmt=fmt, grid=(gT, gP))


def primal_dual_gap(engine):
    m, la, lg = engine.speciesMolalities(), engine.lnActivities(), engine.lnActivityCoefficients()
    nA = engine.numSpeciesInPhase(0)
    gaps = [abs(lg[j] + math.log(m[j]) - la[j]) / math.log(10) for j in range(nA - 1) if m[j] > 1e-14]
    return max(gaps) if gaps else 0.0


TRIALS = ({}, {"pa_DFYaq": 1e-4}, {"pa_DFYaq": 1e-6, "pa_DFYw": 1e-6}, {"pa_AG": 0.7, "pa_DGC": 0.07},
          {"pa_DFYaq": 1e-3}, {"pa_DFYaq": 1e-4, "pa_AG": 0.7, "pa_DGC": 0.07})


def robust_equilibrate(lst, b, T, P=1e5, tol=1e-2, trials=TRIALS):
    import xgems
    ipmfile = [f for f in open(lst).read().split('"') if f.endswith("-ipm.json")][0]
    ipmfile = os.path.join(os.path.dirname(lst), ipmfile)
    ipm0 = json.load(open(ipmfile))
    best = None
    try:
        for kw in trials:
            x = json.loads(json.dumps(ipm0))
            x[0]["ipm"].update(kw)
            json.dump(x, open(ipmfile, "w"), indent=1)
            e = xgems.ChemicalEngine(lst)
            e.setColdStart()
            code = e.equilibrate(T, P, list(b))
            gap = primal_dual_gap(e) if code in (2, 6) else 1e99
            if best is None or gap < best[2]:
                best = (e, code, gap, kw)
            if gap < tol:
                break
    finally:
        json.dump(ipm0, open(ipmfile, "w"), indent=1)
    return best
