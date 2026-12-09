import math
import os
import re
import sys

USAGE = "usage: python scripts\\summary.py output [databases...]"

NAMES = ["phreeqc", "wateq4f", "minteq.v4", "llnl", "PHREEQC_ThermoddemV1.10_15Dec2020", "core10",
         "Kinec_v3", "gaucher", "PHREEQC_Davies_e-_ThermoChimie13a", "PHREEQC_eDH_e-_ThermoChimie13a",
         "PHREEQC_SIT_e-_ThermoChimie_v13a", "pitzer", "Amm"]


def fnum(x):
    try:
        return float(x.split()[0])
    except (ValueError, IndexError):
        return float("nan")


def summarize(out, n):
    f = os.path.join(out, n, "validation", "validation.md")
    if not os.path.exists(f):
        return None
    t = open(f, encoding="utf-8").read()
    if "cannot read" in t:
        return {"name": n, "unreadable": re.search(r"cannot read the \.dat\*\*: (.*)", t).group(1)[:120]}
    lk, nreac = {}, 0
    for m in re.finditer(r"^\| ([\d.]+) \| ([\d.]+) \| (\d+) \| ([\d.e+-]+) \|", t, re.M):
        P, T, nr, mx = m.groups()
        lk[P] = max(lk.get(P, 0.0), float(mx))
        nreac = int(nr)
    model = re.search(r"PHREEQC activity model: \*\*(\w+)\*\*", t).group(1)
    rows = [l.split("|") for l in t.splitlines() if re.match(r"^\| [\d.]+ C pH", l)]
    ok = [r for r in rows if r[3].strip()[:1].isdigit()]
    poised = [r for r in ok if "(np)" not in r[5]]

    def mx(rs, i):
        v = [abs(fnum(r[i])) for r in rs if not math.isnan(fnum(r[i]))]
        return max(v) if v else float("nan")
    return {"name": n, "model": model, "gems": ok[0][3].split("(")[1].rstrip(") ") if ok else "-", "reac": nreac,
            "lk1": lk.get("1", float("nan")), "lk100": lk.get("100", float("nan")), "cases": len(rows),
            "ok": len(ok), "np": len(ok) - len(poised), "dpH": mx(ok, 4), "dpe": mx(poised, 5), "dm": mx(ok, 6),
            "dg": mx(ok, 7), "ma": mx(ok, 8), "dsi": mx(ok, 9)}


def table(out, names=None):
    L = ["| Database | PHREEQC model -> GEMS | reactions | dlog K 1 atm | dlog K 100 atm | converged cases | of which not poised | dpH | dpe (poised) | dlog m | dlog gamma | mass action | dSI |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for n in names or NAMES:
        s = summarize(out, n)
        if s is None:
            L.append("| %s | no report | | | | | | | | | | | |" % n)
        elif "unreadable" in s:
            L.append("| %s | — | — | IPhreeqc 3.7.3 cannot read the database: %s | | | | | | | | | |" % (n, s["unreadable"]))
        else:
            L.append("| %s | %s -> `%s` | %d | %.1e | %.1e | %d / %d | %d | %.4f | %.3f | %.4f | %.4f | %.0e | %.3f |" % (
                n, s["model"], s["gems"], s["reac"], s["lk1"], s["lk100"], s["ok"], s["cases"], s["np"], s["dpH"],
                s["dpe"], s["dm"], s["dg"], s["ma"], s["dsi"]))
    return "\n".join(L)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(USAGE)
    text = table(sys.argv[1], sys.argv[2:] or None) + "\n"
    sys.stdout.buffer.write(text.encode(sys.stdout.encoding or "utf-8", "replace"))
