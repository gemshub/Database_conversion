import argparse
import os
import sys


def _floats(s):
    return [float(x) for x in s.split(",") if x.strip()]


def _range(s):
    if ":" in s:
        a, b, c = (float(x) for x in s.split(":"))
        n = int(round((b - a) / c))
        return [a + i * c for i in range(n + 1)]
    return _floats(s)


def _cases(s):
    return [tuple(float(x) for x in c.split(":")) for c in s.split(",") if c.strip()]


def main(argv=None):
    ap = argparse.ArgumentParser(prog="phreeqc2gems",
                                 description="Convert PHREEQC databases to ThermoFun / GEMS3K and validate them.")
    sub = ap.add_subparsers(dest="cmd", required=True)

    c = sub.add_parser("convert", help="PHREEQC .dat -> ThermoFun JSON (+ symbols, activity parameters, report)")
    c.add_argument("dat")
    c.add_argument("-o", "--outdir", required=True)
    c.add_argument("--name")
    c.add_argument("--gas-standard", choices=("atm", "bar"), default="atm",
                   help="atm: gas log K as PHREEQC (default); bar: 1 bar standard state (NEA/GEMS)")
    c.add_argument("--keep-unbalanced", action="store_true", help="keep reactions that do not balance")

    s = sub.add_parser("system", help="build a GEMS3K system from a converted database")
    s.add_argument("json")
    s.add_argument("-e", "--elements", nargs="+", required=True, help="PHREEQC element names or GEMS symbols")
    s.add_argument("-o", "--outdir", required=True)
    s.add_argument("--name", default="sys")
    s.add_argument("--solids", default="", help="'all' or comma-separated names")
    s.add_argument("--gases", default="", help="'all' or comma-separated names")
    s.add_argument("--T", type=float, default=25.0, help="temperature (C) of the DBR file")
    s.add_argument("--P", type=float, default=1.0, help="pressure (bar)")
    s.add_argument("--grid-T", help="T grid (C) for --format j, '0:100:5' or '10,25,40'")
    s.add_argument("--grid-P", help="P grid (bar) for --format j")
    s.add_argument("--format", choices=("j", "f"), default="j",
                   help="j: tabulated properties (GEMS3K without ThermoFun, e.g. pycte); f: ThermoFun at run time")
    s.add_argument("--aq-model", default="auto", choices=("auto", "D", "2", "3", "S"))

    v = sub.add_parser("validate", help="compare a conversion with PHREEQC (needs phreeqpy, thermofun, xgems)")
    v.add_argument("dat")
    v.add_argument("outdir")
    v.add_argument("--json")
    v.add_argument("--temps", default="0.01,25,50,75,100")
    v.add_argument("--pressures", default="1")
    v.add_argument("--cases", default="25:7:4,25:10:-6,60:8:0", help="T:pH:pe,...")
    v.add_argument("--group-size", type=int, default=8)
    v.add_argument("--max-groups", type=int)
    v.add_argument("--nacl", type=float, default=0.01)
    v.add_argument("--aq-model", default="auto", choices=("auto", "D", "2", "3", "S"))

    a = sub.add_parser("all", help="convert + validate")
    a.add_argument("dat")
    a.add_argument("-o", "--outdir", required=True)
    a.add_argument("--name")
    a.add_argument("--gas-standard", choices=("atm", "bar"), default="atm")
    a.add_argument("--max-groups", type=int)

    args = ap.parse_args(argv)
    if args.cmd in ("convert", "all"):
        from .thermofun_db import convert
        conv = convert(args.dat, args.outdir, name=args.name, gas_standard=args.gas_standard,
                       keep_unbalanced=getattr(args, "keep_unbalanced", False))
        print(conv.summary())
        print("PHREEQC activity model: %s" % conv.activity_model)
        for k, f in conv.files.items():
            print("  %-9s %s" % (k, f))
        if args.cmd == "all":
            from .validate import validate
            text = validate(args.dat, args.outdir, dbjson=conv.files["json"], max_groups=args.max_groups)
            print(text)
    elif args.cmd == "system":
        from .gems3k import make_system
        lst = lambda x: "all" if x == "all" else [y for y in x.split(",") if y]
        sm = make_system(args.json, args.elements, solids=lst(args.solids), gases=lst(args.gases),
                         outdir=args.outdir, name=args.name, T=args.T + 273.15, P=args.P * 1e5,
                         aq_model=args.aq_model, fmt=args.format,
                         grid_T=[t + 273.15 for t in _range(args.grid_T)] if args.grid_T else None,
                         grid_P=[p * 1e5 for p in _range(args.grid_P)] if args.grid_P else None)
        print(sm)
        print("  ICs: %s" % " ".join(sm.ics))
        print("  %d aqueous species, solids: %s, gases: %s" % (len(sm.aq), ",".join(sm.solids) or "-",
                                                             ",".join(sm.gases) or "-"))
        for n in sm.notes:
            print("  NOTE", n)
    elif args.cmd == "validate":
        from .validate import validate
        print(validate(args.dat, args.outdir, dbjson=args.json, temps_C=_floats(args.temps),
                       pressures_atm=_floats(args.pressures), cases=_cases(args.cases),
                       group_size=args.group_size, nacl=args.nacl, aq_model=args.aq_model,
                       max_groups=args.max_groups))
    return 0


if __name__ == "__main__":
    sys.exit(main())
