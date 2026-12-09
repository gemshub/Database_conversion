import os
import sys
import time
import traceback

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from phreeqc2gems import convert, validate     # noqa: E402

USAGE = 'usage: python scripts\\validate_databases.py "C:\\path\\to\\databases" output [databases...]'

DEFAULT = ["phreeqc", "wateq4f", "minteq.v4", "llnl", "PHREEQC_ThermoddemV1.10_15Dec2020", "core10", "Kinec_v3",
           "gaucher", "PHREEQC_Davies_e-_ThermoChimie13a", "PHREEQC_eDH_e-_ThermoChimie13a",
           "PHREEQC_SIT_e-_ThermoChimie_v13a", "pitzer", "Amm"]


def main():
    if len(sys.argv) < 3:
        sys.exit(USAGE)
    src, out = sys.argv[1], sys.argv[2]
    names = sys.argv[3:] or DEFAULT
    for n in names:
        t = time.time()
        dat = os.path.join(src, n + ".dat")
        try:
            conv = convert(dat, os.path.join(out, n), name=n)
            validate(dat, os.path.join(out, n), dbjson=conv.files["json"], pressures_atm=(1.0, 100.0))
            print("%-40s done in %.0f s" % (n, time.time() - t), flush=True)
        except Exception:                     # noqa: BLE001
            print("%-40s FAILED" % n, flush=True)
            traceback.print_exc()
    from summary import table
    text = "# phreeqc2gems validation against PHREEQC\n\n" + table(out, names) + "\n"
    with open(os.path.join(out, "VALIDATION_RESULTS.md"), "w", encoding="utf-8") as f:
        f.write(text)
    sys.stdout.buffer.write(text.encode(sys.stdout.encoding or "utf-8", "replace"))


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    main()
