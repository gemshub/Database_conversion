import collections
import glob
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from phreeqc2gems import convert          # noqa: E402

USAGE = 'usage: python scripts\\convert_all.py "C:\\path\\to\\databases" output'


def main():
    if len(sys.argv) < 3:
        sys.exit(USAGE)
    src, out = sys.argv[1], sys.argv[2]
    for f in sorted(glob.glob(os.path.join(src, "*.dat"))):
        n = os.path.splitext(os.path.basename(f))[0].replace(" ", "_")
        try:
            c = convert(f, os.path.join(out, n), name=n)
            why = collections.Counter(w.split(":")[0].split("(")[0].strip()[:38] for _, _, w in c.dropped)
            print("%-34s %-7s %s | %s" % (n[:34], c.activity_model, c.summary(), dict(why) or ""), flush=True)
        except Exception as e:                 # noqa: BLE001
            print("%-34s FAILED %s: %s" % (n[:34], type(e).__name__, str(e)[:150]), flush=True)


if __name__ == "__main__":
    main()
