import glob
import os


class PhreeqcError(RuntimeError):
    pass


def _phreeqpy():
    import phreeqpy.iphreeqc.phreeqc_dll as dll
    here = os.path.dirname(dll.__file__)
    libs = sorted(glob.glob(os.path.join(here, "phreeqc3", "*IPhreeqc*.*"))) + \
        sorted(glob.glob(os.path.join(here, "*IPhreeqc*.*"))) + sorted(glob.glob(os.path.join(here, "*iphreeqc*.*")))
    libs = [x for x in libs if x.lower().endswith((".dll", ".so", ".dylib"))]
    if not libs:
        raise ImportError("no IPhreeqc library in %s" % here)
    return lambda: dll.IPhreeqc(libs[0])


def _phreeqpython():
    import phreeqpython
    from phreeqpython import viphreeqc
    d = os.path.join(os.path.dirname(phreeqpython.__file__), "lib")
    libs = [x for x in glob.glob(os.path.join(d, "*")) if x.lower().endswith((".dll", ".so", ".dylib"))]
    return lambda: viphreeqc.VIPhreeqc(libs[0])


def _factory():
    errs = []
    for f in (_phreeqpy, _phreeqpython):
        try:
            return f()
        except Exception as e:         # noqa: BLE001
            errs.append("%s: %s" % (f.__name__, e))
    raise PhreeqcError("no IPhreeqc available (pip install phreeqpy): " + "; ".join(errs))


class Phreeqc:
    _make = None

    def __init__(self, dat):
        if Phreeqc._make is None:
            Phreeqc._make = _factory()
        self.ip = Phreeqc._make()
        self.dat = dat
        try:
            self.ip.load_database(dat)
        except Exception as e:        # noqa: BLE001
            raise PhreeqcError("PHREEQC cannot load %s: %s" % (dat, e))
        err = self._err()
        if err.strip():
            raise PhreeqcError("PHREEQC cannot load %s: %s" % (dat, err[:500]))

    def _err(self):
        try:
            return self.ip.get_error_string() or ""
        except Exception:              # noqa: BLE001
            return ""

    def run(self, text):
        try:
            self.ip.run_string(text)
        except Exception as e:        # noqa: BLE001
            raise PhreeqcError(str(e)[:1000] or self._err()[:1000])
        err = self._err()
        if err.strip():
            raise PhreeqcError(err[:1000])
        arr = self.ip.get_selected_output_array()
        if not arr or len(arr) < 2:
            return None
        return dict(zip(arr[0], arr[-1]))
