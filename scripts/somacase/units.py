"""Quantities with units in the case file: '150um', '13.56MHz', '3.3kV', '100mTorr', '1atm', '300K', '2 cycles'.

A bare number is taken in SI units. Every parser returns SI (m, s, Hz, V, W, Pa, K, F, Ohm, A).
"""
import re

PREFIX = {"": 1.0, "p": 1e-12, "n": 1e-9, "u": 1e-6, "µ": 1e-6, "m": 1e-3, "c": 1e-2, "k": 1e3, "M": 1e6, "G": 1e9}
PRESSURE = {"Pa": 1.0, "kPa": 1e3, "Torr": 133.322368, "mTorr": 0.133322368, "mbar": 100.0, "bar": 1e5,
            "atm": 101325.0, "psi": 6894.757}
BASE = {"length": "m", "time": "s", "frequency": "Hz", "voltage": "V", "power": "W", "capacitance": "F",
        "resistance": "Ohm", "current": "A", "inductance": "H", "conductivity": "S/m"}
_num = r"([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)"


def _split(v):
    if isinstance(v, (int, float)):
        return float(v), ""
    m = re.fullmatch(r"\s*%s\s*([^\s]*)\s*" % _num, str(v))
    if not m:
        raise ValueError("cannot read the quantity %r" % (v,))
    return float(m.group(1)), m.group(2)


def q(v, kind):
    """Value of v in SI units for the given kind (length, time, frequency, voltage, power, ...)."""
    x, u = _split(v)
    if u == "":
        return x
    if kind == "pressure":
        if u not in PRESSURE:
            raise ValueError("unknown pressure unit in %r (use %s)" % (v, ", ".join(PRESSURE)))
        return x*PRESSURE[u]
    if kind == "temperature":
        if u == "K":
            return x
        if u in ("C", "degC"):
            return x + 273.15
        if u == "eV":
            return x*11604.518
        raise ValueError("unknown temperature unit in %r" % (v,))
    if kind == "resistance":
        u = u.replace("ohm", "Ohm").replace("Ω", "Ohm")
    base = BASE[kind]
    if u.endswith(base) and u[:-len(base)] in PREFIX:
        return x*PREFIX[u[:-len(base)]]
    if kind == "length" and u == "mm":
        return x*1e-3
    raise ValueError("unknown %s unit in %r (expected ...%s)" % (kind, v, base))


def length(v): return q(v, "length")
def time(v): return q(v, "time")
def frequency(v): return q(v, "frequency")
def voltage(v): return q(v, "voltage")
def power(v): return q(v, "power")
def pressure(v): return q(v, "pressure")
def temperature(v): return q(v, "temperature")


def duration(v, period=None):
    """A time, or a number of RF cycles ('20 cycles', '20cycles') when the drive period is known."""
    if isinstance(v, str):
        m = re.fullmatch(r"\s*%s\s*(cycles?|periods?)\s*" % _num, v)
        if m:
            if period is None:
                raise ValueError("%r is given in cycles but the case has no drive frequency" % v)
            return float(m.group(1))*period
    return time(v)


def volume(v):
    """'1cm3', '2 mm3', '1L' or a number of m3."""
    x, u = _split(v)
    if u == "":
        return x
    if u in ("L", "l"):
        return x*1e-3
    if u.endswith("3"):
        return x*length("1" + u[:-1])**3
    raise ValueError("unknown volume unit in %r (use m3, cm3, mm3 or L)" % (v,))


def area(v):
    """'1cm2', '1 mm2' or a number of m2."""
    x, u = _split(v)
    if u == "":
        return x
    if u.endswith("2"):
        return x*length("1" + u[:-1])**2
    raise ValueError("unknown area unit in %r (use m2, cm2 or mm2)" % (v,))


def energy_density(v):
    """'213 J/m3', '0.2 J/L', '1 mJ/cm3' or a number of J/m3."""
    x, u = _split(v)
    if u == "":
        return x
    if "/" not in u:
        raise ValueError("energy density %r needs a unit such as J/m3, J/L or mJ/cm3" % (v,))
    e, vol = u.split("/", 1)
    if not e.endswith("J") or e[:-1] not in PREFIX:
        raise ValueError("unknown energy unit in %r" % (v,))
    return x*PREFIX[e[:-1]]/volume("1" + vol)
