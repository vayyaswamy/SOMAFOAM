"""Read, edit and write OpenFOAM dictionaries.

A dictionary is a FoamDict: an ordered list of (keyword, value) entries where a value is a FoamDict
(sub-dictionary) or the raw text of the entry without its ';' (for example 'uniform 0', '(N2 O2)',
'Gauss linear'). Comments are dropped. Directives such as #include are kept as entries with the
keyword '#include' and no ';'. Files whose top level is a bare list (thermoProperties) are not
dictionaries and are not read with this module.
"""
import re

HEADER = ("/*--------------------------------*- C++ -*----------------------------------*\\\n"
          "  written by somacase from the case file; edit the case file, not this file\n"
          "\\*---------------------------------------------------------------------------*/\n")


class FoamDict:
    def __init__(self, entries=None):
        self.entries = list(entries or [])

    # access -----------------------------------------------------------------
    def _find(self, key):
        for i in range(len(self.entries) - 1, -1, -1):
            if self.entries[i][0] == key:
                return i
        return -1

    def __contains__(self, key):
        return self._find(key) >= 0

    def __getitem__(self, key):
        i = self._find(key)
        if i < 0:
            raise KeyError(key)
        return self.entries[i][1]

    def get(self, key, default=None):
        i = self._find(key)
        return self.entries[i][1] if i >= 0 else default

    def __setitem__(self, key, value):
        value = value if isinstance(value, FoamDict) else fmt(value)
        i = self._find(key)
        if i >= 0:
            self.entries[i][1] = value
        else:
            self.entries.append([key, value])

    def __delitem__(self, key):
        self.entries = [e for e in self.entries if e[0] != key]

    def keys(self):
        return [k for k, _ in self.entries]

    def items(self):
        return [(k, v) for k, v in self.entries]

    def sub(self, key):
        """Sub-dictionary, created if missing."""
        v = self.get(key)
        if not isinstance(v, FoamDict):
            v = FoamDict()
            self[key] = v
        return v

    def insert(self, index, key, value):
        del self[key]
        self.entries.insert(index, [key, value if isinstance(value, FoamDict) else fmt(value)])

    def set_path(self, path, value):
        """Set a/b/c = value; None deletes the entry; a mapping merges into a sub-dictionary."""
        keys = [k for k in path.split("/") if k]
        d = self
        for k in keys[:-1]:
            d = d.sub(k)
        k = keys[-1]
        if value is None:
            del d[k]
        elif isinstance(value, dict):
            s = d.sub(k)
            for kk, vv in value.items():
                s.set_path(str(kk), vv)
        else:
            d[k] = value

    def get_path(self, path, default=None):
        d = self
        for k in [k for k in path.split("/") if k]:
            if not isinstance(d, FoamDict) or k not in d:
                return default
            d = d[k]
        return d

    def copy(self):
        return FoamDict([[k, v.copy() if isinstance(v, FoamDict) else v] for k, v in self.entries])

    def to_python(self):
        return {k: (v.to_python() if isinstance(v, FoamDict) else v) for k, v in self.entries}

    # text ---------------------------------------------------------------------
    def text(self, indent=0):
        pad = "    "*indent
        out = []
        w = max([len(k) for k, v in self.entries if not isinstance(v, FoamDict)] + [0])
        w = min(max(w + 1, 16), 28)
        for k, v in self.entries:
            if isinstance(v, FoamDict):
                if not v.entries:
                    out.append("%s%s\n%s{\n%s}\n" % (pad, k, pad, pad))
                else:
                    out.append("%s%s\n%s{\n%s%s}\n" % (pad, k, pad, v.text(indent + 1), pad))
            elif k.startswith("#"):
                out.append("%s%s %s\n" % (pad, k, v))
            elif v == "":
                out.append("%s%s;\n" % (pad, k))
            else:
                out.append("%s%s %s;\n" % (pad, k.ljust(w - 1), v))
        return "".join(out)


def fmt(v):
    """Python value -> entry text: True/False -> on/off is NOT done (written as true/false),
    lists -> (a b c), nested lists -> ((a b) (c d)), numbers in %.10g."""
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        return "%.10g" % v
    if isinstance(v, (list, tuple)):
        return "(" + " ".join(fmt(x) for x in v) + ")"
    return str(v)


# ----------------------------------------------------------------------------- parsing

def _strip_comments(t):
    out, i, n = [], 0, len(t)
    while i < n:
        c = t[i]
        if c == '"':
            j = i + 1
            while j < n and t[j] != '"':
                j += 2 if t[j] == "\\" else 1
            out.append(t[i:j + 1]); i = j + 1
        elif t.startswith("//", i):
            j = t.find("\n", i); i = n if j < 0 else j
        elif t.startswith("/*", i):
            j = t.find("*/", i + 2); i = n if j < 0 else j + 2
        else:
            out.append(c); i += 1
    return "".join(out)


def parse(text):
    t = _strip_comments(text)
    d, i = _parse_entries(t, 0, top=True)
    return d


def _skip_ws(t, i):
    while i < len(t) and t[i].isspace():
        i += 1
    return i


def _keyword(t, i):
    if t[i] == '"':
        j = t.index('"', i + 1)
        return t[i:j + 1], j + 1
    if t[i] == "(":
        # a regular-expression keyword written as (a|b) is not valid without quotes; read it to the matching ')'
        depth, j = 0, i
        while j < len(t):
            depth += t[j] == "("; depth -= t[j] == ")"; j += 1
            if depth == 0:
                break
        return t[i:j], j
    j = i
    while j < len(t) and not t[j].isspace() and t[j] not in "{};":
        j += 1
    return t[i:j], j


def _parse_entries(t, i, top=False):
    d = FoamDict()
    while True:
        i = _skip_ws(t, i)
        if i >= len(t):
            if not top:
                raise ValueError("unbalanced '{'")
            return d, i
        if t[i] == "}":
            if top:
                raise ValueError("unbalanced '}' at %d" % i)
            return d, i + 1
        if t[i] == ";":
            i += 1
            continue
        k, i = _keyword(t, i)
        if k.startswith("#"):
            j = t.find("\n", i); j = len(t) if j < 0 else j
            d.entries.append([k, t[i:j].strip()]); i = j
            continue
        i = _skip_ws(t, i)
        if i < len(t) and t[i] == "{":
            sub, i = _parse_entries(t, i + 1)
            d.entries.append([k, sub])
            continue
        # raw value up to ';' at depth 0
        depth, j = 0, i
        while j < len(t):
            c = t[j]
            if c == '"':
                j = t.index('"', j + 1)
            elif c in "({":
                depth += 1
            elif c in ")}":
                if depth == 0:
                    break
                depth -= 1
            elif c == ";" and depth == 0:
                break
            j += 1
        val = re.sub(r"\s+", " ", t[i:j]).strip()
        d.entries.append([k, val])
        i = j + 1 if j < len(t) and t[j] == ";" else j


def read(path):
    return parse(open(path).read())


def write(path, d, cls="dictionary", obj=None, location=None, note=None):
    import os
    obj = obj or os.path.basename(path)
    if location is None:
        parts = os.path.normpath(path).split(os.sep)
        location = "/".join(parts[-3:-1]) if len(parts) >= 3 and parts[-3] in ("system", "constant", "0") else parts[-2]
    head = HEADER + ("// %s\n" % note if note else "")
    foam = FoamDict([["version", "2.0"], ["format", "ascii"], ["class", cls], ["location", '"%s"' % location],
                     ["object", obj]])
    body = FoamDict([e for e in d.entries if e[0] != "FoamFile"])
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w") as f:
        f.write(head + "FoamFile\n{\n" + foam.text(1) + "}\n\n" + body.text() +
                "\n// ************************************************************************* //\n")


def normalize(v):
    """Comparable form of a value: whitespace collapsed, numbers as floats."""
    if isinstance(v, FoamDict):
        return {k: normalize(x) for k, x in v.entries if k != "FoamFile"}
    toks = re.findall(r'"[^"]*"|[()\[\]]|[^\s()\[\]]+', v)
    out = []
    for tok in toks:
        try:
            out.append(float("%.9g" % float(tok)) if tok not in ("on", "off") else tok)
        except ValueError:
            out.append(tok)
    return tuple(out)


def diff(a, b, path=""):
    """List of differences between two parsed dictionaries."""
    out = []
    na, nb = (normalize(a), normalize(b))
    _diff(na, nb, path, out)
    return out


def _diff(a, b, path, out):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in a:
            if k not in b:
                out.append("%s/%s only in first" % (path, k))
            else:
                _diff(a[k], b[k], path + "/" + k, out)
        for k in b:
            if k not in a:
                out.append("%s/%s only in second" % (path, k))
    elif a != b:
        out.append("%s: %s != %s" % (path, " ".join(map(str, a)) if isinstance(a, tuple) else a,
                                     " ".join(map(str, b)) if isinstance(b, tuple) else b))
