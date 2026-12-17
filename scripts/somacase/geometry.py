"""Geometry builder: shapes with materials -> one block mesh per region.

The geometry section of the case file describes the reactor as axis-aligned rectangles (2D planar or
axisymmetric r-z) or as a stack of layers (1D). Every rectangle carries a material

    plasma                  the discharge region (one region, region0, however many shapes)
    dielectric              its own region dielectric_N, with epsr and optionally sigma
    metal                   not meshed; its faces become a patch named after the shape
    em                      space that only the ICP field solve sees (air between window and coil)

Later shapes are painted over earlier ones, as in the material maps of HPEM-type codes. The builder
cuts the domain into a tensor grid at every shape edge, so that the region meshes conform at the
interfaces, grades the plasma cells toward every wall, and writes

    constant/polyMesh/blockMeshDict, constant/dielectric_N/polyMesh/blockMeshDict, constant/em/...
    Allmesh             blockMesh for every region plus the face zones of the plasma-dielectric pairs

Patch names: plasma-dielectric interfaces are dielectric_N (plasma side) and plasma_N (dielectric side),
the SOMAFOAM convention; faces on a metal shape take the shape's name; faces on the domain edge take
the name given under boundaries (left, right, bottom, top, or default); r = 0 is the axis.

Mesh controls
    cell: 5um                       largest cell, also per shape (shape key cell)
    wall: {first: 0.25um, growth: 1.1}   plasma cells graded from first at every wall up to cell
    cells: 60                       (per shape or layer) a fixed uniform count across the shape
    grid: {x: [...], y: [...]}      explicit grid lines, each {to: 1.5cm, cells: 5, grading: 1}
"""
import math
from . import units

SIDES = ("left", "right", "bottom", "top")


class GeometryError(ValueError):
    pass


class Shape:
    def __init__(self, name, material, rect, props):
        self.name, self.material, self.rect, self.props = name, material, rect, props

    def __repr__(self):
        return "Shape(%s, %s, %s)" % (self.name, self.material, self.rect)


def _material(d):
    """material: plasma | metal | em | dielectric, or {dielectric: {epsr: .., sigma: ..}}"""
    m = d.get("material")
    props = {k: d[k] for k in ("epsr", "sigma", "cell", "cells") if k in d}
    if isinstance(m, dict):
        (k, v), = m.items()
        props.update(v or {})
        m = k
    if m not in ("plasma", "dielectric", "metal", "em"):
        raise GeometryError("shape %r: material must be plasma, dielectric, metal or em, not %r" % (d.get("name"), m))
    if m == "dielectric" and "epsr" not in props:
        raise GeometryError("dielectric %r needs epsr" % d.get("name"))
    return m, props


def _rect(d):
    r = d.get("rect")
    if r is None and ("r" in d or "x" in d):
        a = d.get("r", d.get("x")); b = d.get("z", d.get("y"))
        r = list(a) + list(b)
    if r is None or len(r) != 4:
        raise GeometryError("shape %r needs rect: [x0, x1, y0, y1] (r0, r1, z0, z1 if axisymmetric)" % d.get("name"))
    x0, x1, y0, y1 = (units.length(v) for v in r)
    if not (x1 > x0 and y1 > y0):
        raise GeometryError("shape %r: rect must have x1 > x0 and y1 > y0" % d.get("name"))
    return (x0, x1, y0, y1)


def shapes_from(geo):
    kind = geo.get("type", "axisymmetric")
    if kind == "1D":
        out, y = [], 0.0
        depth = units.length(geo.get("depth", "1mm"))
        for i, L in enumerate(geo["layers"]):
            m, props = _material(L)
            t = units.length(L["thickness"])
            out.append(Shape(L.get("name", "layer%d" % (i + 1)), m, (0.0, depth, y, y + t), props))
            y += t
        o = geo.get("origin")
        base = next((s for s in out if (s.name == o if o else s.material == "plasma")), out[0]).rect[2]
        for s in out:
            s.rect = (s.rect[0], s.rect[1], s.rect[2] - base, s.rect[3] - base)
        return out
    out = []
    for i, d in enumerate(geo["shapes"]):
        m, props = _material(d)
        out.append(Shape(d.get("name", "shape%d" % (i + 1)), m, _rect(d), props))
    return out


# ----------------------------------------------------------------------------- grid

def segment(L, cell, first=None, growth=1.1, lo=False, hi=False, cells=None, grading=None):
    """Sub-blocks (length, cells, grading) of one grid interval. With wall grading at an end, the cells
    grow from first by growth until they reach cell; the rest is uniform (split in two halves when
    both ends are graded, so the two graded blocks stay symmetric)."""
    if cells:
        return [(L, int(cells), float(grading or 1))]
    if not first or not (lo or hi) or first >= cell:
        return [(L, max(1, math.ceil(L/cell - 1e-9)), 1.0)]
    g = float(growth)
    n = 1
    while first*g**(n - 1) < cell*(1 - 1e-12):
        n += 1
    ends = int(lo) + int(hi)
    ramp = lambda n: first*(g**n - 1)/(g - 1)
    while n > 1 and ends*ramp(n) > 0.9*L:
        n -= 1
    Lr = ramp(n)
    mid = L - ends*Lr
    parts = []
    if lo:
        parts.append((Lr, n, g**(n - 1)))
    if mid > 1e-9*L:
        if lo and hi:
            m = max(1, math.ceil(mid/2/cell - 1e-9))
            parts += [(mid/2, m, 1.0), (mid/2, m, 1.0)]
        else:
            parts.append((mid, max(1, math.ceil(mid/cell - 1e-9)), 1.0))
    if hi:
        parts.append((Lr, n, 1.0/g**(n - 1)))
    return parts


def _lines(shapes, axis):
    v = set()
    for s in shapes:
        v.update(s.rect[2*axis:2*axis + 2])
    v = sorted(v)
    out = [v[0]]
    for x in v[1:]:
        if x - out[-1] > 1e-12*max(1.0, abs(x)):
            out.append(x)
    return out


def _snap(x, lines):
    for i, l in enumerate(lines):
        if abs(x - l) <= 1e-12*max(1.0, abs(x)) + 1e-15:
            return i
    return None


class Geometry:
    """Built geometry: grid, block materials, regions and their block meshes."""

    def __init__(self, geo, with_em=False):
        self.kind = geo.get("type", "axisymmetric")
        if self.kind not in ("1D", "planar", "axisymmetric"):
            raise GeometryError("geometry type must be 1D, planar or axisymmetric")
        self.shapes = shapes_from(geo)
        self.cell = units.length(geo.get("cell", "1mm"))
        w = geo.get("wall") or {}
        self.first = units.length(w["first"]) if "first" in w else None
        self.growth = float(w.get("growth", 1.1))
        self.depth = units.length(geo.get("depth", "1mm"))
        self.wedge = float(geo.get("wedge", 5.0))
        self.bnames = {"default": "wall"}
        if self.kind == "1D":
            self.bnames.update({"bottom": "bottom", "top": "top"})
            ends = geo.get("ends") or {}
            if isinstance(ends, (list, tuple)):
                ends = dict(zip(("bottom", "top"), ends))
            self.bnames.update(ends)
        self.bnames.update(geo.get("boundaries") or {})
        # named parts of boundaries: {name: coil, shape: window, box: [x0, x1, y0, y1]} renames the faces of the
        # shape's region whose centre lies in the box (for example the part of the window top under the coil)
        self.labels = []
        for lb in geo.get("labels") or []:
            self.labels.append((lb["name"], lb.get("shape"), tuple(units.length(v) for v in lb["box"])))
        self.with_em = with_em or any(s.material == "em" for s in self.shapes)
        if self.with_em and self.kind != "axisymmetric":
            raise GeometryError("the ICP field region (em) needs an axisymmetric geometry")
        self._grid(geo.get("grid") or {})
        self._paint()
        self._regions()

    # material map ------------------------------------------------------------
    def _grid(self, grid):
        self.lines = []
        for ax, key in ((0, "x"), (1, "y")):
            lines = _lines(self.shapes, ax)
            spec = grid.get(key) or grid.get({0: "r", 1: "z"}[ax])
            if spec:
                pts = [lines[0]] + [units.length(g["to"]) for g in spec]
                for l in lines:
                    if _snap(l, pts) is None:
                        raise GeometryError("grid %s: the shape edge %g m is not one of the grid lines" % (key, l))
                self.lines.append((pts, spec))
            else:
                self.lines.append((lines, None))
        if self.kind == "1D":
            self.lines[0] = (self.lines[0][0], [{"to": self.lines[0][0][-1], "cells": 1}])

    def _paint(self):
        xs, ys = self.lines[0][0], self.lines[1][0]
        self.mat = [[None]*(len(ys) - 1) for _ in range(len(xs) - 1)]
        for i in range(len(xs) - 1):
            for j in range(len(ys) - 1):
                xc, yc = 0.5*(xs[i] + xs[i + 1]), 0.5*(ys[j] + ys[j + 1])
                for s in self.shapes:
                    x0, x1, y0, y1 = s.rect
                    if x0 < xc < x1 and y0 < yc < y1:
                        self.mat[i][j] = s
        if not any(s and s.material == "plasma" for col in self.mat for s in col):
            raise GeometryError("the geometry has no plasma shape")

    def region_of(self, s):
        if s is None or s.material == "metal":
            return None
        if s.material == "plasma":
            return "region0"
        if s.material == "dielectric":
            return self.dname[s.name]
        return "em"

    def _regions(self):
        # dielectric shapes that touch form one region (a layered barrier such as water on quartz), whose cells keep
        # the epsr and sigma of their own shape
        nx, ny = len(self.mat), len(self.mat[0])
        present = [s for s in self.shapes if s.material == "dielectric" and any(m is s for col in self.mat for m in col)]
        root = {s.name: s.name for s in present}

        def find(a):
            while root[a] != a:
                a = root[a]
            return a
        for i in range(nx):
            for j in range(ny):
                s = self.mat[i][j]
                for a, b in ((i + 1, j), (i, j + 1)):
                    n = self.mat[a][b] if a < nx and b < ny else None
                    if s and n and s is not n and s.material == n.material == "dielectric":
                        root[find(s.name)] = find(n.name)
        self.dname, rname = {}, {}
        for s in present:
            r = find(s.name)
            if r not in rname:
                rname[r] = "dielectric_%d" % (len(rname) + 1)
            self.dname[s.name] = rname[r]
        # sub-blocks of every grid interval

        def wall(i, j, di, dj):
            """True when block (i, j) is plasma and its neighbour across (di, dj) is not plasma
            (r = 0 of an axisymmetric geometry is not a wall)."""
            s = self.mat[i][j]
            if not s or s.material != "plasma":
                return False
            a, b = i + di, j + dj
            if a < 0 and self.kind == "axisymmetric" and self.lines[0][0][0] == 0:
                return False
            if self.kind == "1D" and di:
                return False
            if a < 0 or b < 0 or a >= nx or b >= ny:
                return True
            n = self.mat[a][b]
            return not (n and n.material == "plasma")

        self.sub = []
        for ax in (0, 1):
            pts, spec = self.lines[ax]
            subs = []
            for k in range(len(pts) - 1):
                L = pts[k + 1] - pts[k]
                if spec:
                    g = spec[k]
                    subs.append(segment(L, self.cell, cells=g["cells"], grading=g.get("grading", 1)))
                    continue
                cover = [self.mat[k][j] if ax == 0 else self.mat[j][k] for j in range(ny if ax == 0 else nx)]
                fixed = [s.props["cells"] for s in cover if s and "cells" in s.props]
                if fixed:
                    subs.append(segment(L, self.cell, cells=max(fixed)))
                    continue
                cell = min([units.length(s.props["cell"]) for s in cover if s and "cell" in s.props] + [self.cell])
                if ax == 0:
                    lo = any(wall(k, j, -1, 0) for j in range(ny)); hi = any(wall(k, j, 1, 0) for j in range(ny))
                else:
                    lo = any(wall(i, k, 0, -1) for i in range(nx)); hi = any(wall(i, k, 0, 1) for i in range(nx))
                subs.append(segment(L, cell, self.first, self.growth, lo, hi))
            self.sub.append(subs)
        # check the pairs that the solver cannot couple
        for i in range(nx):
            for j in range(ny):
                s = self.mat[i][j]
                for a, b in ((i + 1, j), (i, j + 1)):
                    if a >= nx or b >= ny:
                        continue
                    n = self.mat[a][b]
                    if not s or not n or s is n:
                        continue
                    pair = {s.material, n.material}
                    if pair == {"plasma", "em"}:
                        raise GeometryError("plasma shape %s touches the em space %s; put a dielectric or metal between"
                                            % (s.name if s.material == "plasma" else n.name, n.name if n.material == "em" else s.name))

    # block meshes --------------------------------------------------------------
    def _point(self, x, y, side):
        """Vertex of the (x, y) grid point on the near (side 0) or far (side 1) face of the third direction.
        Axisymmetric: x is r, y is z, and the wedge spans +-wedge/2 about the x-z plane, near face at -y."""
        if self.kind == "axisymmetric":
            a = math.radians(self.wedge/2)
            return (x*math.cos(a), (-1 if side == 0 else 1)*x*math.sin(a), y)
        return (x, y, 0.0 if side == 0 else self.depth)

    def _face_name(self, region, s, n, side):
        """Patch of a face of block material s (in region) toward neighbour n, or None if internal."""
        rn = self.region_of(n)
        if n is not None and rn == region:
            return None
        if region == "em":
            if n is None:
                return self.bnames.get(side, self.bnames["default"]) if side else "wall"
            return n.name if n.material == "metal" else "wall"
        if n is None:
            return self.bnames.get(side) or self.bnames["default"]
        if n.material == "metal":
            return n.name
        if s.material == "plasma" and n.material == "dielectric":
            return self.dname[n.name]
        if s.material == "dielectric" and n.material == "plasma":
            return "plasma_" + self.dname[s.name].split("_")[1]
        return n.name   # dielectric toward the em space

    def block_mesh(self, region):
        nx, ny = len(self.mat), len(self.mat[0])
        if region == "em":
            order = ([(i, j) for j in range(ny) for i in range(nx) if self.region_of(self.mat[i][j]) == "region0"] +
                     [(i, j) for j in range(ny) for i in range(nx)
                      if self.region_of(self.mat[i][j]) not in (None, "region0")])
            member = lambda s: s is not None and s.material != "metal"
        else:
            order = [(i, j) for j in range(ny) for i in range(nx) if self.region_of(self.mat[i][j]) == region]
            member = lambda s: self.region_of(s) == region
        V, idx, blocks, P = [], {}, [], {}
        xs, ys = self.lines[0][0], self.lines[1][0]

        def edges(ax, k):
            e = [(xs if ax == 0 else ys)[k]]
            for L, n, g in self.sub[ax][k]:
                e.append(e[-1] + L)
            e[-1] = (xs if ax == 0 else ys)[k + 1]
            return e

        def v(x, y, side):
            key = (round(x, 15), round(y, 15), side)
            if key not in idx:
                idx[key] = len(V)
                V.append(self._point(x, y, side))
            return idx[key]
        ncells = 0
        for (i, j) in order:
            s = self.mat[i][j]
            ex, ey = edges(0, i), edges(1, j)
            for b, (Ly, ny_, gy) in enumerate(self.sub[1][j]):
                for a, (Lx, nx_, gx) in enumerate(self.sub[0][i]):
                    x0, x1, y0, y1 = ex[a], ex[a + 1], ey[b], ey[b + 1]
                    if self.kind == "axisymmetric":
                        # makeCase.py orientation: (r, azimuth, z), azimuth from -wedge/2 to +wedge/2
                        h = [v(x0, y0, 0), v(x1, y0, 0), v(x1, y0, 1), v(x0, y0, 1),
                             v(x0, y1, 0), v(x1, y1, 0), v(x1, y1, 1), v(x0, y1, 1)]
                        blocks.append("hex (%s) (%d 1 %d) simpleGrading (%.9g 1 %.9g)" % (" ".join(map(str, h)), nx_, ny_, gx, gy))
                        P.setdefault("front", []).append((h[0], h[1], h[5], h[4]))
                        P.setdefault("back", []).append((h[3], h[7], h[6], h[2]))
                        F = {"left": (h[0], h[4], h[7], h[3]), "right": (h[1], h[2], h[6], h[5]),
                             "bottom": (h[0], h[3], h[2], h[1]), "top": (h[4], h[5], h[6], h[7])}
                    else:
                        h = [v(x0, y0, 0), v(x1, y0, 0), v(x1, y1, 0), v(x0, y1, 0),
                             v(x0, y0, 1), v(x1, y0, 1), v(x1, y1, 1), v(x0, y1, 1)]
                        blocks.append("hex (%s) (%d %d 1) simpleGrading (%.9g %.9g 1)" % (" ".join(map(str, h)), nx_, ny_, gx, gy))
                        third = "otherfaces" if self.kind == "1D" else "frontAndBack"
                        P.setdefault(third, []).append((h[0], h[3], h[2], h[1]))
                        P[third].append((h[4], h[5], h[6], h[7]))
                        F = {"left": (h[0], h[4], h[7], h[3]), "right": (h[1], h[2], h[6], h[5]),
                             "bottom": (h[0], h[1], h[5], h[4]), "top": (h[3], h[7], h[6], h[2])}
                    ncells += nx_*ny_
                    nb = {"left": (a == 0, i - 1, j, F["left"]),
                          "right": (a == len(self.sub[0][i]) - 1, i + 1, j, F["right"]),
                          "bottom": (b == 0, i, j - 1, F["bottom"]),
                          "top": (b == len(self.sub[1][j]) - 1, i, j + 1, F["top"])}
                    for side, (edge, p, q, face) in nb.items():
                        if not edge:
                            continue
                        inside = 0 <= p < nx and 0 <= q < ny
                        n = self.mat[p][q] if inside else None
                        if inside and member(n):
                            continue
                        if not inside and side == "left" and self.kind == "axisymmetric" and xs[0] == 0:
                            name = "axis"
                        elif self.kind == "1D" and side in ("left", "right"):
                            name = "otherfaces"
                        else:
                            name = self._face_name(region, s, n, None if inside else side)
                        if name and name not in ("axis", "otherfaces") and not isinstance(self._ptype(region, name), tuple):
                            xc = {"left": x0, "right": x1}.get(side, 0.5*(x0 + x1))
                            yc = {"bottom": y0, "top": y1}.get(side, 0.5*(y0 + y1))
                            for lname, lshape, (bx0, bx1, by0, by1) in self.labels:
                                if (lshape in (None, s.name)) and bx0 <= xc <= bx1 and by0 <= yc <= by1:
                                    name = lname
                        if name:
                            P.setdefault(name, []).append(face)
        return V, blocks, P, ncells

    def cell_shapes(self, region):
        """Shape of every cell of a region, in the cell order of its blockMesh."""
        nx, ny = len(self.mat), len(self.mat[0])
        out = []
        for (i, j) in [(i, j) for j in range(ny) for i in range(nx) if self.region_of(self.mat[i][j]) == region]:
            for (_, ny_, _) in self.sub[1][j]:
                for (_, nx_, _) in self.sub[0][i]:
                    out += [self.mat[i][j]]*(nx_*ny_)
        return out

    def region_shapes(self, region):
        """Dielectric shapes of a region; the first is the one that faces the plasma, when one does."""
        sh = [s for s in self.shapes if s.material == "dielectric" and self.dname.get(s.name) == region]
        nx, ny = len(self.mat), len(self.mat[0])

        def faces_plasma(s):
            for i in range(nx):
                for j in range(ny):
                    if self.mat[i][j] is s:
                        for a, b in ((i + 1, j), (i - 1, j), (i, j + 1), (i, j - 1)):
                            if 0 <= a < nx and 0 <= b < ny and self.mat[a][b] and self.mat[a][b].material == "plasma":
                                return True
            return False
        return sorted(sh, key=lambda s: not faces_plasma(s))

    def regions(self):
        r = ["region0"] + sorted(set(self.dname.values()), key=lambda n: int(n.split("_")[1]))
        return r + (["em"] if self.with_em else [])

    def patches(self, region):
        return {n: self._ptype(region, n) for n in self.block_mesh(region)[2]}

    def _ptype(self, region, n):
        if n in ("front", "back"):
            return "wedge"
        if n in ("axis", "otherfaces", "frontAndBack"):
            return "empty"
        if region == "region0" and n.startswith("dielectric_"):
            k = n.split("_")[1]
            return ("regionCouple", "dielectric_" + k, "plasma_" + k, "plasma_%s_Zone" % k, "on")
        if region.startswith("dielectric_") and n.startswith("plasma_"):
            k = n.split("_")[1]
            return ("regionCouple", "region0", "dielectric_" + k, "dielectric_%s_Zone" % k, "off")
        return "patch"

    def block_mesh_dict(self, region):
        V, blocks, P, ncells = self.block_mesh(region)
        loc = "constant/polyMesh" if region == "region0" else "constant/%s/polyMesh" % region
        f = lambda fl: "\n            ".join("(%d %d %d %d)" % t for t in fl)
        body = []
        for n, fl in P.items():
            t = self._ptype(region, n)
            if isinstance(t, tuple):
                typ = ("regionCouple;\n        shadowRegion    %s;\n        shadowPatch     %s;\n        zone            %s;\n"
                       "        attached        off;\n        master          %s;\n        isWall          on;\n"
                       "        bridgeOverlap   off" % t[1:])
            else:
                typ = t
            body.append("    %s\n    {\n        type            %s;\n        faces\n        (\n            %s\n        );\n    }"
                        % (n, typ, f(fl)))
        return (header("dictionary", "blockMeshDict", loc) +
                "// written by somacase from the geometry section of the case file; %d cells\n" % ncells +
                "convertToMeters 1;\n\nvertices\n(\n" + "\n".join("    (%.12g %.12g %.12g)" % p for p in V) +
                "\n);\n\nblocks\n(\n" + "\n".join("    " + b for b in blocks) + "\n);\n\nedges ();\n\nboundary\n(\n" +
                "\n".join(body) + "\n);\n\nmergePatchPairs ();\n")

    def allmesh(self):
        """Shell script that meshes every region and makes the face zones of the regionCouple pairs."""
        L = ["#!/bin/sh", "cd ${0%/*} || exit 1", "# written by somacase: mesh every region of the case",
             "set -e", "rm -rf constant/polyMesh/sets constant/*/polyMesh/sets"]
        for r in self.regions():
            if r != "region0":
                L.append("blockMesh -region %s > log.blockMesh.%s 2>&1" % (r, r))
        L.append("blockMesh > log.blockMesh 2>&1")
        for d in sorted(set(self.dname.values()), key=lambda n: int(n.split("_")[1])):
            k = d.split("_")[1]
            L.append("printf 'faceSet dielectric_%s_Zone new patchToFace plasma_%s\\nquit\\n' > %s.setSet" % (k, k, d))
            L.append("setSet -region %s -batch %s.setSet -noVTK > log.setSet.%s 2>&1" % (d, d, d))
            L.append("setsToZones -region %s -noFlipMap > log.setsToZones.%s 2>&1" % (d, d))
            L.append("printf 'faceSet plasma_%s_Zone new patchToFace dielectric_%s\\nquit\\n' > plasma_%s.setSet" % (k, k, k))
            L.append("setSet -batch plasma_%s.setSet -noVTK > log.setSet.plasma_%s 2>&1" % (k, k))
        if self.dname:
            L.append("setsToZones -noFlipMap > log.setsToZones 2>&1")
        L.append('touch "${PWD##*/}.foam"')
        return "\n".join(L) + "\n"

    def summary(self):
        out = []
        for r in self.regions():
            V, blocks, P, n = self.block_mesh(r)
            out.append("%-13s %7d cells  patches: %s" % (r, n, ", ".join(P)))
        for s, d in self.dname.items():
            out.append("%-13s is the dielectric %s" % (d, s))
        return "\n".join(out)

    def write(self, case):
        import os
        for r in self.regions():
            d = os.path.join(case, "constant", "polyMesh" if r == "region0" else os.path.join(r, "polyMesh"))
            os.makedirs(d, exist_ok=True)
            open(os.path.join(d, "blockMeshDict"), "w").write(self.block_mesh_dict(r))
        p = os.path.join(case, "Allmesh")
        open(p, "w").write(self.allmesh())
        os.chmod(p, 0o755)


def header(cls, obj, loc):
    return ("/*--------------------------------*- C++ -*----------------------------------*\\\n"
            "  written by somacase (SOMAFOAM scripts/somacase)\n"
            "\\*---------------------------------------------------------------------------*/\n"
            "FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n"
            "    location    \"%s\";\n    object      %s;\n}\n\n" % (cls, loc, obj))
