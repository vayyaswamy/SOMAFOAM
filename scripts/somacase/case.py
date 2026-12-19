"""Write a complete SOMAFOAM case from a case file (case.yaml).

    from somacase import case
    case.setup("case.yaml")              # writes the case next to case.yaml
    case.setup(cfg_dict, out="runs/a")   # or from a dictionary

The case file is described in scripts/somacase/README.md. Every dictionary starts from a profile
(profiles/dbd for atmospheric-pressure discharges, profiles/lowPressure for CCP and ICP), the case
file then sets the mesh, gas, patches, drive, features, numerics and output, and the foam section
sets any remaining entry directly.
"""
import math, os, re, shutil, sys, json
from . import foamdict as fd, units, geometry as geom

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
EPS0 = 8.8541878128e-12
TORR = 101325.0/760
DIM = "[0 0 0 1 0 0 0]"     # SOMAFOAM fields are read with these dimensions
GEOMETRIC = ("empty", "wedge", "symmetryPlane", "symmetry", "cyclic", "processor")

# uptake at a liquid surface: reaction probability gamma, diffusion coefficient D [m2/s], molar mass [g/mol]
UPTAKE = {"NO2": (0.02, 1.6e-5, 46.0), "NO3": (0.013, 1.2e-5, 62.0), "N2O5": (0.0109, 0.9e-5, 108.0),
          "O3": (1e-3, 1.7e-5, 48.0), "HNO3": (0.1, 1.2e-5, 63.0), "H2O2": (0.1, 1.4e-5, 34.0),
          "OH": (0.1, 2.3e-5, 17.0), "NO": (1e-4, 2.3e-5, 30.0)}

# defaults of every profile; the case file overrides any of them
PROFILE = {
    "dbd": {"seec": {"metal": 0.05, "dielectric": 0.02}, "workFunction": {"metal": 4.6, "dielectric": 1.0},
            "Te0": 11605.0, "initial": {"electron": 1e10, "default": 1e4}, "phi0": 1.0,
            "currentControl": True, "photoionization": True, "plasmaPower": True, "average": ["N_N2C", "N_electron", "Te"]},
    "lowPressure": {"seec": {"metal": 0.05, "dielectric": 0.05}, "workFunction": {"metal": 5.0, "dielectric": 5.0},
                    "Te0": 10000.0, "initial": {"electron": 1e15, "default": 1e15}, "phi0": 0.0,
                    "currentControl": False, "photoionization": False, "plasmaPower": True, "average": []},
}


class CaseError(ValueError):
    pass


def load(path):
    import yaml
    with open(path) as f:
        cfg = yaml.safe_load(f) or {}
    cfg.setdefault("_file", os.path.abspath(path))
    return cfg


# ----------------------------------------------------------------------------- helpers

def _bf(entries):
    d = fd.FoamDict()
    for k, v in entries.items():
        d[k] = v
    return d


OVERRIDE = {}     # (region, field) -> {patch: dict}, from patches: <name>: bc: {field: {...}}


def _field(path, internal, bcs, cls="volScalarField", dims=DIM):
    reg = os.path.basename(os.path.dirname(path))
    for p, v in OVERRIDE.get(("region0" if reg == "0" else reg, os.path.basename(path)), {}).items():
        if p in bcs:
            b = fd.FoamDict()
            for k, x in v.items():
                b[k] = x
            bcs[p] = b
    d = fd.FoamDict()
    d["dimensions"] = dims
    d["internalField"] = internal if isinstance(internal, str) else "uniform %s" % fd.fmt(float(internal))
    b = fd.FoamDict()
    for p, v in bcs.items():
        b[p] = v
    d["boundaryField"] = b
    loc = os.path.relpath(os.path.dirname(path), os.path.dirname(os.path.dirname(path)))
    fd.write(path, d, cls=cls, obj=os.path.basename(path), location="0" if loc == "0" else "0/" + os.path.basename(os.path.dirname(path)))


def _f1(v):
    return "%.1f" % v if v == int(v) else "%.10g" % v


def _num(v):
    return "%.10g" % v


def _power(v, area):
    """Power in W; '1.5kW/m2' is a power per electrode area (W/m2) times the area of the 1D column."""
    if isinstance(v, str) and v.replace(" ", "").endswith("/m2"):
        return units.power(v.replace(" ", "")[:-3])*area
    return units.power(v)


def _list_patches_text(t):
    """Patch names and types of a polyMesh/boundary file or the boundary list of a blockMeshDict."""
    out = {}
    for m in re.finditer(r"\n\s*([A-Za-z_][\w.:-]*)\s*\{([^{}]*)\}", t):
        ty = re.search(r"\btype\s+(\w+)\s*;", m.group(2))
        if ty:
            out[m.group(1)] = ty.group(1)
    return out


# ----------------------------------------------------------------------------- the case

class Case:
    def __init__(self, cfg, out=None):
        self.cfg = cfg
        self.src = os.path.dirname(cfg.get("_file", os.path.join(os.getcwd(), "case.yaml")))
        self.out = os.path.abspath(out or self.src)
        g = cfg.get("gas") or {}
        self.p = units.pressure(g.get("pressure", "1atm"))
        self.Tg = units.temperature(g.get("temperature", "300K"))
        self.profile = cfg.get("profile") or ("dbd" if self.p > 1e4 else "lowPressure")
        if self.profile not in PROFILE:
            raise CaseError("profile must be one of %s" % ", ".join(PROFILE))
        self.P = PROFILE[self.profile]
        self.pdir = os.path.join(HERE, "profiles", self.profile)
        self.patches_cfg = cfg.get("patches") or {}
        self.info = []

    # files -------------------------------------------------------------------
    def c(self, *a):
        return os.path.join(self.out, *a)

    def dict_from_profile(self, rel, region=None):
        src = rel if region is None else rel.replace("system/", "system/dielectric/" if region.startswith("dielectric") else "system/%s/" % region)
        return fd.read(os.path.join(self.pdir, src))

    def write_dict(self, rel, d, region=None):
        path = self.c(rel if region is None else rel.replace("system/", "system/%s/" % region))
        fd.write(path, d, obj=os.path.basename(rel))
        return path

    # mesh --------------------------------------------------------------------
    def mesh(self):
        """Region meshes (geometry builder or the meshes given), patch names and types per region."""
        self.geo = None
        self.regions = {}          # region -> {patch: type}
        self.dshape = {}           # dielectric region -> {name, epsr, sigma}
        self.first_cell = None
        if str((self.cfg.get("geometry") or {}).get("type", "")).upper() == "0D":
            return self._mesh_0d(self.cfg["geometry"])
        if self.cfg.get("geometry"):
            g = geom.Geometry(self.cfg["geometry"], with_em=bool(self.cfg.get("icp")))
            g.write(self.out)
            self.geo = g
            self.first_cell = g.first
            for r in g.regions():
                self.regions[r] = {n: (t if isinstance(t, str) else "regionCouple") for n, t in g.patches(r).items()}
            for r in sorted(set(g.dname.values())):
                sh = g.region_shapes(r)
                ep = lambda x: float(x.props["epsr"])
                sg = lambda x: float(x.props.get("sigma", 0) or 0)
                d = {"name": sh[0].name, "names": [x.name for x in sh], "epsr": ep(sh[0]), "sigma": max(map(sg, sh))}
                if len(sh) > 1:
                    # a layered dielectric: epsr and sigma per cell, in blockMesh order
                    cs = g.cell_shapes(r)
                    d["cells"] = ([ep(x) for x in cs], [sg(x) for x in cs])
                    d["layers"] = ", ".join("%s (eps_r %g, sigma %g S/m)" % (x.name, ep(x), sg(x)) for x in sh)
                self.dshape[r] = d
            self.kind = g.kind
            self.depth = g.depth
            self.thick = {"region0": None}     # 1D: gap length, and sum of t/eps_r of each dielectric region
            if g.kind == "1D":
                for s in g.shapes:
                    if s.material == "dielectric":
                        r = g.dname[s.name]
                        self.thick[r] = self.thick.get(r, 0) + (s.rect[3] - s.rect[2])/float(s.props["epsr"])
                    elif s.material == "plasma":
                        self.thick["region0"] = (self.thick["region0"] or 0) + s.rect[3] - s.rect[2]
            return
        m = self.cfg.get("mesh")
        if not m:
            raise CaseError("the case file needs a geometry section or a mesh section")
        if isinstance(m, str):
            m = {"plasma": m}
        self.kind = m.get("type", "2D")
        self.depth = units.length(m.get("depth", "1mm"))
        self.thick = {}
        self.regions["region0"] = self._copy_mesh(m["plasma"], "region0")
        for i, (name, d) in enumerate((m.get("dielectrics") or {}).items()):
            r = "dielectric_%d" % (i + 1)
            self.dshape[r] = {"name": name, "epsr": float(d["epsr"]), "sigma": float(d.get("sigma", 0) or 0)}
            self.regions[r] = self._copy_mesh(d["mesh"], r)
        if m.get("em"):
            self.regions["em"] = self._copy_mesh(m["em"], "em")
        self.first_cell = units.length(m["firstCell"]) if m.get("firstCell") else None
        self._allmesh_user(m)

    def _mesh_0d(self, g):
        """One cell with empty faces; its volume is the gas volume of the power drive."""
        if g.get("volume") is not None:
            V = units.volume(g["volume"])
        else:
            V = units.length(g.get("gap", "1mm"))*units.area(g.get("area", "1mm2"))
        L = V**(1.0/3)
        bm = fd.parse("""convertToMeters %.10g;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1) );
blocks ( hex (0 1 2 3 4 5 6 7) (1 1 1) simpleGrading (1 1 1) );
edges ();
boundary ( walls { type empty; faces ( (0 4 7 3) (2 6 5 1) (1 5 4 0) (3 7 6 2) (0 3 2 1) (4 5 6 7) ); } );
mergePatchPairs ();""" % L)
        os.makedirs(self.c("constant", "polyMesh"), exist_ok=True)
        fd.write(self.c("constant", "polyMesh", "blockMeshDict"), bm, obj="blockMeshDict")
        with open(self.c("Allmesh"), "w") as f:
            f.write("#!/bin/sh\ncd ${0%/*} || exit 1\nblockMesh > log.blockMesh 2>&1 || { tail log.blockMesh; exit 1; }\n")
        os.chmod(self.c("Allmesh"), 0o755)
        self.regions = {"region0": {"walls": "empty"}}
        self.kind, self.depth, self.thick, self.volume = "0D", L, {}, V
        self.info.append("0D: one cell of %.4g m3" % V)

    # 0D drive ------------------------------------------------------------------------
    def fixed0d(self):
        """gas: fixed: {species: density [1/m3] | {table: [[t, n], ...]} | {file: two-column file}}: species held at
        a prescribed density in the coupled 0D step (zeroDDrive fixed); a number holds that density, a table is
        interpolated linearly in time.  Returns {name: (initial density, [(t, n), ...] or None)}."""
        if getattr(self, "_fixed", None) is not None:
            return self._fixed
        out = {}
        for s, v in ((self.cfg.get("gas") or {}).get("fixed") or {}).items():
            if isinstance(v, dict):
                if v.get("file"):
                    rows = [l.split() for l in open(os.path.join(self.src, v["file"])) if l.strip() and not l.lstrip().startswith("#")]
                    tab = [(units.time(r[0]), float(r[1])) for r in rows]
                elif v.get("table"):
                    tab = [(units.time(t), float(n)) for t, n in v["table"]]
                else:
                    raise CaseError("gas: fixed: %s needs a density, a table or a file" % s)
                if any(b[0] < a[0] for a, b in zip(tab, tab[1:])):
                    raise CaseError("gas: fixed: %s: the times of the table must increase" % s)
                out[s] = (tab[0][1], tab)
            else:
                out[s] = (float(v), None)
        if out and self.kind != "0D":
            raise CaseError("gas: fixed is for 0D cases only")
        self._fixed = out
        return out

    def drive0d(self):
        """zeroDDrive of a 0D case and its stepWindows, from the drive: section.
        pulses: {frequency, energy (per gas volume), width, shape triangle|square}  -> power table of one period
        power: constant W/m3, or {table: [[t, W/m3], ...], period}                  -> power
        reducedField: Td, or {table: [[t, Td], ...], period}                         -> reducedField
        electronTemperature: K, or {table, period}                                   -> electronTemperature"""
        d = self.cfg.get("drive") or {}
        V = self.volume
        zd = fd.FoamDict()
        win, T, dton = None, None, None
        if d.get("pulses"):
            pu = d["pulses"]
            f = units.frequency(pu["frequency"]); T = 1/f
            E = units.energy_density(pu["energy"]); w = units.time(pu.get("width", "10ns"))
            ts = w                                  # the pulse starts one width after the period begins
            if pu.get("shape", "triangle") == "triangle":
                Pk = 2*E*V/w
                tab = [(0, 0), (ts, 0), (ts + w/2, Pk), (ts + w, 0), (T, 0)]
            else:
                Pk = E*V/w
                tab = [(0, 0), (ts, 0), (ts*(1 + 1e-6), Pk), (ts + w, Pk), ((ts + w)*(1 + 1e-6), 0), (T, 0)]
            mode = "power"
            dton = w/20
            win = (ts - w/10, ts + w + units.time(pu.get("afterglow", "10ns")))
            self.info.append("0D drive: %s pulses of %g J/m3 (%.4g J in %.4g m3), width %g s, %g Hz; mean %.4g W/cm3"
                             % (pu.get("shape", "triangle"), E, E*V, V, w, f, E*f*1e-6))
        else:
            mode = next((k for k in ("power", "reducedField", "electronTemperature") if d.get(k) is not None), None)
            if not mode:
                raise CaseError("a 0D case needs drive: pulses, power, reducedField or electronTemperature")
            v = d[mode]
            conv = {"power": lambda x: float(x)*V, "reducedField": float, "electronTemperature": units.temperature}[mode]
            if isinstance(v, dict):
                tab = [(units.time(t), conv(y)) for t, y in v["table"]]
                if v.get("period"):
                    T = units.time(v["period"])
            else:
                tab = [(0, conv(v))]
        zd["mode"] = mode
        if mode == "power":
            zd["volume"] = "%.10g" % V
            zd["maxReducedField"] = "%g" % float(d.get("maxReducedField", 400))
        zd["coupled"] = "yes" if d.get("coupled", True) else "no"
        zd["relTol"] = "%g" % float(d.get("relTol", 1e-3))
        if d.get("jacobian") is not None:
            if d["jacobian"] not in ("analytic", "numeric"):
                raise CaseError("drive: jacobian must be analytic or numeric")
            zd["jacobian"] = d["jacobian"]
        if d.get("jacobianCheck") is not None:
            zd["jacobianCheck"] = "%d" % int(d["jacobianCheck"])
        if T:
            zd["period"] = "%.10g" % T
        zd["table"] = "( %s )" % " ".join("(%.10g %.8g)" % x for x in tab)
        fx = self.fixed0d()
        if fx:
            if not d.get("coupled", True):
                raise CaseError("gas: fixed needs the coupled 0D step (drive: coupled true)")
            fz = fd.FoamDict()
            for s, (n0, tb) in fx.items():
                fz[s] = "( %s )" % " ".join("(%.10g %.8g)" % x for x in tb) if tb else "()"
            zd["fixed"] = fz
            self.info.append("0D fixed densities: %s" % ", ".join(
                "%s %s" % (s, "table of %d rows" % len(tb) if tb else "%.4g m-3" % n0) for s, (n0, tb) in fx.items()))
        self.period0d, self.window0d, self.dton0d = T, win, dton
        return zd

    def _copy_mesh(self, src, region):
        src = os.path.join(self.src, src)
        dst = self.c("constant", "polyMesh" if region == "region0" else region + "/polyMesh")
        if os.path.isdir(dst):
            shutil.rmtree(dst)
        os.makedirs(dst)
        if os.path.isdir(src):
            pm = os.path.join(src, "polyMesh") if os.path.isdir(os.path.join(src, "polyMesh")) else src
            for f in os.listdir(pm):
                if os.path.isfile(os.path.join(pm, f)):
                    shutil.copy2(os.path.join(pm, f), dst)
            t = open(os.path.join(dst, "boundary")).read() if os.path.exists(os.path.join(dst, "boundary")) else \
                open(os.path.join(dst, "blockMeshDict")).read()
        elif src.endswith(".msh") or src.endswith(".msh.gz"):
            shutil.copy2(src, self.c(os.path.basename(src)))
            self.msh = getattr(self, "msh", {}); self.msh[region] = os.path.basename(src)
            t = self._msh_names(src)
        else:
            shutil.copy2(src, os.path.join(dst, "blockMeshDict"))
            t = open(src).read()
        if isinstance(t, dict):
            return t
        if "boundary" in t and "blocks" in t:
            t = t[t.index("boundary"):]
        return _list_patches_text(t)

    def _msh_names(self, src):
        import gzip
        op = gzip.open if src.endswith(".gz") else open
        t = op(src, "rt").read()
        m = re.search(r"\$PhysicalNames\s*\n\s*\d+\s*\n(.*?)\$EndPhysicalNames", t, re.S)
        out = {}
        dims = []
        for line in (m.group(1).strip().splitlines() if m else []):
            dd, tag, name = line.split(None, 2)
            dims.append((int(dd), name.strip('"')))
        top = max([d for d, _ in dims] + [0])
        for d, n in dims:
            if d == top - 1:
                out[n] = "patch"
        return out

    def _allmesh_user(self, m):
        L = ["#!/bin/sh", "cd ${0%/*} || exit 1", "# written by somacase: mesh every region of the case", "set -e"]
        for r in self.regions:
            msh = getattr(self, "msh", {}).get(r)
            reg = "" if r == "region0" else " -region %s" % r
            if msh:
                if msh.endswith(".gz"):
                    L.append("gunzip -c %s > %s" % (msh, msh[:-3]))
                    msh = msh[:-3]
                L.append("gmshToFoam%s %s > log.gmshToFoam%s 2>&1" % (reg, msh, "." + r if reg else ""))
            elif os.path.exists(self.c("constant", "polyMesh" if r == "region0" else r + "/polyMesh", "blockMeshDict")) and \
                    not os.path.exists(self.c("constant", "polyMesh" if r == "region0" else r + "/polyMesh", "points")):
                L.append("blockMesh%s > log.blockMesh%s 2>&1" % (reg, "." + r if reg else ""))
        L.append("python3 -s fixMesh.py > log.fixMesh 2>&1")
        for r in sorted(self.dshape):
            k = r.split("_")[1]
            L += ["printf 'faceSet dielectric_%s_Zone new patchToFace plasma_%s\\nquit\\n' > %s.setSet" % (k, k, r),
                  "setSet -region %s -batch %s.setSet -noVTK > log.setSet.%s 2>&1" % (r, r, r),
                  "setsToZones -region %s -noFlipMap > log.setsToZones.%s 2>&1" % (r, r),
                  "printf 'faceSet plasma_%s_Zone new patchToFace dielectric_%s\\nquit\\n' > plasma_%s.setSet" % (k, k, k),
                  "setSet -batch plasma_%s.setSet -noVTK > log.setSet.plasma_%s 2>&1" % (k, k)]
        if self.dshape:
            L.append("setsToZones -noFlipMap > log.setsToZones 2>&1")
        L.append('touch "${PWD##*/}.foam"')
        open(self.c("Allmesh"), "w").write("\n".join(L) + "\n")
        os.chmod(self.c("Allmesh"), 0o755)
        # patch renames and types applied by fix-mesh after the conversion
        ren = {}
        for i, (name, d) in enumerate((m.get("dielectrics") or {}).items()):
            k = i + 1
            if d.get("interface"):
                pl, di = d["interface"]
                ren.setdefault("region0", {})[pl] = "dielectric_%d" % k
                ren.setdefault("dielectric_%d" % k, {})[di] = "plasma_%d" % k
        types = m.get("patchTypes") or {}
        json.dump({"rename": ren, "types": types}, open(self.c("constant", "somacaseMesh.json"), "w"), indent=1)
        import inspect
        src = "\n".join(["# written by somacase: names and types of the converted patches (constant/somacaseMesh.json)",
                         "import json, os, re", "", inspect.getsource(_list_patches_text), inspect.getsource(fix_mesh),
                         "fix_mesh(os.path.dirname(os.path.abspath(__file__)))", ""])
        open(self.c("fixMesh.py"), "w").write(src)
        for r, mp in ren.items():
            for a, b in mp.items():
                if a in self.regions[r]:
                    self.regions[r][b] = self.regions[r].pop(a)
        for r in self.regions:
            for n, t in types.items():
                if n in self.regions[r]:
                    self.regions[r][n] = t
            for n in list(self.regions[r]):
                if n.startswith("dielectric_") and r == "region0" or n.startswith("plasma_") and r.startswith("dielectric"):
                    self.regions[r][n] = "regionCouple"

    # chemistry ------------------------------------------------------------------
    def chemistry(self):
        sys.path.insert(0, os.path.join(ROOT, "scripts"))
        from plasmachem import db, somafoam as pcs
        g = self.cfg.get("gas") or {}
        name = g.get("chemistry")
        if not name:
            raise CaseError("gas: chemistry is required (a set of chemistry/sets, see python3 -m plasmachem list)")
        cs = db.load(name, g.get("variant"), tuple(g.get("options") or ()))
        self.cs = cs
        init = dict(self.P["initial"], **{k: float(v) for k, v in (g.get("initial") or {}).items()})
        # evolving feed gases: solved species, explicit in every reaction (not folded into the rates), so that
        # what the chemistry makes from them is taken out of them; at least one background gas stays fixed
        ev = list(g.get("evolving") or [])
        if ev:
            bad = [x for x in ev if x not in cs.background]
            if bad:
                raise CaseError("gas: evolving %s: not background gases of %s (%s)" % (", ".join(bad), name, ", ".join(cs.background)))
            keep = [x for x in cs.background if x not in ev]
            if not keep:
                raise CaseError("gas: evolving must leave one background gas fixed (the closure gas), e.g. N2")
            nosd = [x for x in ev if not cs.species[x].D]
            if nosd:
                raise CaseError("gas: evolving %s: no diffusion coefficient in species.csv" % ", ".join(nosd))
            fr = cs.fractions(g.get("composition"))
            if not any(fr.get(x, 0) > 0 for x in keep):
                raise CaseError("gas: evolving leaves only background gases of zero fraction (%s) as the closure gas; "
                                "keep a gas of the mixture fixed" % ", ".join(keep))
            N = self.p/(1.380649e-23*self.Tg)
            for x in ev:
                init.setdefault(x, fr.get(x, 0.0)*N)
            cs.background = keep
            self.info.append("evolving feed gases %s (solved, start at %s m-3); fixed background %s"
                             % (", ".join(ev), ", ".join("%.4g" % init[x] for x in ev), ", ".join(keep)))
        self.liquid_species = []
        lq = self.cfg.get("liquid")
        if lq:
            from . import liquid as lqm
            gm = self.cfg.get("geometry") or {}
            if self.kind != "0D" or gm.get("gap") is None:
                raise CaseError("liquid: is for 0D cases with geometry: gap and area")
            try:
                self.liquid_species, li = lqm.add(cs, lq, units.length(gm["gap"]), units.length(lq.get("depth", "1mm")),
                                                  init, self.p/(1.380649e-23*self.Tg), cs.fractions(g.get("composition")))
            except ValueError as e:
                raise CaseError(str(e))
            self.info += li
        fx = self.fixed0d()
        for s, (n0, tb) in fx.items():
            if s not in cs.species or s in cs.background or s == "electron":
                raise CaseError("gas: fixed: %s is not a solved species of %s" % (s, name))
            init[s] = n0
        self.n_e0 = float(init.pop("electron"))
        default = float(init.pop("default"))
        os.makedirs(self.c("0"), exist_ok=True)
        # template fields of each charge class for plasmachem; rewritten with the full conditions below
        for s in cs.ordered():
            if s.name in ("electron",):
                continue
            _field(self.c("0", s.name), float(init.get(s.name, default)), {"dummy": _bf({"type": "zeroGradient"})})
        species, reactions = pcs.write(self.out, cs, p=self.p, Tg=self.Tg, fractions=g.get("composition"),
                                       init=init, init_default=default, remove_old=False)
        for s in cs.ordered():
            if s.name not in species and os.path.exists(self.c("0", s.name)):
                os.remove(self.c("0", s.name))
        self.species = species
        self.charge = {s: cs.species[s].charge for s in species}
        self.background = list(cs.background)
        self.info.append("chemistry %s%s: %d species, %d reactions" % (
            cs.name, "/" + cs.variant if cs.variant and cs.variant != "default" else "", len(species), len(reactions)))

    # patches and roles -------------------------------------------------------------
    def spec(self, region, patch):
        """Case-file entry of a patch: by its mesh name, or for an interface by the dielectric's name."""
        if region == "region0" and patch.startswith("dielectric_") and patch in self.dshape:
            d = self.dshape[patch]
            return (next((self.patches_cfg[n] for n in d.get("names", [d["name"]]) if self.patches_cfg.get(n)), None)
                    or self.patches_cfg.get(patch) or {})
        if region.startswith("dielectric_") and patch.startswith("plasma_"):
            return {}
        return self.patches_cfg.get(patch) or {}

    def role(self, region, patch, ptype):
        if ptype in GEOMETRIC:
            return ptype
        if ptype == "regionCouple" or (region == "region0" and patch in self.dshape):
            return "interface"
        s = self.spec(region, patch)
        em_names = {x.name for x in self.geo.shapes if x.material == "em"} if self.geo else set()
        r = s.get("role") or ("electrode" if s.get("drive") else "insulator" if patch in em_names else "ground")
        if r not in ("electrode", "ground", "wall", "symmetry", "insulator", "open"):
            raise CaseError("patch %s: role must be electrode, ground, wall, symmetry, insulator or open" % patch)
        return "ground" if r == "wall" else r

    def emission(self, region, patch, role):
        s = self.spec(region, patch).get("emission") or {}
        kind = "dielectric" if role == "interface" else "metal"
        return {"seec": float(s.get("seec", self.P["seec"][kind])),
                "workFunction": float(s.get("workFunction", self.P["workFunction"][kind])),
                "fieldEmission": bool(s.get("fieldEmission", False)),
                "fieldEnhancement": float(s.get("fieldEnhancement", 1.0)),
                "Tse": float(s.get("Tse", 1000.0)),
                "ionSeec": float(s.get("ionSeec", s.get("seec", self.P["seec"][kind])))}

    def seed_ion(self):
        d = self.cfg.get("drive") or {}
        return d.get("seedIon") or next((x for x in ("O2p", "N2p", "O2p1", "N2p1") if x in self.species),
                                        next((x for x in self.species if self.charge.get(x, 0) > 0), None))

    def plasma_patches(self):
        return self.regions["region0"]

    # fields -------------------------------------------------------------------------
    def fields(self):
        pp = self.plasma_patches()
        geo_bc = lambda t: _bf({"type": t})
        def bcs(fn):
            out = {}
            for n, t in pp.items():
                role = self.role("region0", n, t)
                out[n] = geo_bc(role) if role in GEOMETRIC else fn(n, role)
            return out
        # species
        upt = self._uptake_all()
        for s in self.species:
            path = self.c("0", s)
            q = -1 if s == "electron" else self.charge.get(s, 0)
            internal = self.n_e0 if s == "electron" else self._internal(path)
            if self.kind == "0D" and s == self.seed_ion():
                cur = float(str(internal).split()[-1])
                internal = max(cur, self.n_e0)                 # a neutral seed plasma
            def fn(n, role, s=s, q=q):
                e = self.emission("region0", n, role)
                if role in ("symmetry", "insulator") or (role == "open" and q == 0):
                    return _bf({"type": "zeroGradient"})
                if s == "electron":
                    return _bf({"type": "driftDiffusionElectronDensity", "seec": _num(e["seec"]), "Edepend": "true",
                                "field_emission": "true" if e["fieldEmission"] else "false",
                                "field_enhancement_factor": _f1(e["fieldEnhancement"]), "work_function": _f1(e["workFunction"])})
                if q > 0 and (self.spec("region0", n).get("ionWall") == "zeroGradient"):
                    return _bf({"type": "zeroGradient", "seec": "0.0"})
                if q > 0:
                    return _bf({"type": "driftDiffusionPositiveIonDensity", "seec": _num(e["ionSeec"])})
                if q < 0:
                    return _bf({"type": "driftDiffusionNegativeIonDensity", "value": "uniform 0"})
                if s in self.background:
                    return _bf({"type": "zeroGradient"})
                u = upt.get((n, s))
                if u:
                    return u
                return _bf({"type": "zeroGradient"})
            _field(path, internal, bcs(fn))
        # Te
        def te(n, role):
            if role in ("symmetry", "insulator", "open"):
                return _bf({"type": "zeroGradient"})
            e = self.emission("region0", n, role)
            return _bf({"type": "electronTemperature", "seec": _num(e["seec"]), "Tse": "%.1f" % e["Tse"], "Edepend": "true",
                        "TFN": "1000.0", "field_emission": "true" if e["fieldEmission"] else "false",
                        "field_enhancement_factor": _f1(e["fieldEnhancement"]), "work_function": _f1(e["workFunction"])})
        Te0 = units.temperature((self.cfg.get("gas") or {}).get("electronTemperature", self.P["Te0"]))
        _field(self.c("0", "Te"), Te0, bcs(te))
        zg = lambda n, role: _bf({"type": "zeroGradient"})
        _field(self.c("0", "T"), self.Tg, bcs(zg))
        _field(self.c("0", "Tion"), self.Tg, bcs(zg))
        _field(self.c("0", "p"), self.p, bcs(zg))
        # permittivity
        def eps(n, role):
            if role == "interface":
                return _bf({"type": "plasmaDielectricEpsilon", "remoteField": "epsilon", "value": "uniform 8.854e-12"})
            return _bf({"type": "zeroGradient"})
        if self.dshape:
            _field(self.c("0", "epsilon"), "uniform 8.854e-12", bcs(eps))
        # potential
        phi0 = self.P["phi0"]
        def phi(n, role, region="region0"):
            if role == "interface":
                return _bf({"type": "coupledPotential", "surfaceCharge": "on" if region == "region0" else "off",
                            "remoteField": "Phi", "value": "uniform %g" % phi0})
            if role in ("symmetry", "insulator", "open"):
                return _bf({"type": "zeroGradient"})
            return self.drive_bc(region, n, role)
        _field(self.c("0", "Phi"), "uniform %g" % phi0, bcs(phi))
        # dielectric regions
        for r, d in self.dshape.items():
            pt = self.regions[r]
            out_phi, out_eps = {}, {}
            epsv = "%.5g" % (d["epsr"]*EPS0)
            for n, t in pt.items():
                role = self.role(r, n, t)
                if role in GEOMETRIC:
                    out_phi[n] = out_eps[n] = geo_bc(role)
                    continue
                if role == "interface":
                    out_phi[n] = _bf({"type": "coupledPotential", "surfaceCharge": "off", "value": "uniform %g" % phi0,
                                      "remoteField": "Phi"})
                    out_eps[n] = _bf({"type": "plasmaDielectricEpsilonSlave", "remoteField": "epsilon", "value": "uniform " + epsv})
                    continue
                out_eps[n] = _bf({"type": "zeroGradient"})
                out_phi[n] = phi(n, role, r)
            _field(self.c("0", r, "Phi"), "uniform %g" % phi0, out_phi)
            cells = d.get("cells")
            nonu = lambda v: "nonuniform List<scalar> %d\n(\n%s\n)" % (len(v), "\n".join("%.6g" % x for x in v))
            _field(self.c("0", r, "epsilon"), nonu([e*EPS0 for e in cells[0]]) if cells else "uniform " + epsv, out_eps)
            if cells:
                self.info.append("layered dielectric %s: %s; epsilon and sigma per cell" % (r, d["layers"]))
            if d["sigma"]:
                sg = {n: (geo_bc(t) if t in GEOMETRIC else _bf({"type": "calculated", "value": "uniform %g" % d["sigma"]}))
                      for n, t in pt.items()}
                _field(self.c("0", r, "sigma"), nonu(cells[1]) if cells else "uniform %g" % d["sigma"], sg,
                       dims="[0 0 0 0 0 0 0]")
                if not cells:
                    self.info.append("lossy dielectric %s: sigma %g S/m (relaxation time %.3g s)"
                                     % (d["name"], d["sigma"], d["epsr"]*EPS0/d["sigma"]))
        # ICP field region
        if "em" in self.regions:
            for n_ in ("AR", "AI"):
                b = {n: (geo_bc(t) if t in GEOMETRIC else _bf({"type": "fixedValue", "value": "uniform 0"}))
                     for n, t in self.regions["em"].items()}
                _field(self.c("0", "em", n_), 0.0, b)

    def _internal(self, path):
        if os.path.exists(path):
            m = re.search(r"internalField\s+([^;]+);", open(path).read())
            if m:
                return m.group(1).strip()
        return 0.0

    def _uptake_all(self):
        out = {}
        for name, s in self.patches_cfg.items():
            u = (s or {}).get("uptake")
            if not u:
                continue
            patch = next((r for r, d in self.dshape.items() if name in d.get("names", [d["name"]])), name)
            sp = list(UPTAKE)[:4] if u == "default" else (list(u) if not isinstance(u, dict) else list(u))
            if self.first_cell is None:
                raise CaseError("uptake at %s needs the first wall cell (geometry wall.first or mesh firstCell)" % name)
            delta = self.first_cell/2
            kB, amu = 1.380649e-23, 1.66054e-27
            done = []
            for x in sp:
                if x not in self.species:
                    raise CaseError("uptake: %s is not a species of the chemistry" % x)
                g, Dm, M = UPTAKE[x]
                if isinstance(u, dict) and u[x] is not None:
                    g = float(u[x])
                vb = math.sqrt(8*kB*self.Tg/(math.pi*M*amu))
                f = 1/(1 + 4*Dm/(g*vb*delta))
                kt = 1/(4/(g*vb) + delta/Dm)
                out[(patch, x)] = _bf({"type": "mixed", "refValue": "uniform 0", "refGradient": "uniform 0",
                                       "valueFraction": "uniform %.6g" % f, "value": "uniform 0"})
                done.append("%s (gamma %g, k_t %.3g m/s)" % (x, g, kt))
            self.info.append("uptake at %s: %s" % (name, ", ".join(done)))
        return out

    # drive ----------------------------------------------------------------------------
    def drives(self):
        """(region, patch, drive dict) of every driven patch."""
        out = []
        for r, pt in self.regions.items():
            if r == "em":
                continue
            for n, t in pt.items():
                s = self.spec(r, n)
                if s.get("drive") and self.role(r, n, t) == "electrode":
                    out.append((r, n, s["drive"]))
        return out

    def frequency(self):
        if self.kind == "0D":
            return 1/self.period0d if getattr(self, "period0d", None) else None
        for _, _, d in self.drives():
            if d.get("frequency"):
                return units.frequency(d["frequency"])
        if self.cfg.get("icp"):
            return units.frequency(self.cfg["icp"]["frequency"])
        return None

    def column_area(self):
        return self.depth**2 if self.kind == "1D" else None

    def capacitive_current(self, V0):
        """Amplitude of the capacitive current of a 1D column at the drive frequency (no plasma)."""
        f = self.frequency()
        if self.kind != "1D" or not f:
            return None
        L = (self.thick.get("region0") or 0) + sum(self.thick[r] for r in self.dshape if r in self.thick)
        return EPS0*self.column_area()*2*math.pi*f*V0/L

    def amplitude(self):
        for _, _, d in self.drives():
            for k in ("amplitude", "start"):
                if d.get(k) is not None:
                    return units.voltage(d[k])
        return 0.0

    def current_floor(self):
        n = self.cfg.get("numerics") or {}
        if n.get("currentFloor") is not None:
            return float(n["currentFloor"])
        I = self.capacitive_current(self.amplitude())
        return 0.15*I if I else 0.0

    def drive_bc(self, region, patch, role):
        s = self.spec(region, patch)
        d = s.get("drive")
        ctl = self.control_patch()
        if role == "ground" and not d:
            if (region, patch) == ctl:
                return self._plasma_potential({"waveform": "sine", "amplitude": 0, "frequency": self.frequency() or 0},
                                              control=True, note="grounded")
            return _bf({"type": "fixedValue", "value": "uniform 0"})
        if not d:
            raise CaseError("electrode %s has no drive" % patch)
        kind = "power" if d.get("power") is not None else ("circuit" if d.get("circuit") else "voltage")
        if kind == "power":
            return self._rf_power(d)
        b = self._plasma_potential(d, control=(region, patch) == ctl)
        if kind == "circuit":
            c = d["circuit"]
            b["type"] = "externalCircuitPotential"
            del b["timeStepControl"]
            if "R" in b:
                del b["R"]
            if b.get("model") == "directCurrent" and d.get("frequency") is not None:
                b["frequency"] = _num(units.frequency(d["frequency"]))
            del b["value"]
            b["R"] = _num(units.q(c.get("R", 0), "resistance"))
            if c.get("C") is not None:
                b["C"] = _num(units.q(c["C"], "capacitance"))
            if c.get("gapCapacitance"):
                b["gapCapacitance"] = _num(units.q(c["gapCapacitance"], "capacitance"))
        return b

    def control_patch(self):
        """Patch whose current sets the time step (profile dbd): the first voltage-driven electrode, or, when every
        electrode is power-controlled, the first grounded electrode of a dielectric region."""
        n = self.cfg.get("numerics") or {}
        cc = n.get("currentControl", self.P["currentControl"])
        if not cc:
            return None
        if isinstance(cc, dict) and cc.get("patch"):
            for r, pt in self.regions.items():
                if cc["patch"] in pt:
                    return (r, cc["patch"])
        for r, p, d in self.drives():
            if d.get("power") is None:
                return (r, p)
        for r in sorted(self.dshape):
            for p, t in self.regions[r].items():
                if self.role(r, p, t) == "ground":
                    return (r, p)
        return None

    def _plasma_potential(self, d, control=False, note=None):
        wf = d.get("waveform", "sine")
        model = {"sine": "sinFrequencyModulated", "cosine": "cosFrequencyModulated", "dc": "directCurrent",
                 "chirp": "chirp", "table": "table"}.get(wf)
        if not model:
            raise CaseError("drive waveform must be sine, cosine, dc, chirp or table, not %r" % wf)
        b = _bf({"type": "plasmaPotential"})
        if control:
            cc = (self.cfg.get("numerics") or {}).get("currentControl")
            cc = cc if isinstance(cc, dict) else {}
            b["timeStepControl"] = _bf({"active": "yes", "maxRelChange": _num(float(cc.get("maxRelChange", 0.05))),
                                        "currentFloor": "%.4g" % self.current_floor(),
                                        "maxIncrease": _num(float(cc.get("maxIncrease", 1.2))),
                                        "sampleInterval": _num(units.time(cc.get("sampleInterval", 1e-10)))})
        b["value"] = "uniform 0.0"
        b["model"] = model
        b["amplitude"] = "uniform %s" % _num(units.voltage(d.get("amplitude", 0)))
        if wf != "dc":
            b["frequency"] = _num(units.frequency(d.get("frequency", 0)))
        b["bias"] = _num(units.voltage(d.get("bias", 0)))
        if self.profile == "dbd":
            b["R"] = "0.0"
        for k, v in d.items():
            if k not in ("waveform", "amplitude", "frequency", "bias", "circuit"):
                b[k] = v if not isinstance(v, dict) else _bf(v)
        if note:
            self.info.append("%s electrode carries the current-based time-step control" % note)
        return b

    def _rf_power(self, d):
        A = self.column_area() or 1.0
        P = _power(d["power"], A)
        A0 = units.voltage(d.get("amplitude", d.get("start", 100)))
        lossy = any(x["sigma"] for x in self.dshape.values())
        b = _bf({"type": "rfPowerElectrode", "tracking": d.get("controller", "pi"),
                 "frequency": _num(units.frequency(d["frequency"])), "power": "%g" % P,
                 "powerSource": d.get("powerSource", "volume"), "blockingCapacitor": d.get("blockingCapacitor", "none"),
                 "amplitude": "%g" % A0, "amplitudeMax": "%g" % units.voltage(d.get("amplitudeMax", max(4000, 10*A0))),
                 "updateCycles": "%g" % d.get("updateCycles", 1), "maxChange": "%g" % d.get("maxChange", 0.05),
                 "plantMemory": "%d" % d.get("plantMemory", 1 if lossy else 0), "sensitivity": "%g" % d.get("sensitivity", 4),
                 "pole": "%g" % d.get("pole", 0.6), "forgetting": "%g" % d.get("forgetting", 0.8), "bias": "0",
                 "value": "uniform 0"})
        self.info.append("power control: %g W held by rfPowerElectrode (%s tracking), start %g V" % (P, b["tracking"], A0))
        return b

    # dictionaries --------------------------------------------------------------------
    def dictionaries(self):
        n = self.cfg.get("numerics") or {}
        run = self.cfg.get("run") or {}
        f = self.frequency()
        T = 1/f if f else None
        sp = self.p/(760*TORR)
        # controlDict
        cd = self.dict_from_profile("system/controlDict")
        cd["application"] = "somaFoam"
        cd["startFrom"] = run.get("startFrom", cd.get("startFrom", "latestTime"))
        if run.get("end") is None:
            raise CaseError("run: end is required (a time such as 20us, or cycles such as '20 cycles')")
        cd["endTime"] = _num(units.duration(run["end"], T))
        cd["writeInterval"] = _num(units.duration(run.get("write", run["end"]), T))
        if self.profile == "dbd":
            dtmin = units.time(n.get("dtMin", 1e-12/sp))
            dtmax = min(units.time(n.get("dtMax", 2e-9/sp)), T/400 if T else 1e30)
            cd["deltaT"] = _num(units.time(n.get("dt", dtmin)))
            cd["deltaTMin"] = _num(dtmin)
            cd["deltaTMax"] = "%g" % float("%.10g" % dtmax)
            cd["deltaTMaxDischarge"] = "%g" % units.time(n.get("dtDischarge", 1e-10/sp))
            Ifl = self.current_floor()
            cd["dischargeCurrent"] = "%.4g" % float(n.get("dischargeCurrent", Ifl/0.15*10 if Ifl else 0))
            cd["maxIonizationNumber"] = "%g" % float(n.get("maxIonizationNumber", 0.2))
            cd["ionizationNumberMinDensity"] = "%g" % float(n.get("ionizationNumberMinDensity", 1e10))
        else:
            for k, key in (("dt", "deltaT"), ("dtMin", "deltaTMin"), ("dtMax", "deltaTMax")):
                if n.get(k) is not None:
                    cd[key] = _num(units.time(n[k]))
        if self.kind == "0D":
            # fine steps dtOn on the pulse, coarse steps dtOff between pulses (stepWindows)
            d0 = self.cfg.get("drive") or {}
            dton = units.time(n.get("dtOn", self.dton0d or 1e-9))
            dtoff = units.time(n.get("dtOff", n.get("dtMax", T/20 if T else 1e-7)))
            cd["deltaT"] = _num(dton)
            cd["deltaTMin"] = _num(units.time(n.get("dtMin", 1e-13)))
            cd["deltaTMax"] = _num(dtoff if self.window0d else dton)
            for k_ in ("deltaTMaxDischarge", "dischargeCurrent"):
                if k_ in cd:
                    del cd[k_]
            if self.window0d:
                sw = fd.FoamDict()
                for k_, x in (("active", "yes"), ("period", "%.10g" % T), ("dtOn", _num(dton)), ("dtOff", _num(dtoff)),
                              ("seedFloor", "%g" % float(d0.get("seed", 1e14))), ("seedIon", self.seed_ion()),
                              ("windows", "((%.10g %.10g))" % self.window0d)):
                    sw[k_] = x
                cd["stepWindows"] = sw
                self.info.append("0D steps: %g s on the pulse window %g-%g s, %g s between pulses; electron floor %g m-3"
                                 % (dton, self.window0d[0], self.window0d[1], dtoff, float(d0.get("seed", 1e14))))
        if n.get("maxCo") is not None:
            cd["MaxCo"] = _num(float(n["maxCo"]))
        # electrode currents of every metal electrode and interface
        pp_ = self.plasma_patches().items()
        vi = ([p for p, t in pp_ if self.role("region0", p, t) in ("electrode", "ground")] +
              [p for p, t in pp_ if self.role("region0", p, t) == "interface"])
        vi = [p for p in vi if not (p in ("wall", "walls"))] or vi
        if self.kind == "0D":
            for k, v in list(cd.sub("functions").items()):
                if isinstance(v, fd.FoamDict) and v.get("type") in ("electrodeVoltageCurrent", "fieldAverage"):
                    del cd["functions"][k]
        for k, v in cd.sub("functions").items():
            if isinstance(v, fd.FoamDict) and v.get("type") == "electrodeVoltageCurrent":
                v["patches"] = "(%s)" % " ".join(vi)
            if isinstance(v, fd.FoamDict) and v.get("type") == "fieldAverage":
                av = [x for x in ((self.cfg.get("output") or {}).get("average") or self.P["average"])
                      if not x.startswith("N_") or x[2:] in self.species]
                if av:
                    v["fields"] = "( %s )" % " ".join("%s { mean on; prime2Mean off; base time; }" % x for x in av)
                else:
                    del cd["functions"][k]
        out = self.cfg.get("output") or {}
        fns = cd.sub("functions")
        if out.get("average") and not any(isinstance(v, fd.FoamDict) and v.get("type") == "fieldAverage" for _, v in fns.items()):
            fa = fd.parse('x { type fieldAverage; functionObjectLibs ("libfieldFunctionObjects.so"); enabled true; '
                          'cleanRestart true; outputControl outputTime; }')["x"]
            fa["fields"] = "( %s )" % " ".join("%s { mean on; prime2Mean off; base time; }" % x for x in out["average"]
                                                if not x.startswith("N_") or x[2:] in self.species)
            fns["fieldAverage1"] = fa
        if out.get("plasmaPower", self.P["plasmaPower"]):
            cd["plasmaPowerOutput"] = "yes"
        if self.kind == "0D":
            pr = cd.sub("functions").sub("cellProbe")
            pr["type"] = "probes"
            pr["functionObjectLibs"] = '("libsampling.so")'
            pr["outputControl"] = "timeStep"
            pr["outputInterval"] = "%d" % int(out.get("probeEvery", 1))
            c = self.depth/2
            pr["probeLocations"] = "((%.10g %.10g %.10g))" % (c, c, c)
            pr["fields"] = "(%s)" % " ".join(out.get("fields") or (["N_" + x for x in self.species if x not in self.background]
                                                                  + ["Te", "T"]))
            self.info.append("0D history: cellProbe/0/<field> every %d steps" % int(out.get("probeEvery", 1)))
        if out.get("probes"):
            pr = cd.sub("functions").sub("probes")
            pr["type"] = "probes"
            pr["functionObjectLibs"] = '("libsampling.so")'
            pr["outputControl"] = "timeStep"
            pr["fields"] = "(%s)" % " ".join(out["probes"].get("fields", ["Phi", "N_electron", "Te"]))
            pr["probeLocations"] = "(%s)" % " ".join("(%s)" % " ".join(_num(units.length(x)) for x in p)
                                                     for p in out["probes"]["locations"])
        self._features(cd, T)
        self.write_dict("system/controlDict", cd)
        # numerics
        fs = self.dict_from_profile("system/fvSolution")
        sol = fs.sub("solvers")
        nd = len(self.dshape)
        base = sol.get("Phi_Phi") or sol.get("Phi_Phi_Phi") or sol.get("Phi")
        have = [k for k in sol.keys() if re.fullmatch(r"Phi(_Phi)+", k)]
        if nd:
            for m_ in range(1, max(nd, len(have)) + 1):
                if "Phi" + "_Phi"*m_ not in sol:
                    sol["Phi" + "_Phi"*m_] = base.copy() if isinstance(base, fd.FoamDict) else base
        if self.photoionization() and "Sph" not in sol:
            sol.insert(0, "Sph", fd.parse("x { solver PCG; preconditioner Cholesky; tolerance 1e-10; relTol 1e-6; maxIter 500; }")["x"])
        pim = fs.sub("PIMPLE")
        if n.get("outerIterations") is not None:
            pim["nOuterCorrectors"] = int(n["outerIterations"])
        elif str((self.cfg.get("geometry") or {}).get("type", "")).upper() == "0D":
            # 0D: each outer iteration repeats the same implicit chemistry step from the start of the step, and a
            # converged step needs at least three, so one gives the same result at a third of the cost
            pim["nOuterCorrectors"] = 1
        if n.get("chargedSpeciesTolerance") is not None:
            pim["chargedSpeciesTolerance"] = _num(float(n["chargedSpeciesTolerance"]))
        rc = pim.get("residualControl")
        if isinstance(rc, fd.FoamDict):
            for k in [k for k in rc.keys() if k.startswith("N_") and k[2:] not in self.species]:
                del rc[k]
        self.write_dict("system/fvSolution", fs)
        self.write_dict("system/fvSchemes", self.dict_from_profile("system/fvSchemes"))
        for r in self.dshape:
            for f_ in ("fvSolution", "fvSchemes"):
                self.write_dict("system/" + f_, self.dict_from_profile("system/" + f_, region=r), region=r)
        if "em" in self.regions:
            for f_ in ("fvSolution", "fvSchemes"):
                self.write_dict("system/" + f_, self.dict_from_profile("system/" + f_, region="em"), region="em")
        # decomposition
        np_ = int(run.get("np", 1))
        for r in ["region0"] + sorted(self.dshape) + (["em"] if "em" in self.regions else []):
            dp = self.dict_from_profile("system/decomposeParDict")
            dp["numberOfSubdomains"] = np_
            dp["method"] = "simple"
            # strips across the column (1D: along y; 2D: along x) cut every region at the same places;
            # stripAxis is read by somafoam run --np, decomposePar ignores it
            ax = 1 if self.kind == "1D" else 0
            n = ["1", "1", "1"]; n[ax] = str(np_)
            dp["simpleCoeffs"] = fd.parse("x { n (%s); delta 0.001; stripAxis %d; }" % (" ".join(n), ax))["x"]
            zones = (["plasma_%s_Zone" % k.split("_")[1] for k in sorted(self.dshape)] if r == "region0" else
                     ["dielectric_%s_Zone" % r.split("_")[1]] if r.startswith("dielectric") else [])
            if zones:
                dp["globalFaceZones"] = "( %s )" % " ".join(zones)
            else:
                del dp["globalFaceZones"]
            dp["distributed"] = "no"
            dp["roots"] = "()"
            if r == "region0":
                self.write_dict("system/decomposeParDict", dp)
            else:
                self.write_dict("system/decomposeParDict", dp, region=r)
        # regions
        rp = fd.FoamDict()
        rp["dielectricRegionNames"] = "( %s )" % " ".join(sorted(self.dshape, key=lambda x: int(x.split("_")[1])))
        self.write_dict("constant/regionProperties", rp)
        # electroMagnetics
        em = self.dict_from_profile("constant/electroMagnetics")
        em["solutionDomain"] = "plasmaDielectric" if self.dshape else "plasma"
        if self.kind == "0D":
            em["poissonEquationSolver"] = "none"      # one cell: the drive sets the field
        if self.cfg.get("icp"):
            self._icp(em)
        self.write_dict("constant/electroMagnetics", em)
        for f_ in ("chemistryProperties", "thermophysicalProperties"):
            self.write_dict("constant/" + f_, self.dict_from_profile("constant/" + f_))
        if self.photoionization():
            self._photoionization()

    def plasma_properties(self):
        """plasmaProperties before the chemistry: models; species blocks are added by plasmachem."""
        pp = self.dict_from_profile("constant/plasmaProperties")
        m = self.cfg.get("models") or {}
        if m.get("flux"):
            pp["fluxScheme"] = m["flux"]
        if m.get("transport"):
            pp["plasmaModel"] = "%s<constGasThermoPhysics>" % m["transport"]
        e = pp.sub("energyModel")
        if m.get("electronEnergy"):
            e["electron"] = m["electronEnergy"]
        if m.get("ionTemperature"):
            e["ion"] = m["ionTemperature"]
        if m.get("electronBoltzmann") is not None:
            pp["electronBoltzmann"] = "yes" if m["electronBoltzmann"] else "no"
        if self.kind == "0D":
            pp["plasmaModel"] = "zeroD<constGasThermoPhysics>"
            pp["zeroDDrive"] = self.drive0d()
        lim = (self.cfg.get("numerics") or {}).get("densityFloor")
        if lim is not None:
            pp.sub("limits")["densityFloor"] = "%g" % float(lim)
        os.makedirs(self.c("constant"), exist_ok=True)
        self.write_dict("constant/plasmaProperties", pp)

    def finish_plasma_properties(self):
        pp = fd.read(self.c("constant/plasmaProperties"))
        el = pp.sub("electron")
        if el.get("diffusionModel") == "eTemp" and not os.path.exists(self.c("constant", "D_electron")):
            el["diffusionModel"] = "einsteinRelation"
            self.info.append("electron diffusion from the Einstein relation (the chemistry has no D_electron table)")
        if (self.kind == "0D" and el.get("mobilityModel") in ("EON", "eTemp")
                and not os.path.exists(self.c("constant", "mu_electron"))):
            # a chemistry without electron-impact data such as sdbd_park; the mobility does not enter a 0D step
            el["mobilityModel"] = "constant"
            el["mu"] = "0.04"
            self.info.append("electron mobility held at 0.04 m2/(V s) because the chemistry has no mu_electron "
                             "table, which does not change a 0D run")
        e = pp.sub("energyModel")
        m = self.cfg.get("models") or {}
        if "ionSpecie" in e or m.get("ionSpecies"):
            neg = [s for s in self.species if self.charge.get(s, 0) < 0 and s != "electron"]
            pos = [s for s in self.species if self.charge.get(s, 0) > 0]
            want = m.get("ionSpecies") or ("O2m" if "O2m" in self.species else (neg or pos or ["electron"])[0])
            e["ionSpecie"] = want
        if "backgroundGas" in e:
            e["backgroundGas"] = self.background[0]
        self.write_dict("constant/plasmaProperties", pp)

    def apply_petsc(self):
        """Last pass (after files: and foam:): the PETSc solver for the fields of numerics: petsc, built on each
        field's own entry (or the pattern entry that matches it) for tolerance, relTol, maxIter and minIter."""
        fields = self.petsc_fields()
        if not fields:
            return
        fs = fd.read(self.c("system", "fvSolution"))
        sol = fs.sub("solvers")
        opts = (self.cfg.get("numerics") or {}).get("petscOptions") or {}
        for f in fields:
            base = sol.get(f)
            if not isinstance(base, fd.FoamDict):
                for k, v in sol.items():
                    if isinstance(v, fd.FoamDict) and k.startswith('"') and re.fullmatch(k.strip('"'), f):
                        base = v
                        break
            e = fd.FoamDict()
            e["solver"] = "petsc"
            for k in ("tolerance", "relTol", "maxIter", "minIter"):
                if isinstance(base, fd.FoamDict) and base.get(k) is not None:
                    e[k] = base.get(k)
            if e.get("maxIter") is None:
                e["maxIter"] = "1000"
            for k in ("ksp", "pc", "hypre", "options", "reusePreconditioner"):
                if opts.get(k) is not None:
                    v = opts[k]
                    e[k] = '"%s"' % v if k == "options" else ("yes" if v else "no") if isinstance(v, bool) else v
            sol[f] = e
        fd.write(self.c("system", "fvSolution"), fs, obj="fvSolution")
        cd = fd.read(self.c("system", "controlDict"))
        libs = cd.get("libs") or "( )"
        if "libsomaPetsc.so" not in libs:
            cd["libs"] = libs.rstrip().rstrip(")").rstrip() + ' "libsomaPetsc.so" )'
        fd.write(self.c("system", "controlDict"), cd, obj="controlDict")
        with open(self.c("CASE_INFO"), "a") as fh:
            fh.write("PETSc linear solver (libsomaPetsc) for %s\n" % ", ".join(fields))

    def petsc_fields(self):
        """Fields solved with the PETSc solver: numerics: petsc: true (the potential) or a list of fields. The
        coupled potential of a case with dielectrics (Phi_Phi...) is a multi-region solve that stays built-in."""
        v = (self.cfg.get("numerics") or {}).get("petsc")
        if not v:
            return []
        if v is True:
            if self.dshape:
                raise CaseError("numerics: petsc: true selects the potential, which a case with dielectrics solves "
                                "coupled with them (built-in solver only); give a list of other fields, e.g. [Te]")
            return ["Phi"]
        f = [v] if isinstance(v, str) else list(v)
        if self.dshape and "Phi" in f:
            raise CaseError("numerics: petsc: Phi of a case with dielectrics is a coupled multi-region solve that "
                            "stays with the built-in solvers")
        return f

    def photoionization(self):
        return self.kind != "0D" and (self.cfg.get("models") or {}).get("photoionization", self.P["photoionization"])

    def _photoionization(self):
        rates = []
        for x in self.cs.reactions:
            if x.kind in ("table",) and len(x.reactants) == 2 and "electron" in x.reactants:
                g = [r for r in x.reactants if r != "electron"][0]
                if g in ("N2", "O2") and any(p.endswith("p") and p.startswith(g) for p in x.products) and \
                        x.products.count("electron") == 2 and g not in dict(rates):
                    rates.append((g, x.id))
        if {"N2", "O2"} - {g for g, _ in rates}:
            self.info.append("photoionization off: the chemistry has no N2 and O2 ionization tables")
            return
        d = fd.FoamDict()
        d["efficiency"] = "0.075"
        d["quenchingPressure"] = "4000"
        d["oxygenFraction"] = "%g" % (self.cs.fractions((self.cfg.get("gas") or {}).get("composition")).get("O2", 0.21))
        d["ionizationRates"] = "( %s )" % " ".join('(%s "$FOAM_CASE/constant/rate_%s")' % (g, i) for g, i in rates)
        self.write_dict("constant/photoionizationProperties", d)
        fs = fd.read(self.c("system/fvSchemes"))
        lap = fs.sub("laplacianSchemes")
        for j in range(1, 5):
            if "laplacian(photoS%d)" % j not in lap:
                lap["laplacian(photoS%d)" % j] = "Gauss linear orthogonal"
        self.write_dict("system/fvSchemes", fs)

    def _icp(self, em):
        c = self.cfg["icp"]
        em["dischargeType"] = "ICP"
        k = fd.FoamDict()
        k["frequency"] = _num(units.frequency(c["frequency"]))
        k["power"] = _num(units.power(c["power"]))
        k["wedgeAngle"] = _num(self.geo.wedge if self.geo else float(c.get("wedgeAngle", 5)))
        k["updateInterval"] = int(c.get("updateInterval", 20))
        k["updateTolerance"] = _num(float(c.get("updateTolerance", 0.01)))
        k["maxUpdateInterval"] = int(c.get("maxUpdateInterval", 10000))
        k["powerRampTime"] = _num(units.time(c.get("powerRampTime", "5us")))
        k["powerRelaxation"] = _num(float(c.get("powerRelaxation", 0.5)))
        coil = c["coil"]
        if coil.get("planar"):
            pl = coil["planar"]
            k["coilR"] = "(%s)" % " ".join(_num(units.length(r)) for r in pl["r"])
            k["coilZ"] = _num(units.length(pl["z"]))
        elif coil.get("helical"):
            h = coil["helical"]
            r = units.length(h["r"]); z0 = units.length(h["z0"]); dz = units.length(h["pitch"])
            k["coilTurns"] = "(%s)" % " ".join("(%s %s)" % (_num(r), _num(z0 + i*dz)) for i in range(int(h["turns"])))
        else:
            k["coilTurns"] = "(%s)" % " ".join("(%s %s)" % (_num(units.length(a)), _num(units.length(b))) for a, b in coil["turns"])
        k["coilW"] = _num(units.length(coil.get("width", "4mm")))
        for kk, v in (c.get("extra") or {}).items():
            k[kk] = v
        em["ICPCoeffs"] = k
        self.info.append("ICP: %g W at %g Hz" % (units.power(c["power"]), units.frequency(c["frequency"])))

    def _features(self, cd, T):
        F = self.cfg.get("features") or {}
        defaults = {
            "replay": lambda: {"active": "yes", "period": T, "startCycles": 3, "cycles": 5, "threshold": 0.05,
                               "maxSpacing": T/40 if T else 0, "maxSnapshots": 20000, "maxCycles": 100, "energyTol": 0.02,
                               "mixNeutrals": "no", "stride": 1},
            "slowJump": lambda: {"active": "yes", "period": T, "relaxCycles": 5, "averageCycles": 5, "jumpCycles": 100,
                                 "maxChange": 0.05, "species": "(O3 NO NO2 N2O NO3 N2O5 O2a)", "equivalentEnd": 1e30,
                                 "mode": "steady", "startTime": 0, "damping": 0.7, "maxJumpCycles": 1e9,
                                 "maxChangeSteady": 1, "steadyTol": 1e-3},
            "rateTally": lambda: {"active": "yes", "interval": T or 1e-6},
            "residence": lambda: {"active": "yes"},
            "gasHeating": lambda: {"active": "yes"},
            "stepWindows": lambda: {"active": "yes"},
            "cycleJump": lambda: {"active": "yes"},
            "henryExchange": lambda: {"active": "yes"},
        }
        order = ["slowJump", "residence", "gasHeating", "stepWindows", "cycleJump", "rateTally", "replay", "henryExchange"]
        for name in order:
            if name not in F or F[name] in (None, False):
                continue
            if name not in defaults:
                raise CaseError("unknown feature %s (known: %s)" % (name, ", ".join(order)))
            v = dict(defaults[name]())
            v.update(F[name] if isinstance(F[name], dict) else {})
            if "species" in v and isinstance(v["species"], (list, tuple)):
                v["species"] = "(%s)" % " ".join(v["species"])
            for k_ in ("startTime", "equivalentEnd", "period", "maxSpacing", "interval", "tau"):
                if k_ in v and isinstance(v[k_], str) and re.search(r"[a-zA-Z]", v[k_]):
                    v[k_] = units.duration(v[k_], T)
            d = fd.FoamDict()
            for k_, x in v.items():
                d[k_] = x if not isinstance(x, float) else _num(x)
            cd[name] = d
            self.info.append("feature %s on" % name)
        unknown = set(F) - set(order)
        if unknown:
            raise CaseError("unknown feature(s) %s (known: %s)" % (", ".join(sorted(unknown)), ", ".join(order)))

    # extra files and overrides ---------------------------------------------------------
    def files(self):
        """files: {case path: file next to case.yaml}, copied after everything else is written."""
        for dst, src in (self.cfg.get("files") or {}).items():
            s = os.path.join(self.src, src)
            if not os.path.exists(s):
                raise CaseError("files: %s not found" % src)
            os.makedirs(os.path.dirname(self.c(dst)), exist_ok=True)
            shutil.copy2(s, self.c(dst))
            self.info.append("file %s from %s" % (dst, src))

    def overrides(self):
        for path, v in (self.cfg.get("foam") or {}).items():
            parts = path.strip("/").split("/")
            for i in range(len(parts), 0, -1):
                f = self.c(*parts[:i])
                if os.path.isfile(f):
                    d = fd.read(f)
                    if i == len(parts):
                        raise CaseError("foam: %s names a file, give an entry inside it" % path)
                    d.set_path("/".join(parts[i:]), v)
                    head = open(f).read()
                    cls = re.search(r"class\s+(\w+);", head)
                    fd.write(f, d, cls=cls.group(1) if cls else "dictionary", obj=os.path.basename(f))
                    break
            else:
                raise CaseError("foam: no file for %s" % path)

    # all ---------------------------------------------------------------------------------
    def write(self):
        os.makedirs(self.out, exist_ok=True)
        self.mesh()
        OVERRIDE.clear()
        for name, s in self.patches_cfg.items():
            for field, bc in ((s or {}).get("bc") or {}).items():
                for r, pt in self.regions.items():
                    pname = next((k for k, d in self.dshape.items() if name in d.get("names", [d["name"]])), name) if r == "region0" else name
                    if pname in pt:
                        OVERRIDE.setdefault((r, field), {})[pname] = bc
        self.plasma_properties()
        self.dictionaries_pre = True
        self.chemistry()
        self.finish_plasma_properties()
        self.fields()
        self.dictionaries()
        self.files()
        self.overrides()
        self.apply_petsc()
        if self.cfg.get("_file") and os.path.abspath(os.path.dirname(self.cfg["_file"])) != self.out:
            shutil.copy2(self.cfg["_file"], self.c("case.yaml"))
        with open(self.c("CASE_INFO"), "a") as f:
            f.write("somacase: profile %s, p %g Pa, Tg %g K, regions %s\n" % (self.profile, self.p, self.Tg, " ".join(self.regions)))
            for line in self.info:
                f.write(line + "\n")
        return self.out


def setup(cfg, out=None):
    if isinstance(cfg, str):
        cfg = load(cfg)
    return Case(cfg, out).write()


def fix_mesh(case):
    """After the mesh conversion (Allmesh): rename the interface patches and set the patch types."""
    p = os.path.join(case, "constant", "somacaseMesh.json")
    if not os.path.exists(p):
        return
    j = json.load(open(p))
    regions = {"region0": os.path.join(case, "constant", "polyMesh", "boundary")}
    for r in set(j["rename"]) | {d for d in os.listdir(os.path.join(case, "constant"))
                                 if os.path.isdir(os.path.join(case, "constant", d, "polyMesh"))}:
        if r != "region0":
            regions[r] = os.path.join(case, "constant", r, "polyMesh", "boundary")
    for r, f in regions.items():
        if not os.path.exists(f):
            continue
        t = open(f).read()
        for a, b in j["rename"].get(r, {}).items():
            t = re.sub(r"(\n\s*)%s(\s*\n\s*\{)" % re.escape(a), r"\g<1>%s\g<2>" % b, t)
        names = _list_patches_text(t)
        for n in names:
            want = j["types"].get(n)
            if r == "region0" and n.startswith("dielectric_") or r.startswith("dielectric_") and n.startswith("plasma_"):
                k = n.split("_")[1]
                if r == "region0":
                    want = ("regionCouple;\n        shadowRegion dielectric_%s;\n        shadowPatch plasma_%s;\n        zone plasma_%s_Zone;\n"
                            "        attached off;\n        master on;\n        isWall on;\n        bridgeOverlap off" % (k, k, k))
                else:
                    want = ("regionCouple;\n        shadowRegion region0;\n        shadowPatch dielectric_%s;\n        zone dielectric_%s_Zone;\n"
                            "        attached off;\n        master off;\n        isWall on;\n        bridgeOverlap off" % (k, k))
            if want:
                t = re.sub(r"(\n\s*%s\s*\n\s*\{[^{}]*?)\btype\s+\w+\s*;" % re.escape(n), lambda m: m.group(1) + "type " + want + ";", t)
        open(f, "w").write(t)
