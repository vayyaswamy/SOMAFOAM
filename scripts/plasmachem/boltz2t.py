"""boltz2t.py: two-term electron Boltzmann solver after Hagelaar and Pitchford 2005 (PSST 14 722), with temporal growth,
equal-sharing ionization, attachment and superelastic collisions.

Written for the CO2 study because SOMAFOAM's electronBoltzmann treats ionization as a loss, has no growth term and no
superelastic collisions, while the IST-Lisbon CO2 set needs the (010) superelastic process.  Validated against the
electronBoltzmann air table (check/validate_air.py).

Equation (HP2005 eqs 14-17), u in eV, F0 normalised to int u^1/2 F0 du = 1, gamma = sqrt(2e/m):
    d/du [W F0 - D dF0/du] = S
    W = -gamma u^2 sigma_eps,  sigma_eps = sum_k x_k (2m/M_k) sigma_el,k
    D = gamma/3 (E/N)^2 u / sigma_t + gamma kB Tg/e u^2 sigma_eps,  sigma_t = sigma_m + nu/(N gamma u^1/2)
    S = sum of inelastic, superelastic, ionization (equal sharing), attachment operators - (nu/N) u^1/2 F0
Discretisation: uniform cells, Scharfetter-Gummel fluxes, collision operators with exact overlaps of the shifted cells
(F0 piecewise constant), so particles are conserved exactly by excitation and ionization operators.

Usage as a module:
    procs = read_lxcat(file, targets)          # list of dicts
    sol = solve(procs, fractions, EN_Td, Tg=300, pops={}, ncell=1000)
"""
import math, re
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl

QE = 1.602176634e-19; ME = 9.1093837015e-31; KB = 1.380649e-23; AMU = 1.66053906660e-27
GAM = math.sqrt(2*QE/ME)
KEYS = ("ELASTIC", "EFFECTIVE", "EXCITATION", "IONIZATION", "ATTACHMENT", "ROTATION")


def read_lxcat(path, targets=None):
    """Blocks of an LXCat file. Each: type, target, product, line, param (threshold or m/M), gratio, rev (<->), E, s."""
    L = open(path, errors="ignore").read().splitlines(); out = []; i = 0
    while i < len(L):
        key = L[i].strip(); i += 1
        if key not in KEYS: continue
        tl = L[i].strip(); i += 1
        rev = "<->" in tl
        parts = re.split(r"\s*<?->\s*", tl)
        tgt = parts[0].strip(); prod = parts[1].strip() if len(parts) > 1 else ""
        par, gr = 0.0, 1.0
        if key != "ATTACHMENT":
            nums = L[i].split(); i += 1
            par = float(nums[0]); gr = float(nums[1]) if len(nums) > 1 else 1.0
        proc = ""
        while not re.match(r"^-{5,}", L[i].strip()):
            if L[i].startswith("PROCESS:"): proc = L[i][8:].strip()
            i += 1
        i += 1; E, S = [], []
        while not re.match(r"^-{5,}", L[i].strip()):
            a = L[i].split(); E.append(float(a[0])); S.append(float(a[1])); i += 1
        i += 1
        if targets is None or tgt in targets:
            out.append(dict(type=key, target=tgt, product=prod, process=proc, param=par, gratio=gr, rev=rev,
                            E=np.array(E), s=np.array(S), file=path))
    return out


class Xs:
    """cross section with linear interpolation, zero outside the table above its last point; cumulative int u sigma du."""
    def __init__(self, E, s, thr=0.0):
        E = np.asarray(E, float); s = np.asarray(s, float)
        self.E, self.s, self.thr = E, s, thr

    def __call__(self, u):
        return np.interp(u, self.E, self.s, left=0.0, right=self.s[-1] if len(self.s) else 0.0)

    def make_cum(self, umax, n=200000):
        self.ug = np.linspace(0, umax, n + 1); f = self.ug*self(self.ug)
        self.G = np.concatenate([[0], np.cumsum(0.5*(f[1:] + f[:-1])*np.diff(self.ug))])

    def I(self, a, b):
        """int_a^b u sigma(u) du (vectorised)"""
        return np.interp(b, self.ug, self.G) - np.interp(a, self.ug, self.G)


def overlap_matrix(edges, xs, shift, factor=1.0, ion_share=False):
    """Gain into cell i of electrons scattered from energies u' (u' in cell j), landing at u = (u' - shift)/(2 if share).
    Returns sparse matrix A with gain_i = sum_j A_ij F0_j  [units of gamma * x already NOT applied].
    For excitation: electrons from cell j (u' in [e_j, e_j+1]) land at u'-shift; the part of cell j whose landing point
    is in cell i is [max(e_j, e_i + shift), min(e_j+1, e_i+1 + shift)], integral of u' sigma(u') over it.
    For equal sharing ionization: landing at (u'-shift)/2 for two electrons -> factor 2 on the integral."""
    n = len(edges) - 1; rows, cols, vals = [], [], []
    for i in range(n):
        if ion_share:
            lo, hi = 2*edges[i] + shift, 2*edges[i + 1] + shift
        else:
            lo, hi = edges[i] + shift, edges[i + 1] + shift
        if lo >= edges[-1]: break
        j0 = max(np.searchsorted(edges, lo, side="right") - 1, 0); j1 = min(np.searchsorted(edges, hi, side="left"), n)
        for j in range(j0, j1):
            a, b = max(edges[j], lo), min(edges[j + 1], hi)
            if b > a:
                v = xs.I(a, b)
                if v != 0: rows.append(i); cols.append(j); vals.append(v*factor*(2.0 if ion_share else 1.0))
    return sp.csr_matrix((vals, (rows, cols)), shape=(n, n))


def build_mixture(procs, fractions, pops=None, umax=60.0):
    """fractions: {target: x}; pops: {(target, product): fraction of target in the excited state} for superelastics.
    Returns dict of momentum, elastic-energy and inelastic process lists."""
    pops = pops or {}
    mix = dict(el=[], inel=[], ion=[], att=[], sup=[], mom_inel=[])
    for p in procs:
        x = fractions.get(p["target"], 0.0)
        if x <= 0: continue
        if p["type"] in ("ELASTIC", "EFFECTIVE"):
            mix["el"].append((p, x))
        elif p["type"] in ("EXCITATION", "ROTATION"):
            mix["inel"].append((p, x))
            key = (p["target"], p["product"])
            if p["rev"] and pops.get(key, 0) > 0:
                mix["sup"].append((p, x*pops[key]))
        elif p["type"] == "IONIZATION":
            mix["ion"].append((p, x))
        elif p["type"] == "ATTACHMENT":
            mix["att"].append((p, x))
    return mix


def solve(procs, fractions, EN, Tg=300.0, pops=None, ncell=800, umax=None, growth=True, share=True, tol=1e-9, it=60,
          gas_mass=None, verbose=False):
    """Steady two-term EEDF at reduced field EN [Td].  gas_mass {target: M [amu]} for ELASTIC blocks given as m/M anyway.
    Returns dict: u (centres), F0, mean energy, muN, DN, rates {index in procs: k}, sup rates, nu/N, power terms."""
    pops = pops or {}
    if umax is None:
        umax = min(max(15.0, 0.6*EN + 10.0), 300.0)
    for attempt in range(25):
        r = _solve(procs, fractions, EN, Tg, pops, ncell, umax, growth, share, tol, it, verbose)
        F = r["F0"]; tail = F[-1]/F.max()
        if tail > 1e-12 and umax < 1000:
            umax *= 1.5; continue
        if tail < 1e-22 and attempt < 24:
            # shrink to where F0 falls 18 decades
            idx = np.where(F/F.max() > 1e-18)[0][-1]
            new = max(r["u"][idx]*1.05, 2.0)
            if new < 0.8*umax: umax = new; continue
        return r
    return r


def _solve(procs, fractions, EN, Tg, pops, n, umax, growth, share, tol, it, verbose):
    edges = np.linspace(0, umax, n + 1); u = 0.5*(edges[1:] + edges[:-1]); du = edges[1] - edges[0]
    mix = build_mixture(procs, fractions, pops, umax)
    big = umax*3 + 60
    # elastic momentum and energy cross sections at the cell faces
    sm = np.zeros(n + 1); se = np.zeros(n + 1)
    inel_sum_targets = {}
    for p, x in mix["inel"] + mix["ion"] + mix["att"]:
        inel_sum_targets.setdefault(p["target"], []).append(p)
    eff_targets = set()
    for p, x in mix["el"]:
        sig = np.interp(edges, p["E"], p["s"], right=p["s"][-1])
        if p["type"] == "EFFECTIVE":
            sinel = sum(np.interp(edges, q["E"], q["s"], left=0, right=q["s"][-1]) for q in inel_sum_targets.get(p["target"], []))
            sel = np.maximum(sig - sinel, 0); sm += x*sig; eff_targets.add(p["target"])
        else:
            sel = sig; sm += x*sig
        se += x*2*p["param"]*sel
    # inelastic, ionization and attachment cross sections add to the momentum transfer with their own fraction (also when
    # their target is a state such as CO2(000) with a population below 1); targets with an EFFECTIVE set already contain them
    for p, x in mix["inel"] + mix["ion"] + mix["att"]:
        if p["target"] not in eff_targets:
            sm += x*np.interp(edges, p["E"], p["s"], left=0, right=p["s"][-1])
    # superelastic contributions to momentum transfer (isotropic)
    for p, xu in mix["sup"]:
        uk = p["param"]; g = p["gratio"]
        ssup = np.where(edges > 0, (1/g)*(edges + uk)/np.maximum(edges, 1e-30)*np.interp(edges + uk, p["E"], p["s"], left=0, right=p["s"][-1]), 0)
        sm += xu*ssup
    # collision operator matrix C (integrated over cells): C F0 = sum of gains - losses
    rows = []; C = sp.csr_matrix((n, n))
    loss_diag = np.zeros(n)
    info = []
    def xsobj(p):
        o = Xs(p["E"], p["s"], p["param"]); o.make_cum(big); return o
    for p, x in mix["inel"]:
        o = xsobj(p); uk = p["param"]
        loss_diag += GAM*x*o.I(edges[:-1], edges[1:])
        C = C + GAM*x*overlap_matrix(edges, o, uk)
        info.append(("inel", p, x, o))
    for p, x in mix["ion"]:
        o = xsobj(p); uk = p["param"]
        loss_diag += GAM*x*o.I(edges[:-1], edges[1:])
        if share == "loss":   # electronBoltzmann convention: ionization as an energy loss, no secondary electron
            C = C + GAM*x*overlap_matrix(edges, o, uk)
        elif share:
            C = C + GAM*x*overlap_matrix(edges, o, uk, ion_share=True)
        else:   # one takes all + secondary at zero energy
            C = C + GAM*x*overlap_matrix(edges, o, uk)
            C = C + sp.csr_matrix((GAM*x*o.I(edges[:-1], edges[1:]), (np.zeros(n, int), np.arange(n))), shape=(n, n))
        info.append(("ion", p, x, o))
    for p, x in mix["att"]:
        o = xsobj(p); info.append(("att", p, x, o))
        if growth:   # without the growth term attachment only gives a rate (electronBoltzmann convention)
            loss_diag += GAM*x*o.I(edges[:-1], edges[1:])
    for p, xu in mix["sup"]:
        # superelastic: electron at u' gains uk -> u'+uk. Rate density gamma xu u' sigma_s(u') with
        # u' sigma_s(u') = (1/g) (u'+uk) sigma(u'+uk).  Write sigma_s via an Xs of v = u' with values (1/g)(v+uk)/v sigma(v+uk).
        uk = p["param"]; g = p["gratio"]
        vv = np.linspace(1e-6, big, 400001)
        ss = (1/g)*(vv + uk)/vv*np.interp(vv + uk, p["E"], p["s"], left=0, right=p["s"][-1])
        o = Xs(vv, ss); o.ug = vv; f = vv*ss
        o.G = np.concatenate([[0], np.cumsum(0.5*(f[1:] + f[:-1])*np.diff(vv))])
        loss_diag += GAM*xu*o.I(edges[:-1], edges[1:])
        C = C + GAM*xu*overlap_matrix(edges, o, -uk)
        info.append(("sup", p, xu, o))
    C = (C - sp.diags(loss_diag)).tocsr()
    ENv = EN*1e-21; kT = KB*Tg/QE
    nuN = 0.0; F = np.exp(-u/max(0.5, EN/30.0)); F /= np.sum(np.sqrt(u)*F*du)
    if growth and share is not False and share != "loss" and it > 1:
        # start from the conservative solution (ionization as a loss, no growth), whose operator conserves electrons, so
        # that the first growth iteration is not an inconsistent system (it failed above 880 Td when started from nu = 0)
        r0 = _solve(procs, fractions, EN, Tg, pops, n, umax, False, "loss", tol, 1, verbose)
        F = r0["F0"]
        nuN = sum(q["x"]*q["k"] for q in r0["rates"] if q["kind"] == "ion") - sum(q["x"]*q["k"] for q in r0["rates"] if q["kind"] == "att")
    for k in range(it):
        st = sm + (nuN/(GAM*np.sqrt(np.maximum(edges, 1e-12))) if growth else 0)
        st[0] = st[1] if st[0] <= 0 or not np.isfinite(st[0]) else st[0]
        W = -GAM*edges**2*se
        D = GAM/3*ENv**2*edges/np.maximum(st, 1e-40) + GAM*kT*edges**2*se
        # SG fluxes at interior faces 1..n-1: G = a F_i + b F_{i+1}
        Wf, Df = W[1:-1], D[1:-1]
        z = Wf*du/np.maximum(Df, 1e-300)
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            a = np.where(np.abs(z) < 1e-8, Wf/2 + Df/du, Wf/(-np.expm1(-z)))
            b = np.where(np.abs(z) < 1e-8, Wf/2 - Df/du, Wf/(-np.expm1(z)))
        # cell i: G_{i+1/2} - G_{i-1/2} = (C F)_i - (nu/N) int_cell u^1/2 du F_i
        A = sp.lil_matrix((n, n))
        main = np.zeros(n); up = np.zeros(n - 1); lo = np.zeros(n - 1)
        main[:-1] += a; up += b          # + G_{i+1/2}
        main[1:] -= b; lo -= a           # - G_{i-1/2}
        sq = (2/3)*(edges[1:]**1.5 - edges[:-1]**1.5)
        M = sp.diags([main + (nuN*sq if growth else 0), up, lo], [0, 1, -1], format="csr") - C
        # normalisation replaces the last equation
        # F_0 = 1 replaces the first equation (redundant, since the operator conserves particles), then normalise
        M = M.tolil(); norm = np.sqrt(u)*du
        M[0, :] = 0; M[0, 0] = 1.0; rhs = np.zeros(n); rhs[0] = 1.0
        Fn = spl.spsolve(M.tocsc(), rhs)
        Fn = np.maximum(Fn, 1e-300); Fn /= np.dot(norm, Fn)
        kion = sum(x*GAM*np.dot(o.I(edges[:-1], edges[1:]), Fn) for t, p, x, o in info if t == "ion")
        katt = sum(x*GAM*np.dot(o.I(edges[:-1], edges[1:]), Fn) for t, p, x, o in info if t == "att")
        nuN_new = kion - katt
        ch = np.max(np.abs(Fn - F)/np.maximum(F, 1e-200)*(F > 1e-30*F.max()))
        F = Fn
        if not growth or (abs(nuN_new - nuN) <= tol*max(abs(nuN_new), 1e-30) and ch < 1e-6):
            nuN = nuN_new; break
        nuN = 0.5*nuN + 0.5*nuN_new if k > 5 else nuN_new
    # outputs
    mean = np.sum(u**1.5*F*du)
    dF = np.diff(F)/du    # at interior faces
    stf = (sm + (nuN/(GAM*np.sqrt(np.maximum(edges, 1e-12))) if growth else 0))[1:-1]
    ef = edges[1:-1]
    muN = -GAM/3*np.sum(ef/stf*dF)*du
    DN = GAM/3*np.sum(u/np.interp(u, edges, np.r_[stf[0], stf, stf[-1]])*F)*du
    rates = []
    for t, p, x, o in info:
        k = GAM*np.dot(o.I(edges[:-1], edges[1:]), F)
        rates.append(dict(kind=t, proc=p, x=x, k=k))
    # elastic power per electron per N (eV m3/s): gamma int u^2 sigma_eps (F + kT dF/du) du
    sef = se[1:-1]
    Pel = GAM*np.sum(ef**2*sef*(0.5*(F[1:] + F[:-1]) + kT*dF))*du
    Pfield = ENv*muN*ENv   # (E/N)^2 muN  [eV m3/s per electron, in V^2 m^... ] = power/N/e
    return dict(EN=EN, u=u, F0=F, mean=mean, muN=muN, DN=DN, rates=rates, nuN=nuN, Pel=Pel, Pfield=Pfield, umax=umax)
