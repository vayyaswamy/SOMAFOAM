#!/usr/bin/env python3
"""HB cold-start case for an Ar/O2 CCP in the GEC cell from a matched Ar case.

usage: mk_aro2.py <srcArCase> <newCase> [power=2] [amplitude=90] [xO2=0.2]
                  [gammaO=0.15] [gammaO2a=7e-3] [HBkey=value ...]

Species: n_e, n_i (Ar+), n_O2p, n_Op, n_Om, n_m (Ar*), n_O, n_O2a.
Background Ar and O2 at fixed density.  Rates from the Kim (2006) thesis set
(Gudmundsson 2004 revised), see aro2/reactions_sources.md; the Ar reactions
keep the lookup tables of the Ar model.  Transport: the Ar model values
scaled by Blanc's law; ions other than Ar+ from Langevin estimates with
Einstein's relation at Tg; neutrals from Lennard-Jones estimates.
Elastic e-neutral loss: effective neutral mass from the momentum-transfer
frequency split between Ar and O2.
"""
import os, re, shutil, sys

src, new = sys.argv[1], sys.argv[2]
opt = dict(power="2", amplitude="90", xO2="0.2", gammaO="0.15",
           gammaO2a="7e-3", gammaAr="0.07", gammaO2p="0.05")
hbedit = []
for kv in sys.argv[3:]:
    k, v = kv.split("=")
    if k in opt:
        opt[k] = v
    else:
        hbedit.append((k, v))
xO2 = float(opt["xO2"])
xAr = 1 - xO2
if os.path.exists(new):
    sys.exit(new + " exists")
os.makedirs(new)
for d in ("0", "constant", "system"):
    shutil.copytree(os.path.join(src, d), os.path.join(new, d))
shutil.copy(os.path.join(src, "Allrun"), new)

kTg = 0.025852  # kB*300 K/e [V]
amu = 1.66053907e-27

# ---------------------------------------------------------------- transport
# Blanc's law 1/(N mu)_mix = xAr/(N mu)_Ar + xO2/(N mu)_O2, N in 1/m^3
def blanc(a, b):
    return 1.0/(xAr/a + xO2/b)

# electrons: Ar values of the Ar model (N mu = 9.66e23 /(V m s)) scaled by
# the Maxwellian momentum-transfer ratio mu_O2/mu_Ar = 1.40 at <e> = 4 eV
fe = blanc(1.0, 1.40)
# Ar+: Ar model value with Ar+ in O2 (Langevin 7.08e21 /(V m s))
NmuAr = 4.65e21
fAr = blanc(NmuAr, 7.08e21)/NmuAr
NmuO2p = blanc(6.04e21, 6.86e21)   # O2+ in O2 (measured), in Ar (Langevin)
NmuOp = blanc(8.55e21, 9.13e21)    # Langevin
NmuOm = blanc(8.55e21, 9.13e21)    # Langevin
NDm = blanc(2.42e20, 4.82e20)      # Ar* in Ar (Ar model), in O2 (LJ)
NDO = 7.78e20                      # O in 80/20, LJ estimate
NDO2a = 4.87e20                    # O2(a) in 80/20, LJ estimate

# effective neutral mass for the elastic loss: momentum-transfer frequency
# fractions from N mu (nu ~ x/(N mu)) at <e> = 4 eV, Ar 1.64e24, O2 2.29e24
wAr, wO2 = xAr/1.64e24, xO2/2.29e24
Meff = 1.0/((wAr/39.948 + wO2/31.998)/(wAr + wO2))

pp = os.path.join(new, "constant", "physicalProperties")
s = open(pp).read()
s = s.replace('mu_e            mu_e [-1 0 2 0 0 1 0] #calc "9.66e23/$N";',
              'mu_e            mu_e [-1 0 2 0 0 1 0] #calc "%.6g/$N";' % (9.66e23*fe))
s = s.replace('D_e             D_e  [0 2 -1 0 0 0 0] #calc "3.86e24/$N";',
              'D_e             D_e  [0 2 -1 0 0 0 0] #calc "%.6g/$N";' % (3.86e24*fe))
s = s.replace('mu_i            mu_i [-1 0 2 0 0 1 0] #calc "4.65e21/$N";',
              'mu_i            mu_i [-1 0 2 0 0 1 0] #calc "%.6g/$N";' % (4.65e21*fAr))
s = s.replace('D_i             D_i  [0 2 -1 0 0 0 0] #calc "2.07e20/$N";',
              'D_i             D_i  [0 2 -1 0 0 0 0] #calc "%.6g/$N";' % (2.07e20*fAr))
s = s.replace('D_m             D_m  [0 2 -1 0 0 0 0] #calc "2.42e20/$N";',
              'D_m             D_m  [0 2 -1 0 0 0 0] #calc "%.6g/$N";\n' % NDm
  + 'mu_O2p          mu_O2p [-1 0 2 0 0 1 0] #calc "%.6g/$N";\n' % NmuO2p
  + 'D_O2p           D_O2p [0 2 -1 0 0 0 0] #calc "%.6g/$N";\n' % (NmuO2p*kTg)
  + 'mu_Op           mu_Op [-1 0 2 0 0 1 0] #calc "%.6g/$N";\n' % NmuOp
  + 'D_Op            D_Op [0 2 -1 0 0 0 0] #calc "%.6g/$N";\n' % (NmuOp*kTg)
  + 'mu_Om           mu_Om [-1 0 2 0 0 1 0] #calc "%.6g/$N";\n' % NmuOm
  + 'D_Om            D_Om [0 2 -1 0 0 0 0] #calc "%.6g/$N";\n' % (NmuOm*kTg)
  + 'D_O             D_O  [0 2 -1 0 0 0 0] #calc "%.6g/$N";\n' % NDO
  + 'D_O2a           D_O2a [0 2 -1 0 0 0 0] #calc "%.6g/$N";' % NDO2a)
for k in ("mu_e", "D_e", "mu_i", "D_i", "D_m", "mu_O2p"):
    assert re.search(r"(?m)^%s\s" % k, s), k


def gam(g):
    # Gamma = gamma/(2(2-gamma)) vbar n = (c/2) vbar n with diffusion off
    return g/(2 - g)


species = """species
{
    n_e // Electrons
    {
        chargeNumber    -1;
        mobility        mu_e;
        diffusivity     D_e;
        thermalVelocity temperature;
        T               T_ew;
        mass            9.1093837e-31;
    }
    n_i // Ar+
    {
        chargeNumber    1;
        mobility        mu_i;
        diffusivity     D_i;
        thermalVelocity temperature;
        T               T_gas;
        mass            6.6335209e-26;
    }
    n_O2p // O2+
    {
        chargeNumber    1;
        mobility        mu_O2p;
        diffusivity     D_O2p;
        thermalVelocity temperature;
        T               T_gas;
        mass            5.3134e-26;
    }
    n_Op // O+
    {
        chargeNumber    1;
        mobility        mu_Op;
        diffusivity     D_Op;
        thermalVelocity temperature;
        T               T_gas;
        mass            2.6567e-26;
    }
    n_Om // O-
    {
        chargeNumber    -1;
        mobility        mu_Om;
        diffusivity     D_Om;
        thermalVelocity temperature;
        T               T_gas;
        mass            2.6567e-26;
    }
    n_m // Ar* (lumped 4s), lost at every wall
    {
        chargeNumber    0;
        diffusivity     D_m;
    }
    n_O // O(3P), wall recombination probability %(gO)s
    {
        chargeNumber    0;
        diffusivity     D_O;
        thermalVelocity temperature;
        T               T_gas;
        mass            2.6567e-26;
        thermalFactor   %(cO).6g;  // gamma/(2 - gamma)
    }
    n_O2a // O2(a1Delta_g), wall quenching probability %(gA)s
    {
        chargeNumber    0;
        diffusivity     D_O2a;
        thermalVelocity temperature;
        T               T_gas;
        mass            5.3134e-26;
        thermalFactor   %(cA).6g;  // gamma/(2 - gamma)
    }
}
""" % dict(gO=opt["gammaO"], gA=opt["gammaO2a"],
           cO=gam(float(opt["gammaO"])), cA=gam(float(opt["gammaO2a"])))
i = s.index("species\n{")
s = s[:i] + species + s[s.index("\n}\n", i) + 3:]
# elastic loss with the effective neutral mass
s = s.replace("    heatConductionLymberopoulos1993 off;",
              "    heatConductionLymberopoulos1993 off;\n"
              "    elasticLoss     on;\n"
              "    neutralMass     %.6g;   // effective %.2f amu, Ar/O2 momentum-transfer weighted\n"
              % (Meff*amu, Meff))
open(pp, "w").write(s)

# ---------------------------------------------------------------- chemistry
def arr(name, reac, A, n, Ea, dE=None, note=""):
    t = "    %s  // %s\n    {\n        reaction    \"%s\";\n" % (name, note, reac)
    t += "        rate        arrhenius;\n        A           %g;\n" % A
    if n:
        t += "        n           %g;\n" % n
    t += "        Ea          %g;\n" % Ea
    if dE is not None:
        t += "        energyLoss  %g;\n" % dE
    return t + "    }\n"


def const(name, reac, k, note=""):
    return ("    %s  // %s\n    {\n        reaction    \"%s\";\n"
            "        rate        constant;\n        k           %g;\n    }\n"
            % (name, note, reac, k))


ch = os.path.join(new, "constant", "chemistryProperties")
c = open(ch).read()
c = c.replace("    Ar\n    {\n        fraction    1;\n    }",
              "    Ar\n    {\n        fraction    %g;\n    }\n"
              "    O2\n    {\n        fraction    %g;\n    }" % (xAr, xO2))
assert "O2\n" in c
R = ""
R += "    // ---- e + O2, O2(a), O, O-, O2+ [Kim06 Table 2.1-2.3; E14 Turner 2015 via Osca24]\n"
R += arr("O2ionization", "n_e + O2 -> 2n_e + n_O2p", 2.34e-15, 1.03, 12.29, 12.06, "E1")
R += arr("O2dissIon", "n_e + O2 -> 2n_e + n_Op + n_O", 1.88e-16, 1.699, 16.81, 18.73, "E2")
R += arr("O2diss1", "n_e + O2 -> n_e + 2n_O", 6.86e-15, 0, 6.29, 6.0, "E4")
R += arr("O2diss2", "n_e + O2 -> n_e + 2n_O", 3.49e-14, 0, 5.92, 8.4, "E5, O(1D) lumped to O(3P)")
R += arr("O2attach", "n_e + O2 -> n_Om + n_O", 1.07e-15, -1.391, 6.26, 0, "E6")
R += arr("O2aExc", "n_e + O2 -> n_e + n_O2a", 1.37e-15, 0, 2.14, 0.977, "E7")
R += arr("O2aDeexc", "n_e + n_O2a -> n_e + O2", 2.06e-15, 0, 1.163, -0.977, "E8")
R += arr("O2aIon", "n_e + n_O2a -> 2n_e + n_O2p", 2.34e-15, 1.03, 11.31, 11.08, "E9")
R += arr("O2aAttach", "n_e + n_O2a -> n_Om + n_O", 4.19e-15, -1.376, 5.19, 0, "E10")
R += arr("O2aDiss", "n_e + n_O2a -> n_e + 2n_O", 6.86e-15, 0, 5.31, 5.02, "E11")
R += arr("O2aDissIon", "n_e + n_O2a -> 2n_e + n_Op + n_O", 1.88e-16, 1.699, 15.83, 17.75, "E12")
R += arr("Oionization", "n_e + n_O -> 2n_e + n_Op", 9.0e-15, 0.7, 13.6, 13.6, "E13")
R += arr("Odetach", "n_e + n_Om -> 2n_e + n_O", 9.33e-14, 0.178, 3.13, 3.44, "E14a")
R += arr("O2pRecomb", "n_e + n_O2p -> 2n_O", 2.2e-14, -0.5, 0, 0, "E15")
R += "    // ---- energy-loss-only channels [Kim06 Table 2.2, 2.3]\n"
for nm, A, Ea, dE in (("O2rot", 1.87e-17, 2.9055, 0.02), ("O2vib1", 2.8e-15, 3.72, 0.19),
                      ("O2vib2", 1.28e-15, 3.67, 0.38), ("O2b", 3.24e-16, 2.218, 1.627),
                      ("O2ex1", 1.13e-15, 3.94, 4.5), ("O2dis3", 1.44e-16, 17.25, 9.97),
                      ("O2ex2", 1.13e-15, 18.35, 14.7)):
    R += arr(nm, "n_e + O2 -> n_e + O2", A, 0, Ea, dE)
for nm, A, Ea, dE in (("O1D", 4.54e-15, 2.36, 1.96), ("O1S", 7.86e-16, 4.489, 4.18),
                      ("O3Po", 2.53e-15, 17.34, 15.65), ("O5So", 9.67e-16, 9.97, 9.14),
                      ("O3So", 3.89e-15, 9.75, 9.51), ("Ohstar", 4.31e-14, 18.59, 12.0)):
    R += arr(nm, "n_e + n_O -> n_e + n_O", A, 0, Ea, dE)
R += "    // ---- heavy particles at 300 K [Kim06; LL94 Table 6; Dias23; Osca24]\n"
R += const("recO2p1", "n_Om + n_O2p -> n_O + O2", 2.6e-14, "H1")
R += const("recO2p2", "n_Om + n_O2p -> 3n_O", 2.6e-14, "H2")
R += const("recOp", "n_Om + n_Op -> 2n_O", 4.0e-14, "H3")
R += const("recArp", "n_Om + n_i -> n_O + Ar", 4.0e-14, "H4, set equal to H3")
R += const("assocDetO", "n_Om + n_O -> O2 + n_e", 1.6e-16, "H5")
R += const("detO2a", "n_Om + n_O2a -> O2 + n_O + n_e", 3.3e-17, "H6")
R += const("detO2", "n_Om + O2 -> n_O + O2 + n_e", 1.0e-18, "H7, O3 + e mapped to O + O2 + e")
R += const("ctArO2", "n_i + O2 -> n_O2p + Ar", 1.2e-17, "H8")
R += const("ctOpO2", "n_Op + O2 -> n_O2p + n_O", 2.0e-17, "H9")
R += const("ctOpO2a", "n_Op + n_O2a -> n_O2p + n_O", 2.0e-17, "H10")
R += const("ctArO", "n_i + n_O -> n_Op + Ar", 1.2e-17, "H11")
R += const("ArmO2", "n_m + O2 -> Ar + 2n_O", 2.25e-16, "H12")
R += const("ArmO", "n_m + n_O -> Ar + n_O", 4.1e-17, "H13a")
i = c.rindex("}")
c = c[:i] + R + c[i:]
open(ch, "w").write(c)

# ---------------------------------------------------------------- fields
z = os.path.join(new, "0")
ni = open(os.path.join(z, "n_i")).read()
assert "f[i] = 1e13 + 1e15*g;" in ni
ion_bc = open(os.path.join(z, "n_i")).read()
ion_bc = ion_bc[ion_bc.index("boundaryField"):]
for name, fac in (("n_i", 0.8), ("n_O2p", 0.6), ("n_Op", 0.1), ("n_Om", 0.5)):
    t = ni.replace("f[i] = 1e13 + 1e15*g;", "f[i] = %g*(1e13 + 1e15*g);" % fac)
    t = t.replace("object      n_i;", "object      %s;" % name)
    open(os.path.join(z, name), "w").write(t)
# neutrals O and O2(a): uniform start, thermal-flux wall loss
nm = open(os.path.join(z, "n_m")).read()
head = nm[:nm.index("internalField")]
for name, val in (("n_O", 1e20), ("n_O2a", 3e19)):
    t = head.replace("object      n_m;", "object      %s;" % name)
    t += """internalField   uniform %g;

boundaryField
{
    "(bottomElectrode|topElectrode|insulator|groundedWall)"
    {
        type            plasmaWallFlux;
        advection       off;
        diffusion       off;
        thermal         on;
        value           uniform %g;
    }
    axis
    {
        type            empty;
    }
    "(front|back)"
    {
        type            wedge;
    }
}
""" % (val, val)
    open(os.path.join(z, name), "w").write(t)
# electron emission by Ar+, O2+ and O+
ne = open(os.path.join(z, "n_e")).read()
assert "ions        { n_i $gammaSEE; }" in ne
ne = ne.replace("ions        { n_i $gammaSEE; }",
                "ions        { n_i %s; n_O2p %s; n_Op %s; }"
                % (opt["gammaAr"], opt["gammaO2p"], opt["gammaO2p"]))
open(os.path.join(z, "n_e"), "w").write(ne)

# ---------------------------------------------------------------- HB settings
h = os.path.join(new, "constant", "HBProperties")
t = open(h).read()
t = re.sub(r"(?m)^(\s*species\s+)\([^)]*\);", r"\g<1>( n_m n_O n_O2a );", t)
t = re.sub(r"(?m)^(\s*power\s+)[^;]+;", r"\g<1>%s;" % opt["power"], t)
t = re.sub(r"(?m)^(\s*amplitude\s+)[^;]+;", r"\g<1>%s;" % opt["amplitude"], t)
for k, v in hbedit:
    t, n = re.subn(r"(?m)^(\s*%s\s+)[^;]+;" % k, r"\g<1>%s;" % v, t)
    assert n == 1, k
open(h, "w").write(t)
print(new, "from", src, opt, hbedit, "Meff %.2f amu" % Meff)
