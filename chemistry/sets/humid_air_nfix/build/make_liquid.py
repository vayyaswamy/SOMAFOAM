"""Write liquid_transfer.csv and liquid_reactions.csv.
Henry constants: Sander 2015 ACP 15 4399 (Table 6, first-listed value), converted to the dimensionless
liquid/gas concentration ratio Hcc = Hcp R T at 300 K; mass accommodation from IUPAC Vol. VI (Ammann et al. 2013).
Liquid reactions: Lietz & Kushner 2016 J. Phys. D 49 425204 Table 2 with the 2017 corrigendum (50 119501).
Rate units in the paper are cm3 s-1 (two-body), cm6 s-1, cm9 s-1 or s-1; converted here to M^(1-n) s-1."""
import csv, math
R = 8.314462618
NA_CM3 = 6.02214076e20   # molecules cm-3 per mol L-1

# species, Hcp298 (mol m-3 Pa-1), B = dlnHcp/d(1/T) (K, 0 if not given), Sander type/ref, gamma, gamma source, LK 2016 value, notes
H = [
 ("O3", 1.0e-4, 2800, "L, Sander et al. 2011", ">1e-3 (lower bound)", "IUPAC VI A1.1 (alpha_b, 298 K)", 3.00e-1, ""),
 ("NO", 1.9e-5, 1600, "L, Warneck & Williams 2012", "", "no value on water in IUPAC VI", 4.40e-2, "Uptake is solubility limited; use gamma = 1 with Henry saturation, or a small value; no evaluated alpha."),
 ("NO2", 9.9e-5, 0, "L, Warneck & Williams 2012", "2e-2", "IUPAC VI A1.3 (alpha_b, 273-298 K, +-0.7 in log10)", 2.80e-1, "Second listed L value 1.2e-4, B = 2400 gives Hcc = 0.285. Uptake limited by solubility and slow 2NO2 + H2O hydrolysis."),
 ("N2O3", 5.9e-3, 0, "L, Schwartz & White 1981", "", "no value in IUPAC VI", 6.00e2, "CONFLICT: Lietz & Kushner 600 matches Komiyama & Inoue 1978 (M, 2.5e-1 mol m-3 Pa-1, Hcc ~620), 41x higher."),
 ("N2O4", 1.4e-2, 0, "L, Schwartz & White 1981", "", "no value in IUPAC VI", 3.69e1, ""),
 ("N2O5", 2.1e-2, 3400, "T, Fried et al. 1994 (extrapolated from 230 and 273 K)", "0.0109", "IUPAC VI A1.5, gamma = 2.7e-5 exp(1800/T) at 300 K", 4.85e1, "Sander also lists an effective value of infinity (fast hydrolysis); IUPAC states alpha_b at 298 K is likely >= 0.03."),
 ("HNO2", 4.8e-1, 4800, "L, Schwartz & White 1981 (intrinsic, undissociated)", "0.05", "IUPAC VI A1.7 (alpha_b, 273-300 K)", 1.15e3, "pKa ~3.3; effective solubility rises at pH > 3 (IUPAC VI gives H* with the dissociation term)."),
 ("HNO3", 8.8e2, 0, "V, Durham et al. 1981 (intrinsic)", "0.082", "IUPAC VI A1.8, alpha_b = 7.5e-5 exp(2100/T) at 300 K", 4.80e6, "CONFLICT x2.2: Lietz & Kushner match Sander's second entry (Lelieveld & Crutzen 1991, 2.1e3, B = 8700, Hcc 4.4e6). Fully dissociated in water, so uptake is effectively irreversible."),
 ("H2O2", 9.1e2, 6600, "L, Warneck & Williams 2012", "0.062", "IUPAC VI A1.2, alpha_b = 1.3e-6 exp(3230/T) (fit 260-292 K, extrapolated)", 1.92e6, ""),
 ("OH", 3.8e-1, 0, "L, Sander et al. 2011", ">0.1 (lower bound)", "IUPAC VI A1.17 (275-310 K)", 6.20e2, "Hanson 1992 (T) 2.9e-1, B = 4300 gives Hcc 662. Reacts in the interface; Henry saturation never reached."),
 ("HO2", 6.8, 0, "L, Sander et al. 2011 (intrinsic)", ">0.5 (lower bound)", "IUPAC VI A1.20 (270-300 K)", 1.32e5, "CONFLICT x7.8: Lietz & Kushner match Regimbal & Mozurkewich 1997 (R, 57, Hcc ~1.4e5). pKa ~4.7, so effective solubility is higher at neutral pH."),
 ("NO3", 3.8e-4, 0, "L, Sander et al. 2011", "1.3e-2", "IUPAC VI A1.4 (273 K)", 4.15e1, "CONFLICT x44: Lietz & Kushner match Thomas et al. 1998 (M, 1.8e-2, Hcc ~45). Kolb et al. 2010 quote alpha > 0.04."),
 ("HO2NO2", 3.9e-1, 8400, "L, Leu & Zhang 1999", "", "no value on water in IUPAC VI", 2.99e5, "CONFLICT x366: Lietz & Kushner match Regimbal & Mozurkewich 1997 (T, 1.2e2, B = 6900). Amels 1996 (M) gives 39."),
 ("N2O", 2.4e-4, 2700, "L, Warneck & Williams 2012", "", "", 5.99e-1, ""),
 ("H2", 7.8e-6, 530, "L, Fernandez-Prini et al. 2003", "", "", 1.80e-2, ""),
 ("H", 2.6e-6, 0, "L, Sander et al. 2011", "", "", 6.48e3, "Lietz & Kushner Table 1 prints 6.48e3; the digits equal Sander's 6.48e-3, so the paper value is almost certainly an exponent typo."),
 ("O2", 1.2e-5, 1700, "L, Warneck & Williams 2012", "", "", 3.24e-2, ""),
 ("N2", 6.4e-6, 1600, "L, Warneck & Williams 2012", "", "", 1.60e-2, ""),
]
with open("liquid_transfer.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["species", "henry_dimensionless_300K", "henry_temperature_coefficient", "uptake_coefficient_gamma", "source", "notes"])
    for sp, hcp, B, typ, g, gsrc, lk, no in H:
        hcp300 = hcp * math.exp(B * (1 / 300.0 - 1 / 298.15))
        hcc = hcp300 * R * 300.0
        src = "Sander 2015 ACP 15 4399 doi:10.5194/acp-15-4399-2015 Table 6 (%s)" % typ
        if gsrc:
            src += "; gamma: %s, Ammann et al. 2013 ACP 13 8045 doi:10.5194/acp-13-8045-2013" % gsrc if "IUPAC" in gsrc else "; gamma: " + gsrc
        note = ("Hcc = Hcp R T, Hcp(300) = %.3g mol m-3 Pa-1. henry_temperature_coefficient is B = dln(Hcp)/d(1/T) in K (Hcp = Hcp298 exp[B(1/T - 1/298.15)]); Hcc(T) = Hcp(T) R T. "
                "Lietz & Kushner 2016 Table 1 value %.3g. " % (hcp300, lk)) + no
        w.writerow([sp, "%.3g" % hcc, "%g" % B if B else "", g, src, note.strip()])

LK = "Lietz & Kushner 2016 J. Phys. D 49 425204 Table 2"
LKC = "Lietz & Kushner 2017 J. Phys. D 50 119501 (corrigendum)"
# id-less list: reaction, k (paper units), order (number of reactant molecules incl. H2O), source, notes
L = [
 ("H2Oaq + H2Oaq -> H3Opaq + OHmaq", 3.02e-32, 2, LKC, "Replaces three water-equilibrium rows of the 2016 table. The corrigendum prints the unit as s-1; the value is consistent with cm3 s-1 and Kw = 1e-14."),
 ("H3Opaq + OHmaq -> H2Oaq + H2Oaq", 5e-15, 2, LKC, "Corrigendum value; printed unit s-1, read as cm3 s-1 (footnote b, set faster than other reactions)."),
 ("HNO2aq + H2Oaq -> H3Opaq + NO2maq", 5e-15, 2, LK + " (acid dissociation, footnote b)", "Effectively instantaneous; HNO2 pKa ~3.3."),
 ("H3Opaq + NO2maq -> HNO2aq + H2Oaq", 6.81e-10, 2, LK + " (footnote d, from reverse rate and pKa)", "PRODUCTS CORRECTED: the table prints H + HO2 + H2O, which is not nitrogen-balanced. The rate with the forward 5e-15 gives Ka = 4.1e-4 M (pKa 3.39), i.e. the reverse of HNO2 dissociation, so HNO2 + H2O is used."),
 ("HNO3aq + H2Oaq -> H3Opaq + NO3maq", 3e-18, 2, LK + " (ref [33] there, footnote d)", ""),
 ("H3Opaq + NO3maq -> HNO3aq + H2Oaq", 7e-16, 2, LK + " (footnote d)", "With the forward rate this gives pKa ~0.6, weaker than real HNO3 (pKa about -1.4); harmless for pH > 2."),
 ("ONOOHaq + H2Oaq -> H3Opaq + ONOOmaq", 5e-15, 2, LK + " (footnote b)", ""),
 ("ONOOmaq + H3Opaq -> H2Oaq + ONOOHaq", 1.75e-6, 2, LK + " (footnote d)", "Gives pKa 6.8 with the forward rate."),
 ("HO2aq + H2Oaq -> H3Opaq + O2maq", 1.43e-17, 2, LK + " (footnote d)", "Gives pKa 4.8 with the reverse rate."),
 ("H3Opaq + O2maq -> HO2aq + H2Oaq", 5e-11, 2, LK + " (footnote b)", ""),
 ("HO2NO2aq + H2Oaq -> H3Opaq + O2NO2maq", 5e-15, 2, LK + " (footnote b)", ""),
 ("O2NO2maq + H3Opaq -> HO2NO2aq + H2Oaq", 1.05e-7, 2, LK + " (footnote d)", "Gives pKa 5.6."),
 ("OHaq + NO2maq -> OHmaq + NO2aq", 1.7e-11, 2, LK + " (ref [29] there)", ""),
 ("Haq + NO2maq -> NOaq + OHmaq", 2e-12, 2, LK, ""),
 ("O2maq + NOaq -> NO3maq", 6e-12, 2, LK, ""),
 ("NO2aq + NO2aq + H2Oaq + H2Oaq -> H3Opaq + NO3maq + HNO2aq", 1.26e-56, 4, LK + " (cm9 s-1)", "NO2 hydrolysis, main liquid source of NO3- and NO2- from dissolved NO2."),
 ("NOaq + NOaq + O2aq -> NO2aq + NO2aq", 6.28e-36, 3, LK + " (cm6 s-1)", "The table lists the same reaction a second time as O2 + NO + NO at 7.7e-36 cm6 s-1; use only one."),
 ("NOaq + NO2aq + H2Oaq -> HNO2aq + HNO2aq", 5.55e-34, 3, LK + " (cm6 s-1)", "Main liquid NO2- source from dissolved NO + NO2 (via N2O3)."),
 ("NO3aq + H2Oaq -> HNO3aq + OHaq", 4.8e-14, 2, LK, ""),
 ("NOaq + HO2aq -> HNO3aq", 5.33e-12, 2, LK, "The table also gives NO + HO2 -> ONOOH at the same rate; the two together may double-count."),
 ("NO2aq + Haq -> HNO2aq", 1.67e-11, 2, LK, ""),
 ("OHaq + NOaq -> HNO2aq", 3.3e-11, 2, LK + " (ref [33] there)", ""),
 ("OHaq + NO2aq -> HNO3aq", 2e-11, 2, LK + " (ref [33] there)", ""),
 ("OHaq + HNO3aq -> NO3aq + H2Oaq", 2.17e-13, 2, LK, ""),
 ("Haq + HNO2aq -> NOaq + H2Oaq", 7.5e-13, 2, LK, ""),
 ("N2O3aq + H2Oaq -> HNO2aq + HNO2aq", 1.93e-17, 2, LK + " (footnote c, by analogy to gas phase)", "With [H2O] = 3.3e22 cm-3 this is 6.4e5 s-1."),
 ("N2O4aq + H2Oaq -> HNO2aq + HNO3aq", 1.33e-18, 2, LK + " (footnote c)", ""),
 ("N2O5aq + H2Oaq -> NO2aq + NO3aq + H2Oaq", 1.4e-19, 2, LK + " (footnote c)", ""),
 ("N2O5aq + H2Oaq -> HNO3aq + HNO3aq", 2e-21, 2, LK + " (footnote c)", ""),
 ("N2O5aq + H2Oaq -> ONOOHaq + ONOOHaq", 2e-21, 2, LK + " (footnote c)", ""),
 ("NO2maq + O3aq -> NO3maq + O2aq", 6.15e-16, 2, LK, "Converts nitrite to nitrate in ozone-rich (low-NOx) operation."),
 ("NOaq + HO2aq -> ONOOHaq", 5.33e-12, 2, LK, "See NO + HO2 -> HNO3 above."),
 ("NO2aq + OHaq -> ONOOHaq", 1.99e-11, 2, LK + " (ref [10] there)", ""),
 ("H2O2aq + NO2maq + H3Opaq -> ONOOHaq + H2Oaq + H2Oaq", 3.04e-39, 3, LK + " (cm6 s-1, ref [10] there)", "Acid-catalysed nitrite + H2O2 route to peroxynitrous acid; dominant nitrite sink in acidic PAW (pH < 3.5)."),
 ("ONOOHaq + H2Oaq -> H3Opaq + NO3maq", 2.9e-23, 2, LKC + "; value from 2016 Table 2", "Isomerisation to nitrate; reaction corrected by the corrigendum (2016 table printed H3O + NO3-)."),
 ("ONOOHaq + H2Oaq -> OHaq + NO2aq + H2Oaq", 1.24e-23, 2, LK + " (ref [10] there)", "Homolysis; with the previous row the ONOOH lifetime is ~0.7 s."),
 ("NOaq + O2maq -> ONOOmaq", 7.14e-12, 2, LK + " (ref [10] there)", ""),
 ("O2NO2maq -> NO2maq + O2aq", 1.0, 1, LK + " (s-1)", ""),
 ("HO2NO2aq + HNO2aq -> HNO3aq + HNO3aq", 1.99e-20, 2, LK, ""),
 ("HO2NO2aq -> HNO2aq + O2aq", 7e-4, 1, LK + " (s-1)", ""),
 ("HO2NO2aq -> HO2aq + NO2aq", 4.6e-3, 1, LK + " (s-1)", ""),
 ("OHaq + OHaq -> H2O2aq", 1.7e-11, 2, LK + " (ref [28] there)", "Main liquid H2O2 source besides gas-phase uptake."),
 ("OHaq + H2O2aq -> HO2aq + H2Oaq", 1e-13, 2, LK, ""),
 ("OHaq + HO2aq -> O2aq + H2Oaq", 2e-11, 2, LK, ""),
]
with open("liquid_reactions.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["id", "reaction", "k_paper", "k_paper_units", "k_molar", "k_molar_units", "source", "status", "notes"])
    for i, (rx, k, n, src, no) in enumerate(L, 1):
        if n == 1:
            km, u, um = k, "s-1", "s-1"
        else:
            km = k * NA_CM3 ** (n - 1)
            u = {2: "cm3 s-1", 3: "cm6 s-1", 4: "cm9 s-1"}[n]
            um = {2: "M-1 s-1", 3: "M-2 s-1", 4: "M-3 s-1"}[n]
        w.writerow(["L%03d" % i, rx, "%.3g" % k, u, "%.3g" % km, um, src, "V", no])
print(len(H), "transfer rows,", len(L), "liquid reactions")
