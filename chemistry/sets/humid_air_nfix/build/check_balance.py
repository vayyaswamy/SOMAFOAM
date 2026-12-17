"""Element- and charge-balance check for the humid-air add-on (and any mechanism file in the same format).
Compositions: the 26 dry-air species of chemistry/mechanism.csv (hard-coded below, identical to
chemistry/check_balance.py) plus every species listed in species.csv.
Usage: python check_balance.py species.csv file1.csv [file2.csv ...]
liquid_reactions.csv is accepted too: the suffix aq is stripped and LIQ below adds the aqueous-only anions.
Also reports species used in the files that are neither dry-set species nor listed in species.csv,
and new species that are listed but never used."""
import csv, sys

DRY = {'electron': ({}, -1), 'N2p': ({'N': 2}, 1), 'O2p': ({'O': 2}, 1), 'N4p': ({'N': 4}, 1), 'O4p': ({'O': 4}, 1),
       'O2pN2': ({'O': 2, 'N': 2}, 1), 'Om': ({'O': 1}, -1), 'O2m': ({'O': 2}, -1), 'O3m': ({'O': 3}, -1), 'O4m': ({'O': 4}, -1),
       'N2': ({'N': 2}, 0), 'O2': ({'O': 2}, 0), 'O': ({'O': 1}, 0), 'O1D': ({'O': 1}, 0), 'O2a': ({'O': 2}, 0), 'O2b': ({'O': 2}, 0),
       'N2A': ({'N': 2}, 0), 'N2B': ({'N': 2}, 0), 'N2ap': ({'N': 2}, 0), 'N2C': ({'N': 2}, 0), 'N': ({'N': 1}, 0), 'N2D': ({'N': 1}, 0),
       'NO': ({'N': 1, 'O': 1}, 0), 'NO2': ({'N': 1, 'O': 2}, 0), 'NO3': ({'N': 1, 'O': 3}, 0), 'N2O': ({'N': 2, 'O': 1}, 0),
       'N2O5': ({'N': 2, 'O': 5}, 0), 'O3': ({'O': 3}, 0), 'M': ({}, 0)}


# aqueous-only species used in liquid_reactions.csv (names carry the suffix 'aq', stripped before lookup)
LIQ = {'NO2m': ({'N': 1, 'O': 2}, -1), 'NO3m': ({'N': 1, 'O': 3}, -1), 'ONOOH': ({'H': 1, 'N': 1, 'O': 3}, 0),
       'ONOOm': ({'N': 1, 'O': 3}, -1), 'O2NO2m': ({'N': 1, 'O': 4}, -1)}


def load_species(fn):
    comp = {}
    for r in csv.DictReader(open(fn)):
        el = {}
        for tok in r['composition'].split():
            e, n = tok.split(':'); el[e] = el.get(e, 0) + int(n)
        comp[r['name']] = (el, int(r['charge']))
    return comp


def main():
    new = load_species(sys.argv[1])
    clash = set(new) & set(DRY)
    if clash:
        print('WARNING species.csv duplicates dry-set species:', sorted(clash))
    comp = dict(DRY); comp.update(new); comp.update(LIQ)
    used = set(); bad = 0; total = 0; unknown = set()
    for fn in sys.argv[2:]:
        nb = 0; n = 0
        for r in csv.DictReader(open(fn)):
            n += 1
            lhs, rhs = r['reaction'].split(' -> ')
            sides = []
            for side in (lhs, rhs):
                el = {}; q = 0
                for s in side.split(' + '):
                    s = s.strip()
                    if s.endswith('aq'):
                        s = s[:-2]
                    used.add(s)
                    if s not in comp:
                        unknown.add(s); continue
                    d, c = comp[s]; q += c
                    for k, v in d.items(): el[k] = el.get(k, 0) + v
                sides.append((el, q))
            if sides[0] != sides[1]:
                nb += 1; print('UNBALANCED', fn, r['id'], r['reaction'], sides[0], sides[1])
        print('%s: %d rows, %d unbalanced' % (fn, n, nb)); bad += nb; total += n
    print('TOTAL rows %d, unbalanced %d' % (total, bad))
    print('unknown species:', sorted(unknown) if unknown else 'none')
    print('new species used:', sorted((used - set(DRY)) & set(new)), len((used - set(DRY)) & set(new)))
    print('listed in species.csv but unused:', sorted(set(new) - used) or 'none')
    print('aqueous-only species used:', sorted(used & set(LIQ)))
    print('dry-set species touched by the add-on:', sorted(used & (set(DRY) - {'M'})))
    sys.exit(1 if bad or unknown else 0)


if __name__ == '__main__':
    main()
