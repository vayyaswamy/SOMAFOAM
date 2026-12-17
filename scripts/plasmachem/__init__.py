"""plasmachem: the plasma chemistry database of SOMAFOAM (chemistry/sets) and its writers for SOMAFOAM and OpenFOAM-10.

    from plasmachem import load, list_sets, somafoam, of10
    cs = load("air_ozone_nox")                 # or load("co2_splitting", "vib")
    somafoam.write("myCase", cs, p=101325, Tg=300)
"""
from .db import load, list_sets, ChemSet, ROOT
from . import somafoam, of10, check
