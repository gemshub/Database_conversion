import json
import math
import os
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from phreeqc2gems import chem                                     # noqa: E402
from phreeqc2gems.datparser import parse_equation, read_dat, match_option   # noqa: E402
from phreeqc2gems.thermofun_db import convert, logk_coeffs, logk_eval      # noqa: E402


def test_equations():
    assert parse_equation("2 H2O = O2 + 4 H+ + 4 e-") == ([(2.0, "H2O")], [(1.0, "O2"), (4.0, "H+"), (4.0, "e-")])
    assert parse_equation("Ca++ + SO4-- = CaSO4") == ([(1.0, "Ca+2"), (1.0, "SO4-2")], [(1.0, "CaSO4")])
    assert parse_equation("FeOH+ + H+ = Fe+2 + H2O")[0] == [(1.0, "FeOH+"), (1.0, "H+")]
    assert parse_equation("+1.0000CO3-2 +1.0000CH4 +1.0000Hg+2 = CH3HgHCO3")[0] == \
        [(1.0, "CO3-2"), (1.0, "CH4"), (1.0, "Hg+2")]
    assert parse_equation("-4.0000H+ +1.0000Am+3 = X")[0] == [(-4.0, "H+"), (1.0, "Am+3")]
    lhs, _ = parse_equation("K2.6Al2.6Si5.4O16 :5H2O = 2.6K+")
    assert lhs[0][1] == "K2.6Al2.6Si5.4O16:5H2O"
    assert parse_equation("Fe+2 = Fe+3 + e-")[1] == [(1.0, "Fe+3"), (1.0, "e-")]
    assert parse_equation("Na+1 + Cl-1 = NaCl")[0] == [(1.0, "Na+"), (1.0, "Cl-")]


def test_composition():
    assert chem.composition("CaSO4:2H2O") == ({"Ca": 1, "S": 1, "O": 6, "H": 4}, 0.0)
    assert chem.composition("(UO2)2(OH)2+2") == ({"U": 2, "O": 6, "H": 2}, 2.0)
    assert chem.composition("Ca0.5(CO3)0.5")[0] == {"Ca": 0.5, "C": 0.5, "O": 1.5}
    assert chem.composition("Cu(Two_picoline)2+2")[0] == {"Cu": 1, "Two_picoline": 2}
    assert chem.composition("e-") == ({}, -1.0)
    assert chem.composition("SO4--") == ({"S": 1, "O": 4}, -2.0)


def test_gems_formula_and_symbols():
    icmap = chem.ic_symbols(["Ca", "Edta", "Two_picoline", "Dom_a", "Dom_b"])
    assert icmap["Edta"] == "Edt" and icmap["Ca"] == "Ca" and len(set(icmap.values())) == 5
    assert all(len(v) <= 6 for v in icmap.values())
    f = chem.gems_formula("CaSO4:2H2O", icmap)
    assert f == "CaSO4(H2O)2"
    assert chem.gems_formula("Ca(Edta)-2", icmap) == "Ca(Edt)-2"
    assert chem.gems_formula("CaCO3", icmap, neutral_aqueous=True) == "CaCO3@"
    assert chem.gems_composition("Ca(HCO3)+") == ({"Ca": 1, "H": 1, "C": 1, "O": 3}, 1.0)
    s = chem.gems_symbol("Ca6(Al(OH)6)2(SO4)3:26H2O(cr)", "solid", icmap)
    assert len(s) <= 16
    assert chem.uniquify(["A", "A", "A@"]) == ["A", "A_2", "A@"]


def test_options():
    assert match_option("-analyt", ["analytical_expression", "a_e"]) == "analytical_expression"
    assert match_option("-a", ["analytical_expression", "a_e"]) is None
    assert match_option("log_k", ["log_k", "logk"]) == "log_k"
    assert match_option("log", ["log_k"]) is None


DAT = """
SOLUTION_MASTER_SPECIES
H        H3O+   -1.0     H               1.008
H(1)     H3O+   -1.0     0
E        e-      0.0     0.0             0.0
O        H2O     0.0     O               16.00
Ca       Ca+2    0.0     Ca              40.08
C        CO3-2   2.0     HCO3            12.0111
Na       Na+     0.0     Na              22.9898
Cl       Cl-     0.0     Cl              35.453
SOLUTION_SPECIES
H3O+ = H3O+ ; log_k 0
e- = e-
    log_k 0
H2O = H2O
    log_k 0
Ca+2 = Ca+2 ; -gamma 5.0 0.165
CO3-2 = CO3-2
Na+ = Na+
Cl- = Cl-
CO3-2 + H3O+ = HCO3- + H2O
    log_k 10.329
    -delta_h -3.561 kcal
CO3-2 + 2 H3O+ = CO2 + 3 H2O
    -log_k 16.681
    -analyt 464.1965 0.09344813 -26986.16 -165.75951 2248628.9
Ca+2 + CO3-2 = CaCO3
    log_k 3.0
Ca+2 + CO3-2 = CaCO3
    log_k 3.224
    delta_h 3.545 kcal
PHASES
Calcite
    CaCO3 = CO3-2 + Ca+2
    log_k -8.48
    delta_h -2.297 kcal
    -Vm 36.9 cm3/mol
CO2(g)
    CO2 + 3 H2O = CO3-2 + 2 H3O+
    log_k -18.149
co2(G)
    CO2 + 3 H2O = CO3-2 + 2 H3O+
    log_k -18.0
References
END
"""


def test_read_and_convert():
    d = tempfile.mkdtemp()
    p = os.path.join(d, "mini.dat")
    open(p, "w").write(DAT)
    db = read_dat(p)
    assert db.species["CaCO3"].logk.log_k == 3.224
    assert abs(db.species["HCO3-"].logk.delta_h - (-3.561 * 4.184)) < 1e-12
    assert db.species["CO2"].logk.analytic[0] == 464.1965
    assert db.species["Ca+2"].gamma == [5.0, 0.165]
    assert db.phases["Calcite"].vm == 36.9
    assert "References" not in db.phases
    assert "CO2(g)" not in db.phases and db.phases["co2(G)"].logk.log_k == -18.0
    assert db.activity_model == "wateq"
    conv = convert(p, d, name="mini")
    js = json.load(open(conv.files["json"], encoding="utf-8"))
    syms = {s["symbol"] for s in js["substances"]}
    assert {"H+", "H2O@", "CaCO3@", "CO2@", "Calcite", "co2"} <= syms
    for r in js["reactions"]:
        assert len({t["symbol"] for t in r["reactants"]}) == len(r["reactants"])
    assert conv.counts["gases"] == 1 and conv.counts["solids"] == 1
    c, _ = logk_coeffs(db.species["HCO3-"].logk, db.named)
    T = 323.15
    ref = 10.329 - (-3.561 * 4.184 * 1000) / (8.3147 * math.log(10)) * (1 / T - 1 / 298.15)
    assert abs(logk_eval(c, T) - ref) < 1e-10


if __name__ == "__main__":
    for k, f in list(globals().items()):
        if k.startswith("test_"):
            f()
            print("ok", k)
