This script converts phreeqc database (.dat) into GEMS format (.dch/.ipm/.dbr or .json).

## Usage

```python
from phreeqc2gems import convert, make_system, validate
from phreeqc2gems.gems3k import robust_equilibrate
conv = convert("phreeqc.dat", "out/phreeqc")
sysm = make_system(conv.files["json"], ["Ca", "C", "Na", "Cl"], solids=["Calcite"], gases=["CO2(g)"],
                   T=298.15, fmt="j", grid_T=[273.15 + t for t in range(0, 101, 5)], outdir="out/sys1", name="sys1")
b = {"H": 2*55.5084 + 0.002, "O": 55.5084 + 0.036, "C": 0.012, "Ca": 0.01, "Cl": 0.1, "Na": 0.102, "Zz": 0}
eng, code, gap, settings = robust_equilibrate(sysm.lst, [b[i] for i in sysm.ics], 298.15)
print(eng.pH(), eng.speciesAmount("Calcite"))
```

Solids and gases are given by their PHREEQC name or their GEMS symbol, or by `all` (every phase made of the chosen
elements). The `<name>-symbols.csv` table gives the correspondence.

## Files written by `convert`

| File | Content |
|---|---|
| `<name>-thermofun.json` | ThermoFun database: elements, aqueous species, solids, gases, log K(T) reactions. |
| `<name>-symbols.csv` | PHREEQC name ↔ GEMS symbol (≤ 16 characters), GEMS formula, log K at 25 °C, `.dat` line. |
| `<name>-activity.json` | Detected PHREEQC activity model and its parameters. |
| `<name>-conversion.txt` | Report: counts, renamed elements, what was not converted and why, and so .. |

## ThermoFun database conventions

- G° = 0 for master species
- Others thermochemical parameters (dH, dS) are obtained through logK. I do not know it is fully reliable for an extensive set of elements. 
- Many GEMS names are shortened and hard-coded in the code. You may add some if necessary.

## Limitations

- No ion exchange or surface complexation
- Pitzer: thermodynamic data only.
- Phases are ideal.

I cannot guarantee the accuracy of the converted database.
Please do a complete benchmark to validate the database.