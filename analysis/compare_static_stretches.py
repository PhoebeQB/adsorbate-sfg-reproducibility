"""Reproduce Table 1, using calculated gas references and fixed surface geometries (cm^-1)."""
import csv
from pathlib import Path

TABLE = Path(__file__).resolve().parents[1] / "data/tables/static-stretch-inputs.csv"


def predictions(row):
    gas_reference = float(row["gas_reference_fundamental"])
    harmonic = float(row["surface_pbe_harmonic"])
    fundamental = float(row["surface_pbe_fundamental"])
    return {
        "PBE harmonic": harmonic,
        "PBE anharmonic": fundamental,
        "Gas-scaled harmonic": harmonic * gas_reference / float(row["gas_pbe_harmonic"]),
        "Gas-frequency addition": fundamental + gas_reference - float(row["gas_pbe_fundamental"]),
        "Gas-potential replacement": float(row["surface_replaced_fundamental"]),
        "Experimental resonance": float(row["measured_sfg_resonance"]),
    }


if __name__ == "__main__":
    with TABLE.open(encoding="utf-8", newline="") as source:
        results = {row["adsorbate"]: predictions(row) for row in csv.DictReader(source)}
    print("Static stretch comparison (cm^-1)         CH3       CO")
    for method in results["CH3"]:
        print(f"{method:32s} {results['CH3'][method]:10.2f} {results['CO'][method]:8.2f}")
