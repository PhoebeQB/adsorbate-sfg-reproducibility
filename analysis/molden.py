from __future__ import annotations
from pathlib import Path
from typing import Any
import re
import numpy as np

BOHR_TO_ANGSTROM = 0.529177210903
COORDINATE_ATOL_A = 1.0e-4
CARTESIAN_NORM_ATOL = 5.0e-5
ORTHOGONALITY_ATOL = 5.0e-5

_ELEMENTS = (
    "X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe "
    "Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn "
    "Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re "
    "Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm "
    "Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og"
).split()


class ModeImportNotEstimable(RuntimeError):
    """A required physical artifact is absent or explicitly unqualified."""

    def __init__(self, reason: str, message: str) -> None:
        super().__init__(message)
        self.reason = reason


def _float_token(value: str) -> float:
    return float(value.replace("D", "E").replace("d", "e"))

def _normal_symbol(value: str) -> str:
    raw = value.strip()
    if not raw:
        raise ValueError("empty atomic symbol")
    return raw[0].upper() + raw[1:].lower()

def _split_sections(text: str) -> dict[str, tuple[str, list[str]]]:
    sections: dict[str, tuple[str, list[str]]] = {}
    current: str | None = None
    for line in text.splitlines():
        match = re.match(r"^\s*\[([^\]]+)\]\s*(.*?)\s*$", line)
        if match:
            name = match.group(1).strip().upper()
            if name in sections:
                raise ValueError(f"duplicate Molden section [{name}]")
            sections[name] = (match.group(2).strip(), [])
            current = name
        elif current is not None and line.strip():
            sections[current][1].append(line.strip())
    return sections

def parse_cp2k_molden_vib(path: str | Path) -> dict[str, Any]:
    """Parse the documented CP2K/Molden vibration sections only."""

    source = Path(path)
    if not source.is_file():
        raise ModeImportNotEstimable(
            "missing_cp2k_molden_vib_artifact",
            f"MOLDEN_VIB artifact does not exist: {source}",
        )
    sections = _split_sections(source.read_text(encoding="utf-8", errors="strict"))
    required = {"MOLDEN FORMAT", "ATOMS", "FREQ", "FR-COORD", "FR-NORM-COORD"}
    missing = sorted(required - set(sections))
    if missing:
        raise ValueError(
            "file is not a supported CP2K MOLDEN_VIB artifact; missing section(s): "
            + ", ".join(f"[{item}]" for item in missing)
        )

    atom_unit = sections["ATOMS"][0].upper()
    if atom_unit in {"AU", "A.U.", "BOHR"}:
        atom_scale = BOHR_TO_ANGSTROM
    elif atom_unit in {"ANGS", "ANGSTROM", "ANGSTROMS"}:
        atom_scale = 1.0
    else:
        raise ValueError("[Atoms] must explicitly declare AU/Bohr or Angs/Angstrom")

    atoms: list[dict[str, Any]] = []
    for line in sections["ATOMS"][1]:
        fields = line.split()
        if len(fields) != 6:
            raise ValueError("each [Atoms] row must have symbol, serial, Z, x, y, z")
        symbol = _normal_symbol(fields[0])
        try:
            serial = int(fields[1])
            atomic_number = int(fields[2])
            xyz = [_float_token(item) * atom_scale for item in fields[3:6]]
        except ValueError as exc:
            raise ValueError(f"invalid [Atoms] row: {line}") from exc
        if serial <= 0 or atomic_number <= 0 or atomic_number >= len(_ELEMENTS):
            raise ValueError(f"invalid atom serial or atomic number in: {line}")
        if _ELEMENTS[atomic_number] != symbol:
            raise ValueError(f"atomic number and symbol disagree in: {line}")
        atoms.append(
            {
                "symbol": symbol,
                "serial": serial,
                "atomic_number": atomic_number,
                "position_A": xyz,
            }
        )
    if not atoms or len({item["serial"] for item in atoms}) != len(atoms):
        raise ValueError("[Atoms] must contain unique positive serials")

    fr_symbols: list[str] = []
    fr_positions: list[list[float]] = []
    for line in sections["FR-COORD"][1]:
        fields = line.split()
        if len(fields) != 4:
            raise ValueError("each [FR-COORD] row must have symbol, x, y, z")
        fr_symbols.append(_normal_symbol(fields[0]))
        try:
            fr_positions.append(
                [_float_token(item) * BOHR_TO_ANGSTROM for item in fields[1:4]]
            )
        except ValueError as exc:
            raise ValueError(f"invalid [FR-COORD] row: {line}") from exc
    if len(fr_symbols) != len(atoms):
        raise ValueError("[FR-COORD] atom count differs from [Atoms]")
    if fr_symbols != [item["symbol"] for item in atoms]:
        raise ValueError("[FR-COORD] atom order differs from [Atoms]")

    frequencies: list[float] = []
    for line in sections["FREQ"][1]:
        fields = line.split()
        if len(fields) != 1:
            raise ValueError("each [FREQ] row must contain exactly one value")
        frequencies.append(_float_token(fields[0]))
    if not frequencies or not np.all(np.isfinite(np.asarray(frequencies, dtype=float))):
        raise ValueError("[FREQ] must contain finite frequencies")

    mode_lines = sections["FR-NORM-COORD"][1]
    modes: list[Any] = []
    mode_numbers: list[int] = []
    cursor = 0
    while cursor < len(mode_lines):
        match = re.match(r"^vibration\s+(\d+)\s*$", mode_lines[cursor], re.IGNORECASE)
        if not match:
            raise ValueError("[FR-NORM-COORD] expected 'vibration N' header")
        mode_numbers.append(int(match.group(1)))
        cursor += 1
        rows: list[list[float]] = []
        for _ in atoms:
            if cursor >= len(mode_lines):
                raise ValueError("truncated [FR-NORM-COORD] mode")
            fields = mode_lines[cursor].split()
            if len(fields) != 3:
                raise ValueError("each normal-mode displacement row must contain x, y, z")
            try:
                rows.append([_float_token(item) for item in fields])
            except ValueError as exc:
                raise ValueError(f"invalid normal-mode row: {mode_lines[cursor]}") from exc
            cursor += 1
        modes.append(np.asarray(rows, dtype=float))

    if mode_numbers != list(range(1, len(mode_numbers) + 1)):
        raise ValueError("CP2K Molden vibration numbers must be sequential from 1")
    if len(modes) != len(frequencies):
        raise ValueError("[FREQ] and [FR-NORM-COORD] mode counts differ")
    mode_array = np.stack(modes)
    if not np.all(np.isfinite(mode_array)):
        raise ValueError("normal-mode displacements must be finite")
    return {
        "path": source,
        "symbols": [item["symbol"] for item in atoms],
        "serials": [int(item["serial"]) for item in atoms],
        "positions_A": np.asarray([item["position_A"] for item in atoms], dtype=float),
        "fr_positions_A": np.asarray(fr_positions, dtype=float),
        "frequencies_cm1": np.asarray(frequencies, dtype=float),
        "cartesian_displacements": mode_array,
        "source_atom_unit": atom_unit,
        "source_mode_unit": "bohr_cartesian_displacement_normalized_by_cp2k",
    }
