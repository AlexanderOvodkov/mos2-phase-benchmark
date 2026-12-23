"""Generate relative enthalpies on fixed geometries with an ASE calculator.

Adapted from the single-point evaluator used for the MoS2 benchmark.
The caller supplies one set of structures and a configured calculator.
"""

from collections.abc import Mapping
from dataclasses import dataclass
from math import isfinite

from ase import Atoms
from ase.calculators.calculator import BaseCalculator
from ase.units import GPa

from benchmark import PHASES


@dataclass(frozen=True)
class ReferenceCell:
    atoms: Atoms
    dft_enthalpy_eV: float  # Per cell, including PV exactly once.


def score_pressure(
    model: str,
    calculator: BaseCalculator,
    pressure_GPa: float,
    cells: Mapping[str, ReferenceCell],
) -> list[dict]:
    """Evaluate one pressure, using each cell's own volume and atom count."""
    if set(cells) != set(PHASES):
        raise ValueError(f"Expected exactly {PHASES}")
    if not isfinite(pressure_GPa):
        raise ValueError("Invalid pressure")

    ref, pred = {}, {}
    for phase in PHASES:
        cell = cells[phase]
        atoms = cell.atoms.copy()
        symbols = atoms.get_chemical_symbols()
        if set(symbols) != {"Mo", "S"} or symbols.count("S") != 2 * symbols.count("Mo"):
            raise ValueError(f"Incorrect stoichiometry for {phase}")
        if not atoms.pbc.all() or atoms.cell.rank != 3:
            raise ValueError(f"{phase} needs a periodic 3D cell")
        volume = atoms.get_volume()
        if not isfinite(volume) or volume <= 0:
            raise ValueError(f"Invalid volume for {phase}")

        atoms.calc = calculator
        energy = atoms.get_potential_energy(apply_constraint=False)
        if not all(map(isfinite, (energy, cell.dft_enthalpy_eV))):
            raise ValueError(f"Non-finite energy or enthalpy for {phase}")
        # ASE's GPa converts the pressure to eV/Å³.
        pred[phase] = (energy + pressure_GPa * GPa * volume) / len(atoms)
        ref[phase] = cell.dft_enthalpy_eV / len(atoms)

    return [
        dict(Model=model, P_GPa=pressure_GPa, Phase=phase,
             DFT_dH_eV_atom=ref[phase] - ref["2H"],
             dH_eV_atom=pred[phase] - pred["2H"])
        for phase in PHASES
    ]
