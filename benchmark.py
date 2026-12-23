"""Compare ML potential and DFT enthalpy differences at matched pressures."""

import argparse
import csv
import math
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from statistics import mean

PHASES = ("2H", "3R", "3H_b")
FIELDS = ("Model", "P_GPa", "Phase", "DFT_dH_eV_atom", "dH_eV_atom")
# Numerical tolerance for converting tabulated eV/atom values to meV/atom.
EPS = 1e-6


@dataclass(frozen=True)
class Point:
    model: str
    pressure: float
    reference: dict[str, float]  # 2H-relative enthalpies, meV/atom
    prediction: dict[str, float]


def read_points(path: Path) -> list[Point]:
    """Fail on unmatched grids so every model is scored on the same task."""
    groups = defaultdict(dict)
    grids = defaultdict(set)
    references = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        missing = set(FIELDS) - set(rows.fieldnames or [])
        if missing:
            raise ValueError(f"Missing columns: {sorted(missing)}")
        for line, row in enumerate(rows, 2):
            model = (row["Model"] or "").strip()
            phase = row["Phase"]
            if not model or phase not in PHASES:
                raise ValueError(f"Line {line}: invalid model or phase")
            try:
                p = float(row["P_GPa"])
                ref = 1000 * float(row["DFT_dH_eV_atom"])
                pred = 1000 * float(row["dH_eV_atom"])
            except (TypeError, ValueError) as exc:
                raise ValueError(f"Line {line}: invalid number") from exc
            if not all(map(math.isfinite, (p, ref, pred))):
                raise ValueError(f"Line {line}: non-finite value")
            if phase == "2H" and max(abs(ref), abs(pred)) > EPS:
                raise ValueError(f"Line {line}: 2H must be the zero reference")
            if abs(references.setdefault((p, phase), ref) - ref) > EPS:
                raise ValueError(f"Line {line}: inconsistent DFT reference")
            if phase in groups[model, p]:
                raise ValueError(f"Line {line}: duplicate model, pressure and phase")
            groups[model, p][phase] = (ref, pred)
            grids[model].add(p)

    if not groups:
        raise ValueError("No data rows")
    if len({frozenset(grid) for grid in grids.values()}) != 1:
        raise ValueError("Models must use identical pressure grids")

    points = []
    for (model, p), values in sorted(groups.items()):
        if set(values) != set(PHASES):
            raise ValueError(f"{model} at {p:g} GPa: incomplete phase set")
        ref = {phase: values[phase][0] for phase in PHASES}
        pred = {phase: values[phase][1] for phase in PHASES}
        points.append(Point(model, p, ref, pred))
    return points


def minimum(values: dict[str, float]) -> tuple[str, float]:
    """Return the lowest label and its gap to the second-lowest value."""
    first, second, _ = sorted(values, key=values.get)
    gap = values[second] - values[first]
    return ("tie" if gap <= EPS else first), gap


def compare(points: list[Point], min_gap: float = 0.0) -> tuple[list, list]:
    """Score only resolved DFT minima, treating a predicted tie as a miss."""
    if not math.isfinite(min_gap) or min_gap < 0:
        raise ValueError("Minimum gap must be finite and nonnegative")
    details, summary = [], []
    errors = defaultdict(list)
    hits = defaultdict(list)
    for point in points:
        model = point.model
        winner, gap = minimum(point.reference)
        predicted, _ = minimum(point.prediction)
        keep = winner != "tie" and gap >= min_gap
        details.append(dict(model=model, pressure_GPa=point.pressure,
                            dft_min=winner, model_min=predicted,
                            dft_gap_meV_atom=round(gap, 8),
                            outcome=("excluded" if not keep else
                                     "hit" if winner == predicted else "miss")))
        if keep:
            hits[model].append(winner == predicted)
            for phase in PHASES[1:]:  # 2H is identically zero by construction.
                errors[model].append(abs(point.prediction[phase] - point.reference[phase]))
    if not hits:
        raise ValueError("No resolved DFT minima remain at this gap threshold")
    for model in sorted(hits):
        summary.append(dict(model=model, hits=sum(hits[model]),
                            pressures=len(hits[model]),
                            mae_meV_atom=round(mean(errors[model]), 6)))
    return summary, details


def write_table(path: Path, rows: list[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Tab-separated relative enthalpies")
    parser.add_argument("--out", type=Path, default=Path("results"))
    parser.add_argument("--min-gap", type=float, default=0.0,
                        help="Minimum DFT gap in meV/atom for both metrics")
    args = parser.parse_args()
    try:
        summary, details = compare(read_points(args.input), args.min_gap)
        args.out.mkdir(exist_ok=True, parents=True)
        for name, rows in [("summary.tsv", summary), ("by_pressure.tsv", details)]:
            if (args.out / name).resolve() == args.input.resolve():
                raise ValueError("Choose an output folder separate from the input table")
            write_table(args.out / name, rows)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    print("Model                  DFT minimum     MAE (meV/atom)")
    for row in summary:
        rate = f"{row['hits']}/{row['pressures']}"
        print(f"{row['model']:<23}{rate:<16}{row['mae_meV_atom']:.2f}")


if __name__ == "__main__":
    main()
