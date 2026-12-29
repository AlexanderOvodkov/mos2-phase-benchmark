# MoS₂ phase stability under pressure

**Does a lower error in relative enthalpy mean a model chooses the right phase more often?**

I compared 11 machine learning interatomic potentials (MLIPs) against density functional theory (DFT) on 87 fixed geometries. I choose 3 most stable phases of MoS2 and made DFT relaxations for them from 0 GPa up to 100GPa. After that I counted enthalpy by different MLIPs to understand which of them is the best for my task.

**PET-OAM-XL matched the DFT minimum at 24 of 29 pressures.** MatterSim-1M had the smallest mean absolute error in relative enthalpy, 12.87 meV/atom, but selected the same structure at every pressure. That choice agreed with DFT at 14 of 29 pressures.

![Each column compares the lowest-enthalpy structure at a fixed pressure. DFT changes from 2H to 3R to 3H_b. PET-OAM-XL agrees 24 times and MatterSim-1M agrees 14 times.](figures/phase_choices.png)

## Reproduce the comparison

Run these commands from the repository root with Python 3.10 or later. The analysis uses only the standard library and the [included table](data/relative_enthalpies.tsv).

```bash
python3 benchmark.py data/relative_enthalpies.tsv
python3 -m unittest discover -s tests -v
```

Open `results/summary.tsv` for model scores or `results/by_pressure.tsv` for the individual predictions, DFT minima and gaps. To install the optional dependencies and regenerate the figure, run the following in a virtual environment.

```bash
python3 -m pip install -r requirements.txt
python3 plot.py
```

## A closer look at 10 GPa

These are per-atom enthalpy differences relative to 2H, in meV/atom. The lowest value in each row determines the prediction.

| Method | 2H | 3R | 3H_b | Minimum |
|---|---:|---:|---:|---|
| DFT | 0.00 | **−6.81** | +4.50 | 3R |
| PET-OAM-XL | 0.00 | **−1.15** | +3.98 | 3R |
| MatterSim-1M | 0.00 | −1.78 | **−9.87** | 3H_b |

Both models place 3R below 2H. Only PET-OAM-XL also puts 3R below the third candidate. That distinction is easy to miss if we look at just one energy difference.

## How the scores work

Each potential evaluates a single point on each DFT-relaxed cell. For a cell with energy $E$, volume $V$ and $N$ atoms at external pressure $P$, the per-atom enthalpy is $h=(E+PV)/N$. I subtract the 2H value separately for each model and for DFT at the same pressure.

- **Minimum agreement** counts pressures where the predicted lowest-enthalpy label matches DFT. The other two labels can appear in either order.
- **Mean absolute error (MAE)** averages the absolute errors of the 3R and 3H_b differences over 29 pressures. The 58 terms exclude the identically zero 2H reference.

Each sampled pressure gets equal weight. The denser sampling from 10 to 20 GPa therefore contributes more per GPa. The three names are dataset labels. The calculation does not establish exact transition pressures, finite-temperature stability or the lowest phase beyond these three candidates.

### Sensitivity to small DFT gaps

At 0 and 30 GPa, the two lowest DFT enthalpies differ by less than 1 meV/atom. To exclude both points from both scores, run

```bash
python3 benchmark.py data/relative_enthalpies.tsv --min-gap 1 --out results/gap1
```

PET-OAM-XL then agrees at **23/27** points and MatterSim-1M at **14/27**. The 1 meV/atom cutoff is a sensitivity check. It does not estimate DFT uncertainty.

## Code and data

- [benchmark.py](benchmark.py) validates pressure grids, checks DFT consistency and computes the two metrics.
- [ase_scoring.py](ase_scoring.py) adapts the original single-point workflow to any compatible ASE energy calculator. It takes the DFT cell enthalpy including the pressure term.
- [Data notes](data/README.md) document units, numerical ties and the limits of reproducibility.
- [Tests](tests) cover pressure matching, enthalpy normalization, ties and the reported results. Two optional checks require ASE.

The results come from my undergraduate research at the Moscow Institute of Physics and Technology.
