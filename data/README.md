# Relative enthalpies of MoS₂

[relative_enthalpies.tsv](relative_enthalpies.tsv) contains 957 tab-separated rows from 11 potentials evaluated on the same 87 DFT-relaxed cells. A row is uniquely identified by model, pressure and phase. The DFT reference repeats across models. Small differences in the last decimal places reflect export precision.

| Column | Meaning |
|---|---|
| `Model` | Potential label from the original calculation |
| `P_GPa` | External pressure in GPa |
| `Phase` | Input structure label, either `2H`, `3R` or `3H_b` |
| `DFT_dH_eV_atom` | DFT enthalpy per atom minus the corresponding 2H value, in eV/atom |
| `dH_eV_atom` | Model enthalpy per atom minus its own 2H value, in eV/atom |

The source calculations used VASP-relaxed cells with 6, 9 and 6 atoms for 2H, 3R and 3H_b, respectively. All model evaluations use the same fixed coordinates and cell as the DFT reference at a given pressure and label. A label records the starting structure. No symmetry reassignment is attempted here.

The analysis converts the differences to meV/atom. A gap of at most 10⁻⁶ meV/atom counts as a numerical tie. A tied DFT minimum is excluded from both scores. A tied model prediction counts as a miss for a resolved DFT minimum. There are no numerical ties in this table.

This table supports recomputing the reported comparisons and figure. The original structural files, checkpoint weights and electronic-structure calculation files are outside the scope of this release. Repeating the electronic-structure calculations and model inference requires those inputs.
