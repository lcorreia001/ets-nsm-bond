# ETS/NSM bond model

Software and data of the paper "Bond behaviour of FRP bars applied according to a hybrid ETS/NSM technique: local bond laws, analytical model and parametric study" (L. Correia, J.A.O. Barros, in preparation). The results are preliminary until the paper is published.

## Contents

| Folder | Contents | Paper |
|---|---|---|
| `model/` | `ets_nsm.py`: finite element model with shear deformation of the bar (`G_LT=None` neglects it); options `tangent`/`r`: rounded transition between the NSM and ETS segments, `beta`: strength of the bar in the transition; `bend_assumptions.py`: variant with other assumptions at the bend; `laws.py` and `bond_law_coefficients.json`: NSM and ETS bond laws | Sections 2 and 3.2 |
| `calibration/` | `pullout.py`: straight bar; `fit_nsm.py`, `fit_ets.py`: fitting of the bond laws (`--loso`: leave-one-study-out validation); `additional_ets_checks.py`: ETS law compared with tests that were not used in the paper | Section 3.2 |
| `parametric/` | `run_campaign.py`: parametric study; `sobol_indices.py`: sensitivity analysis; `common_equation.py`: simplified equation of the paper, valid for strengths of the bend between 60% and 100% (`--fit` repeats the calibration); `bend_strength_checks.py`: analyses with five strengths of the bend; `design_equations.py`: earlier regressions, independent for each strength (Annex G); `simplified_equations_check.py`: 1,000 random cases for the fit and the check; `bend_assumptions_study.py`: influence of the assumptions at the bend; `contour_maps.py`, `contour_maps_supplement.py`: contour plots; `complete_pullout.py`: analyses up to complete pull-out | Sections 4 and 5 |
| `data/` | A: NSM tests; B: ETS tests; B2, B3: additional ETS tests, not used in the derivation (B3: square bars); C1, C2: residual friction; D1, D2: parametric study with the rounded transition (tangent length of 4d) and beta = 1; D1b, D2b: the same with beta = 0.60; D3: straight NSM bars; D4: influence of the shear deformation (G_LT = 4 GPa); D5: contour plots; D6: analyses up to complete pull-out; D7: contour plots of Annex F; D8: random cases for the simplified equation; D9: influence of the radius and strength of the bend; D10: geometry study with a sharp bend (radius of zero), kept for comparison; D11: analyses with five strengths of the bend; E1: comparison of the two programs | Sections 4 and 5, Annexes |
| `matlab/` | `check_shear_deformation/`: model of the paper solved with `bvp4c` (`ets_run_shear.m`), comparison with the finite element program and its results; `check_new_laws/`: bond laws in MATLAB | Section 2.7 |
| `tests/` | `test_paper_values.py`: values given in the paper; `bvp_check.py`: independent solution by collocation | Section 2.7 |

## Use

```
pip install -r requirements.txt
python tests/test_paper_values.py
python tests/bvp_check.py out.csv
python calibration/fit_nsm.py --loso
python calibration/fit_ets.py --loso
python calibration/additional_ets_checks.py
python parametric/run_campaign.py geometry out.csv            # beta = 1
python parametric/run_campaign.py geometry out.csv 1 4 0.6    # step of the angle, tangent length/d, beta
python parametric/run_campaign.py material out.csv
python parametric/run_campaign.py geometry out.csv 1 0        # sharp bend
python parametric/sobol_indices.py 1024 out.csv
python parametric/common_equation.py --fit
python parametric/bend_strength_checks.py out.csv
python parametric/design_equations.py
python parametric/bend_assumptions_study.py --table
```

Units: N, mm and MPa in the programs; the units of the data files are in the column names.

## Notes

- In the data files, the failure mode `Debonding` means debonding with no rupture up to 15 mm of slip.
- In the files A and B, the role `blind` identifies the studies left out of the calibration (held-out studies in the paper).
- The transition between the two segments is an arc with tangents of 4d, i.e. a radius of 4d/tan(theta/2), estimated from photographs of the bars tested (about 80 mm at 45 degrees and 125 mm at 30 degrees, for bars of 8 mm). The radius varied slightly from specimen to specimen.
- The MATLAB program considers a sharp bend. The rounded transition was checked with `tests/bvp_check.py`.
- The results for hybrid bars are predictions of the model, not validated with tests.
- `fit_nsm.py` ends in coefficients slightly different from those of the paper, since the minimum is flat. The predictions differ by no more than 2.2%. The coefficients of the paper are in `bond_law_coefficients.json`.
- The MATLAB checks need the folder layout of `matlab/`.
- The experimental data were taken from the publications identified by the codes in the column `study`; the codes are listed in `data/REFERENCES.md`. Please cite the original publications when using these data.

## Licence

MIT, see `LICENSE`. The licence covers the software; the experimental data belong to the cited publications.
