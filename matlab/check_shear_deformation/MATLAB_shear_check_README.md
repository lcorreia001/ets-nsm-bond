# MATLAB check with shear deformation of the bar (24 Dec 2026, MATLAB R2026b)

`ets_run_shear.m` solves the model of the paper with `bvp4c`: Timoshenko beam (G_LT = 4 GPa, kappa = 0.9) and one bond law per segment.
No parameter was tuned to match Python.
Python values: `data/D10_sharp_bend_geometry.csv`.

## Results
Largest difference between MATLAB and Python. Slip increment 0.005 mm in both.

| Set | Cases | Fmax | Slip at Fmax | Failure mode | File |
|---|---|---|---|---|---|
| 14 check cases of 23 Dec, plus 9 other cases of the paper's program comparison | 23 | 0.048% | 0.005 mm | same in 23 | comparison_shear.csv |
| Grid: d 10, Li 200, Lh 50 to 300 by 50, theta 0 to 90 by 15 | 42 | 0.058% | 0.005 mm | same in 42 | comparison_grid.csv |
| Random cases of the geometry study | 64 | 0.068% | 0.005 mm | same in 64 | comparison_random.csv |

Some cases are in more than one set. The failure mode includes the continuation past the 20% load drop, up to rupture or 15 mm of slip.
In the 23 cases and in the grid, the force at rupture differs by at most 0.05 kN.
With G_LT = Inf the program returns the 14 results of an earlier program without shear deformation (not included) within 0.007% (check_05).

## The three cases where an earlier MATLAB program failed

| Lh | theta | Earlier MATLAB program | This program | Python |
|---|---|---|---|---|
| 50 | 0 | 84.74 | 81.98 | 81.97 |
| 100 | 0 | 89.93 | 85.60 | 85.59 |
| 300 | 60 | 84.26 | 82.64 | 82.65 |

The first version of this program also failed at Lh 50, theta 0 (85.93 kN). An independent shooting solution gives 81.98 kN (check_10), so Python was right.

## What went wrong in MATLAB at sudden load drops
- `bvp4c` only warns when it does not converge, and the result was still being used. Such steps are now rejected.
- It can also jump to another solution with a higher load. A step is rejected if the load rises faster than the initial stiffness allows.
- After a rejected step, a second starting guess is tried (the whole bar sliding against friction). If that fails, the step is skipped.
- The mesh limit is 2000 points instead of 15000, because a few steps stalled for minutes.

These changes only affect which solutions are accepted. They do not use any Python result.
In the final runs, at most 7 steps were skipped in a case, always near the sudden drop (column n_fail).
The force at rupture is approximate when rupture happens during such a drop.

## Time
Intel i7-11370H, 4 cores, 4 MATLAB processes.
- 64 random cases: 138 s in total. Per case with 4 running together: mean 8.3 s, median 6.0 s, maximum 35.5 s.
- One case running alone (d 10, Lh 100, Li 200): 1.5 to 1.8 s at 30, 60 and 90 deg; 10.5 s at 0 deg, which runs to 15 mm.
- Full study, 11,466 cases: about 7 hours (roughly 5.5 to 8.5, from the scatter of the sample). It has not been run.
  The sample is from the geometry study only; the material cases are assumed to take the same time.

## Files
- `ets_run_shear.m`: the program. It needs `new_bond_law.m`, in `check_new_laws`.
- `check_05`: 23 cases, and G_LT = Inf against an earlier program without shear deformation (not included). `check_07`: random cases and timing. `check_09`: grid.
- `check_06`, `check_08`, `check_10`: diagnosis of the sudden load drops.
- `python_*.csv`: the Python rows compared. `curves_shear.mat`: load-slip curves of the 23 cases.

To run the checks, keep the two folders `check_new_laws` and `check_shear_deformation` side by side.
`check_new_laws/comparison.csv` holds the results of that earlier program.
