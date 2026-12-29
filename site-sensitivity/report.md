# Development controls on the four 0.33 targets

## Sampling

1440 of 1440 attempted conformers converged and passed stereo checks across 42 state and seed combinations. All alternatives receive seeds 149, 401 and 613. RDKit ETKDGv3 uses small-ring torsions and MMFF94s relaxation. State-specific windows include energies within 8 kcal/mol of the best sampled value for that budget.

For rings with at least four atoms and one sp3 center, compare the first 16 embeddings with the full 48. Greedily count distinct shapes in energy order using a 0.20 Å maximum per-ring RMSD threshold after ring-only fitting. 4 of 24 eligible comparisons found more distinct ring shapes and 16 improved the closest experimental ring fit. Eligible structures were 4C9X, 7AWC. The energy window can shift when a new minimum appears. Shape upper bounds use the known ligand, ignore placement and do not measure docking recovery.

## Fixed-coordinate checks

Use exactly the diverse pose pool from 0.33. Prioritize valid geometry and strain ≤10 kcal/mol, optionally requiring 2.35 Å clearance to conserved water oxygen or 1.75 Å to zinc, then keep the archived score ordering. Every trial stays in the table, including receptors without that site. The combined screen reproduces the archived ordering.

| Clearance checks | Passing pose entries | Changed first pose vs dry | First poses within 2 Å |
| --- | ---: | ---: | ---: |
| dry | 41 | 0 | 1/12 |
| waters | 20 | 4 | 1/12 |
| metal | 41 | 0 | 1/12 |
| both | 20 | 4 | 1/12 |

No receptor or ligand was redocked. These tests vary geometric flags alone. Dedicated hydrated docking, zinc-specific force fields and protonation-dependent receptor preparation remain untested.

## Alternative-state sensitivity

4 of 8 available chemical-state pairs changed their selected pose between assumed alternative weights of 10%, 50% and 90%. Each original search contributes one unit of support split in proportion to inverse rank among its returned poses. For each retained candidate, add up support within 2 Å in the receptor frame using the original CCD symmetry map. Combine these two within-state supports by the assumed weights. Resolve ties in retained order. Never mix raw scores for this calculation. Only original searches with a different protonation state or tautomer are eligible. Zero pairs indicates unavailable prediction files.

These weights are hypothetical. No pKa, physiological population, fitted cross-charge calibration or binding affinity was estimated. This is an exploratory reuse of inspected structures with different seeds for the two original searches. Matched-seed conformer generation above does not change those earlier searches. No default has been changed.
