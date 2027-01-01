# Does changing the ligand state improve pose recovery?

On this panel, the baseline ranked the experimental pose first more often. Replacing the second search with an alternative ligand state lost one first-place recovery. Giving priority to poses that passed the site and strain screen did not recover it. The default ordering in Designer is unchanged.

[Inputs and sources](SOURCES.md) · [Earlier development controls](DEVELOPMENT.md) · [Frozen panel](panel.json) · [Prediction manifest](predictions/predictions.json) · [All 264 poses](poses.csv) · [Full results](results.json)

## Results

A recovery means symmetry-corrected heavy-atom RMSD at most 2 Å in the aligned receptor frame. A trial is one protein at one seed. Each strategy has 12 trials on four proteins. The same primary search appears in every strategy, so the outcomes are paired.

| Strategy | Rank 1 | Top 5 | Anywhere in pool | Mean rank-1 RMSD | Strict screen passed at rank 1 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Two searches of the original state | 2/12 | 3/12 | 4/12 | 6.22 Å | 2/12 |
| Original plus alternative | 1/12 | 3/12 | 4/12 | 6.54 Å | 2/12 |
| Same alternatives with site and strain priority | 1/12 | 3/12 | 4/12 | 6.54 Å | 5/12 |

All three methods had the same recovery counts under site-local alignment as under whole-protein alignment. The 95% bootstrap ranges for rank-one recovery were 0–50% for the baseline and 0–25% for both alternatives. Designer resamples entire proteins with replacement, retaining all three seeds and enumerating all 256 draws. With just four proteins these ranges are coarse. The seeds measure repeatability within proteins.

- **Adenosine deaminase (1NDW)** supplied all rank-one recoveries. At seed 149 the 1.88 Å pose fell to second place behind a 5.31 Å prediction. At seed 401 the 1.89 Å result stayed first. The baseline first-place hits had estimated strain of 21.89 and 25.35 kcal/mol. A hard cutoff at 10 would discard both.
- **PPARγ (7AWC)** had a recovered pose below rank five at seed 613. The input receptor has a gap between Cα positions 264 and 274. Its contribution to the error remains unknown.
- **PIM-1 (5KGD) and MTH1 (4C9X)** had no recovery in any retained pool. Reordering those poses alone could not produce a hit.

All 36 searches returned poses. Of the 264 predictions, 245 passed the basic geometry check and 35 passed the stricter screen. A screen can improve compliance with its own criteria while leaving recovery unchanged. This study tests pose recovery on public structures. It does not estimate binding affinity, drug efficacy or performance on TRKC.

## Protocol

1. Choose four new target proteins with unbound receptor coordinates. Define each 22 Å search cube by receptor landmarks. Keep the ligand coordinates from the answer structures separate. See [SOURCES.md](SOURCES.md) for crystal IDs, atom mappings, water sites and the zinc environment.
2. Generate up to four chemical states and three shapes per state with [the mapped enumerator](../studio_microstates.py). It uses a limited set of protonation rules, RDKit tautomer enumeration, ETKDGv3 embedding and MMFF94s optimization. Retain diverse shapes within 8 kcal/mol of the minimum sampled for each state. Protonation alternatives have no inferred pH or population.
3. Use seed 149 to request a protonation change, 401 a tautomer and 613 a conformer. If a request is unavailable, check the remaining categories in that order. PIM-1 at 401 used a protonation change. The alternatives comprised five protonation changes, three tautomers and four conformers. Only MTH1 had a substantial ring change among the conformer trials (0.45 Å). State type and seed are coupled, limiting interpretation by category.
4. For each protein and seed run the original ligand, then repeat it and test the alternative using the same second seed (first seed plus 100003). Each strategy gets two searches. Use AutoDock Vina 1.2.7, one CPU per search, exhaustiveness 2 and at most ten modes per search. Interleave returns and discard symmetry-equivalent poses within 1 Å of an earlier pose. Order by Vina score. Comparing raw scores across charges is experimental.
5. For the third strategy place passing poses first, retaining Vina order within each group. Require basic geometry, bound strain at most 10 kcal/mol and minimum ligand distances of 2.35 Å to conserved water oxygen and 1.75 Å to zinc. Strain is the MMFF94s energy after relaxing hydrogens with heavy atoms fixed, relative to the lowest sampled energy in that state. Failed poses remain visible.
6. [Site diagnostics](../studio_state_rank.py) use four recurring water oxygens and one zinc across the panel. For each component the isolated MMFF94s interaction is computed with interfragment terms on and off. Water hydrogen orientations are hypotheses. These values do not enter ranking. Both water and zinc are omitted from the search. The protocol does not implement [hydrated docking](https://autodock-vina.readthedocs.io/en/latest/docking_hydrated.html) or [zinc-specific docking](https://autodock-vina.readthedocs.io/en/latest/docking_zinc.html).
7. Seal coordinates, orders and code hashes before the [evaluator](../studio_state_study.py) reads experimental coordinates. Fit receptors by corresponding Cα atoms. Calculate errors in that frame without fitting the ligand to itself. Retain trials with failed searches as misses. These targets are now development cases for any future method change.

## Reproduction

In Designer, open **Tools → Ligand states and site preparation** and select the bundled report. To repeat all searches, queue the frozen study through Compute Scheduler with the local docking environment. The saved run used Vina 1.2.7, RDKit 2026.09.3, Meeko 0.9.0, NumPy 2.4.6 and SciPy 1.17.1. An isolated queue replay reproduced all four result rows.

For a separate numerical check, run this from the repository root with the docking environment active.

```text
python state-study/check_rms.py state-study/predictions state-study/results.json
```

This checks the archived hashes and recomputes 792 distances with SciPy and RDKit, covering global atom-name, global symmetry and local symmetry comparisons. The alignment checker shares the same residue correspondence. It is an independent numerical implementation on the same observations. A second run of the queue is a reproducibility check, not a second validation set.
