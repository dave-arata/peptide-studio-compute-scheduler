# What did the search miss?

In Peptide Studio, open **Tools → Docking diagnostics**. The bundled [report](docking-audit-reference.json) compares the original search with an exploratory replay. **Queue replay · local CPU** runs both versions from the [frozen seven-complex study](../recovery-study/README.md). Requires Node.js 22 or newer on PATH and the Scheduler Python environment with NumPy and SciPy. No patient, project or network inputs are needed.

## The twelve held-out results

There were four held-out complexes with three seeds each (127, 331 and 557). Related seeds share coordinates. The endpoint is the first-ranked pose within 2 Å of the reference after fitting the receptor. Antibody scores here use the moving partner's Cα displacement, ligand scores use matched heavy atoms. The two tracks measure different things. A nearby sample anywhere in the search is a diagnostic, even when it is missing from the five returned poses.

| Held-out complex | Original runs sampling a close pose | Original top hits | Replay runs sampling a close pose | Replay top hits | Replay first-pose RMSD in Å, by seed |
| --- | ---: | ---: | ---: | ---: | --- |
| 1WEJ | 0/3 | 0/3 | 0/3 | 0/3 | 20.02, 20.48, 13.02 |
| 3MXW | 0/3 | 0/3 | 0/3 | 0/3 | 15.81, 26.97, 28.82 |
| 1STP, biotin | 0/3 | 0/3 | 2/3 | 2/3 | 1.43, 1.60, 7.57 |
| 2DRI, ribose | 1/3 | 0/3 | 3/3 | 0/3 | 4.79, 4.82, 4.90 |

**Search coverage.** Eleven of the original runs never sampled a close endpoint. Reordering those endpoints alone cannot recover the answer. The antibody replay uses 512 scrambled Sobol orientations focused near an estimate of the variable-domain tip from the unbound chains instead of 64 global trials. Up to 16 starts undergo local refinement. Mean first-pose error across the six runs fell from 50.42 to 20.85 Å. Even the closest sampled endpoint was 6.23 Å away.

**Search region.** The bound biotin center lay 0.36 Å beyond one face of the original ±5 Å starting box. This limited access but did not rule out a 2 Å hit. Ligand replay uses 4,096 Sobol starts in place of 512 random placements, an element-based contact score and bounded local L-BFGS-B refinement of up to 32 diverse starts. Refinement can move beyond the initial box. Changes were tested together so the experiment cannot attribute the improvement to any one of them.

**Ranking.** The original ribose run with seed 127 sampled a 1.89 Å pose at score rank 203 of 512. The closest replay endpoints measured 1.23, 1.56 and 1.68 Å, with ranks 879, 1,561 and 799 of 4,096. A larger search alone left the best geometric matches outside the returned list.

**Receptor mismatch.** After search, a separate probe fits an ideal rigid ligand to the known bound placement and tests that geometry against the unbound receptor. The ribose site landmark moved 3.73 Å after receptor alignment. Eight ligand–receptor pairs fell below 2.2 Å, with a closest separation of 1.06 Å. The probe would rank 165, 170 and 134 against the original scores. Biotin had zero such overlaps and ranked first in each control. This is evidence for a steric penalty in the ribose model. It does not separate protein motion, ligand shape and score error. The probe uses the answer and never counts as a hit.

## Reproduction and limits

The Scheduler task `analysis_docking_audit` keeps the original panel and split. It saves all 42 sets of trial placements and scores, seals their digests in `audit-inputs.json`, then reads the reference coordinates for evaluation. It checks all 105 original retained pose identifiers and RMSDs and produces `audit.json`. Select **Search stages**, **Retained poses** or **Input checks** in the report. Export saves one CSV row per complex, seed and method. The released local replay matched the reference report byte for byte. Floating-point or optimizer differences across installations can affect exact reproduction.

Both methods use rigid inputs. The ligand search omits explicit waters, charges and metal coordination terms. The replay uses cases already examined in 0.28. It is an experiment within Scheduler. Production docking defaults are unchanged. A new frozen panel and separate tests of search size, search region, receptor flexibility and scoring are needed before claiming accuracy on unseen structures.

## Investigator comparisons

From the repository root run `python -X utf8 studio_comparison_study.py` to emit the bundled comparison JSON. Open **Tools → Compare predictions and measurements** to inspect examples, freeze local forecasts, add measured repeats and export an alias-only table. Errors are computed within each family and averaged with equal family weights. Paired improvement is baseline error minus model error. The 95% Student t interval over family differences is unavailable for one family. Repeated seeds from one complex never provide independent families.

| Panel | Comparable cases | Observed comparison |
| --- | ---: | --- |
| Mutation stability | 8/8 | Mean absolute error 0.125 vs 1.10 kcal/mol for no change |
| Residue coupling | 3/3 | 0.167 vs 0.120 kcal/mol for zero coupling |
| Thermal aggregation | 9/9 | One error vs four predicting all low |
| Binding change | 3/10 | 0.68 vs 1.93 nM for no change. Seven unavailable or non-binding cases remain visible |
| Pocket center | 8/8 | One false match and one missed site across two receptors |
| Ligand shape | 8/8 | One classification error across two held-out complexes |
| Recovery forecast | 12/12 | Ten correct, equal to always forecasting a miss. Brier score 0.145 |

The [energy and stability source notes](energy-stability.md) describe the published comparisons from [Fisinger et al., Table 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC2373962/) and [Rothfuss et al., Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC10626973/). Each panel covers one family. These estimates came from the original publications. [Van der Kant et al., Tables 2 and 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC5397608/) supply the aggregation classes and paired binding assays. The illustrative aggregation cutoff is a Solubis score of at least 100. The binding comparison uses SPR changes to estimate thermophoresis changes within one antibody series. It measures cross-assay agreement.

Cavity search uses Designer's pocket detector on unbound structures. Only the first proposal is predicted positive, with 4 Å as the reference center cutoff. A missed site is recorded even if no proposal is near it. Shape comparison checks 19 quantiles of heavy-atom pair distances against ideal ligands, with 0.5 Å mean absolute discrepancy as cutoff. Chemical identity supplies the label. A different identity says nothing about biological activity. Recovery confidence uses development hit rates by track with one pseudo-hit and one pseudo-miss.

All seven reference panels remain on hold. Local tables must pass checks for units, exclusions, family coverage, repeats or both binary classes, calibration and improvement against baseline. Energy, stability and binding also require reported parameter checks and convergence with repeated model estimates. These flags are author attestations. The software does not reconstruct simulation convergence from a table. Review eligibility alone cannot authorize molecular proposals or validate an affinity ranking.
