# Can an alternative receptor and a second score recover the experimental pose?

**The average placement error fell, but no scoring method put a close pose first.** With two searches on the original receptor, two of 15 trials produced a pose within 2 Å in the top five. Substituting a second experimental receptor in one search brought this to three. The additional result was just inside the cutoff at 1.99872 Å. Do not use this panel to claim improved binding affinity prediction or to select compounds for treatment.

In Peptide Studio, open **Tools → Receptor ensembles and rescoring**. Select a method, a protein and seed, then a specific rank. **Open 3D overlay** displays the predicted pose in orange and the experimental position in blue. For a clear example, choose **Vina · Apo + alt.**, **5Y0G · seed 149**, then **rank 3**. It measures 1.77 Å, while the first pose measures 5.51 Å. The receptor defines the alignment. The ligand is never independently fitted to its answer.

## Results

Each row uses five proteins with three paired seeds per protein. A hit is a heavy-atom symmetry-corrected RMSD of at most 2 Å in the original receptor frame. “Any” asks whether the pool contains a hit at any rank. “Pass” counts first poses passing the limited geometry screen. No searches failed in the final run.

| Search pair | Ranking | First hit | Top five | Any | Mean first RMSD | Pass | First pose clashes |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original twice | Vina | 0/15 | 2/15 | 2/15 | 6.66 Å | 15/15 | 0/15 |
| Original twice | Vinardo | 0/15 | 2/15 | 2/15 | 6.27 Å | 15/15 | 0/15 |
| Original twice | Consensus | 0/15 | 2/15 | 2/15 | 6.53 Å | 15/15 | 0/15 |
| Original + alternative | Vina | 0/15 | 3/15 | 3/15 | 6.11 Å | 15/15 | 0/15 |
| Original + alternative | Vinardo | 0/15 | 3/15 | 3/15 | 6.08 Å | 15/15 | 0/15 |
| Original + alternative | Consensus | 0/15 | 3/15 | 3/15 | 5.89 Å | 15/15 | 0/15 |

**Sampling explains most misses.** In 12 of 15 trials even the best pose available in the mixed pool missed 2 Å. Rescoring those coordinates alone cannot fix the problem. The other three trials did contain a hit. None of the three ranking rules chose it first. All six conditions retained the same hit counts when using their full candidate pool instead of the top five.

**Uncertainty.** We enumerated all 3,125 ordered bootstrap resamples of five protein units, keeping the three seeds paired within each. Mean first-pose error decreased by 0.55 Å with the alternative receptor under Vina (95% bootstrap percentile range for the decrease, 0.10 to 1.00 Å). Changing only the ranking to consensus on that same mixed pool reduced it another 0.23 Å (0.01 to 0.46 Å). The top-five difference was 6.7 percentage points (0 to 20). The top-one bootstrap collapses to zero because every protein had zero successes. It cannot estimate the population success rate in that setting. Five selected proteins give weak evidence about other targets. Comparing with the previous panel's hit fraction would confound the methods with the change in proteins.

## What happened at each binding site?

The first three numeric columns are averages across the three seeds. The last columns count close protein–ligand atom pairs when transferring the experimental ligand to each receptor after prediction. A close pair is closer than 75% of the sum of the two van der Waals radii. The transferred ligand is never used to set the box, generate poses or rank them.

| Protein | Original twice, Vina | Mixed, Vina | Mixed, consensus | Transfer pairs, original | Transfer pairs, alternative |
| --- | ---: | ---: | ---: | ---: | ---: |
| FABP4 | 5.44 Å | 5.47 Å | 5.47 Å | 2 | 3 |
| Transthyretin | 7.64 Å | 6.77 Å | 6.29 Å | 0 | 2 |
| Galectin-3 | 6.92 Å | 6.92 Å | 6.87 Å | 0 | 0 |
| GluA2 | 5.66 Å | 5.11 Å | 5.11 Å | 8 | 6 |
| BACE1 | 7.67 Å | 6.31 Å | 5.70 Å | 39 | 31 |

- **FABP4** accounts for both original hits. They came from seeds 149 and 613. Neither arose from the alternative receptor.
- **Transthyretin** binds tafamidis at an interface between chains A and C. We assembled the four-chain receptor from the deposited operators. The first pose averaged 7.64 Å with the full assembly and 7.57 Å with chain A alone for matched primary searches. Neither condition recovered a first pose, even when accepting either deposited position. A complete interface is relevant to the physical model but did not rescue ranking here.
- **Galectin-3** had no close transfer pairs, yet its best raw pose was 3.32 Å away. Absence of a clash is insufficient evidence for a good pose.
- **GluA2** supplied the sole extra hit. The global alignment of the receptor domains has 2.26 Å Cα RMSD, so a near-threshold result needs particular caution. The alignment rule remained fixed.
- **BACE1** had the most transferred clashes. Conformational mismatch is plausible. A different alignment, protonation and a missing loop could all matter. The test does not distinguish their effects.

The transferred answer fell within both search boxes in all cases. See the [diagnostic data](diagnostics.json) for per-protein means, bootstrap results and contact lists.

## Design and reproducibility

The [source notes](SOURCES.md) describe selection, landmarks, biological assembly operations and omissions. The public structures, ligand identifiers and Murcko frameworks differ from those in the three prior panels. A deterministic alignment check excludes primary receptor sequences with at least 90% exact matches relative to the shorter sequence. This does not make all possible homologues independent or constitute an outside validation by another laboratory.

1. **Preparation.** The inputs contain protein coordinates, prespecified residue landmarks and CCD ligand records. Embed 24 ligand conformers from the molecular graph by seeded ETKDGv3. Start each matched search with the same lowest-energy converged MMFF94s conformer. Positions are independent of the bound ligand. Use observed protein atoms, with approximate types for residues that Meeko cannot assign. No water or metal is scored.
2. **Equal search budget.** Set the box center from each receptor's landmarks, edge 22 Å. Use Vina 1.2.7, one CPU per search, exhaustiveness 2, up to 10 modes, energy range 8. Each pair shares the original search (seed 149, 401 or 613). The second uses seed plus 100003 on the same protein or the aligned alternative. These contrasts have identical search settings, not necessarily identical run times. The additional chain-A control uses the original full-site box. There are 45 main searches and three chain controls.
3. **Fixed-pose ranking.** Score the returned PDBQT coordinates including polar hydrogens with [Vinardo](https://doi.org/10.1371/journal.pone.0155183) in [Vina score-only mode](https://autodock-vina.readthedocs.io/en/stable/vina.html) with an automatic box. No minimization. Interleave original ranks and drop symmetry-equivalent near duplicates below 1 Å. All methods rank the exact same retained poses in each pool. Compare Vina alone, Vinardo alone and passing geometry first followed by the sum of the two within-pool ranks. Ties use Vina then the pose key. Scores from different functions are never added. Receptor-specific score offsets may affect mixed pools.
4. **Geometry checks.** Check receptor contacts below 75% of summed van der Waals radii, ligand contacts more than three bonds apart below 70%, inversions of tagged tetrahedral centers and changes above 0.10 Å in heavy-atom separations across one or two bonds relative to the starting conformer. Of 457 returned poses, two had a receptor clash and one had an internal overlap. These limited checks cover only part of [physical pose validation](https://pmc.ncbi.nlm.nih.gov/articles/PMC10901501/).
5. **Validation.** The worker locks a manifest of every prediction, then checks every file before reading the separate answers. A proper rotation and translation align matched chain A Cα atoms from the answer to the primary receptor. Compare ligand positions by name and by graph-preserving atom mappings with stereochemistry retained. Evaluate the secondary tafamidis position separately. [An independent calculation](check_rms.py) verified all 1,371 reported error fields. The third repeats the symmetry field for structures with one answer position.

An initial launch check with an incorrect executable path in the Windows worker processes returned no poses. It was discarded before any reference evaluation. All searches were run again together with the correct binary. The initial technical check used only unbound inputs.

### Files and replay

- [Protocol and hashes](panel.json), [predictions](predictions/), [full report](results.json) and [per-pose data](poses.csv)
- [Search and rank implementation](../studio_context_rank.py), [Scheduler and evaluator](../studio_context_study.py), [paired error analysis](diagnose.py), [3D archive generator](overlays.py)
- **Tools → Receptor ensembles and rescoring → Queue study · local CPU** runs the complete study in a workspace with the docking environment and Vina 1.2.7. Ordinary clinical, project and patient files are never inputs. See the report's versions for the original environment. A different binary, machine or library build may change results.
- To verify the published coordinates without repeating searches, run the following commands in this directory with the docking environment. All measurements and overlays can be rebuilt offline.

```text
python check_rms.py predictions results.json
python diagnose.py
python overlays.py context-positions.json
```

The coordinate archive is a display aid. PDB display coordinates are rounded to 0.001 Å. The table uses original stored predictions and the full-precision receptor transform. Treat this panel as development data in any future method selection and reserve new complexes for the next test.
