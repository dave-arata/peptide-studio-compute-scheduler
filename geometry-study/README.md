# Can ligand flexibility rescue the first-ranked pose?

**Five of fifteen first-ranked poses met a 2 Å cutoff with Vinardo or the consensus procedure.** The rigid placement baseline recovered none. All five successes came from two proteins. Those two methods selected the same successful cases and seeds. The extra consensus step did not recover any additional first poses.

These are five distinct receptor–ligand pairs with three repeated searches each. The study evaluates a specified binding site and an unbound receptor. It cannot determine binding strength or therapeutic activity. A score from one method should never be interpreted on another method's scale.

Open **Tools → Ligand geometry and ranking** in Peptide Studio to switch the error definition, select a seed, inspect paired results or export 90 rows. The bundled report works offline. Choose **Queue study · local CPU** to repeat all six analyses. Regular ligand docking has its own scoring selection, with Vina still the default.

## Results

The primary endpoint is the first returned pose within 2 Å of the experimental ligand in the aligned receptor frame. The five-pose measure asks whether any of the first five returned poses met the same cutoff. If a method returns fewer than five, evaluate only those available. The mean column uses the first-ranked pose. All 90 planned method results completed.

| Method | First pose | Any of five | Mean symmetry-corrected RMSD | Mean by atom name |
| --- | ---: | ---: | ---: | ---: |
| Original rigid search | 0/15 | 2/15 | 7.00 Å | 7.01 Å |
| Smooth rigid search | 0/15 | 1/15 | 6.43 Å | 6.44 Å |
| Multiple conformers | 2/15 | 3/15 | 4.72 Å | 4.75 Å |
| Vina | 4/15 | 6/15 | 3.96 Å | 4.00 Å |
| Vinardo | 5/15 | 6/15 | 4.03 Å | 4.06 Å |
| Consensus | 5/15 | 6/15 | 3.94 Å | 3.98 Å |

The choice of atom mapping did not change any of these hit counts. A [separate check](check_rms.py) with [RDKit CalcRMS](https://rdkit.org/docs/source/rdkit.Chem.rdMolAlign.html) verified both distances for all 806 returned poses. Across 1,612 comparisons the largest discrepancy was below 0.0000005 Å, consistent with rounding to six decimal places. Repeated seeds do not provide 15 independent protein families. A difference of one hit between Vina and Vinardo on this panel is insufficient grounds for a default change. With Vina, Vinardo and consensus, a qualifying pose reached the first five on every run of two complexes and none of the runs on the other three.

### Paired first-pose errors

Mean symmetry-corrected RMSD in Å over seeds 149, 401 and 613. Lower is better. Links point to the input receptor, experimental structure and ligand dictionary record.

| Protein and ligand | Baseline | Smooth | Conformers | Vina | Vinardo | Consensus |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| PDE5 [2H40](https://www.rcsb.org/structure/2H40) → [1UDU](https://www.rcsb.org/structure/1UDU) · [tadalafil](https://www.rcsb.org/ligand/CIA) | 6.24 | 4.52 | 2.80 | 1.40 | 1.40 | 1.40 |
| Retinol-binding protein [1BRQ](https://www.rcsb.org/structure/1BRQ) → [1BRP](https://www.rcsb.org/structure/1BRP) · [retinol](https://www.rcsb.org/ligand/RTL) | 3.85 | 4.65 | 5.00 | 3.78 | 4.25 | 4.09 |
| Purine nucleoside phosphorylase [1M73](https://www.rcsb.org/structure/1M73) → [1RFG](https://www.rcsb.org/structure/1RFG) · [guanosine](https://www.rcsb.org/ligand/GMP) | 5.40 | 5.69 | 3.79 | 5.80 | 5.77 | 5.80 |
| Acetylcholinesterase [4EY4](https://www.rcsb.org/structure/4EY4) → [4EY7](https://www.rcsb.org/structure/4EY7) · [donepezil](https://www.rcsb.org/ligand/E20) | 11.28 | 11.03 | 5.34 | 2.59 | 2.04 | 2.04 |
| FKBP12 [2PPN](https://www.rcsb.org/structure/2PPN) → [1FKG](https://www.rcsb.org/structure/1FKG) · [SB3](https://www.rcsb.org/ligand/SB3) | 8.22 | 6.26 | 6.69 | 6.24 | 6.67 | 6.38 |

### Why the remaining cases matter

[Post-search controls](site_check.py) align the experimental receptor to the input using matched Cα atoms, then carry the bound ligand along with it. Count heavy-atom pairs closer than 2.2 Å. This is a geometric warning derived from the answer. It never contributes to ranking. The experimental ligand fit inside the 22 Å Vina search cube for every case.

- **Retinol.** The transferred ligand overlapped Phe36 in 23 pairs with a minimum distance of 0.23 Å. The [original structure description](https://www.rcsb.org/structure/1BRQ) identifies large changes around Leu35 and Phe36. A fixed unbound side chain is a plausible obstacle even when the free ligand can match the experimental shape. This test does not prove that moving one side chain would recover the pose. One incomplete terminal residue also required approximate Meeko atom typing.
- **Guanosine.** Vina produced a 1.77 Å solution at rank seven in seed 401. The single-chain receptor omits contacts from adjacent subunits and the crystallographic environment. In particular, [an adjacent subunit supplies Phe159](https://pmc.ncbi.nlm.nih.gov/articles/PMC2909608/). There were no sub-2.2 Å overlaps in the included chain. Ranking and missing receptor context need separate tests.
- **SB3.** Even an optimal rigid fit of the dictionary conformer gave 2.39 Å. The generated conformer sets lowered that answer-informed limit to 1.66–1.99 Å. No returned pose met the cutoff. Internal geometry improved, but sampling and scoring still failed to recover the correct placement.
- **Donepezil.** Tyr337 contributed seven close pairs, yet Vina and Vinardo each retained a close pose in all three runs. A short contact on its own does not predict failure.

## Methods and limits

**Split and integrity.** The five pairs and three seeds were chosen before examining the new scores. The [manifest](panel.json) and [preparation script](prepare.py) fix the input structures, CCD ideal coordinates, ligand identity, reference chain and site landmarks. No exact CCD identifiers, coordinate sources or nonempty RDKit Murcko scaffolds crossed from the previous ligand panels. The maximum exact-match fraction in a pairwise global alignment normalized by shorter observed sequence length was 71.03%. That check detects close duplicates, but cannot exclude all biological relationships. This is an internal test on previously unused inputs. The public answers are available to reproduce the result.

The [worker](../studio_geometry_study.py) runs without reference coordinates until the complete prediction set is saved. SHA-256 digests bind the manifest to each compressed search file. Align matched receptor Cα atoms once per complex, and measure ligand displacement **without moving the predicted ligand**. The alternative symmetry metric minimizes over atom permutations preserving the bond graph and stereochemistry. This differs from freely matching atoms by distance. See the [graph-isomorphism rationale in DockRMSD](https://doi.org/10.1186/s13321-019-0362-7). Only an explicitly labeled shape control superposes ligands independently.

**Convergence.** The original 4,096-placement search used the nearest eight receptor atoms, so the contributing set could switch as a ligand moved. Its L-BFGS-B pass stopped after at most 35 iterations and could retain an improved but unconverged endpoint. The new [smooth search](../studio_smooth_pose.py) starts at identical positions and rotations on the original conformer. It uses compactly supported contact rewards, polar atom types, saturation and an overlap penalty, with up to 120 iterations. A refined endpoint must have solver success, finite non-worsening score and an independently recomputed maximum projected gradient of at most 0.001. A failure retains the unrefined placement. The objective, weighting and optimization settings changed together.

| Stage | Converged | Failed or rejected |
| --- | ---: | ---: |
| Original local search | 308/480 | 172 |
| Smooth local search, ideal conformer | 480/480 | 0 |
| MMFF94s internal relaxation | 360/360 | 0 |
| Smooth local search, generated conformers | 1,947/1,952 | 5 |

Two ensemble refinements stopped in the solver. Three failed the projected-gradient check. The Vina CLI does not return comparable optimizer counters, so the report leaves them unavailable. A converged minimization can end at an incorrect pose.

**Ligand ensembles.** For each seed, discard all starting coordinates and request 24 [RDKit ETKDGv3 conformers](https://www.rdkit.org/docs/source/rdkit.Chem.rdDistGeom.html). Optimize each by [MMFF94s](https://rdkit.org/docs/source/rdkit.Chem.rdForceFieldHelpers.html) with up to 1,000 iterations. Keep the five lowest-energy distinct conformers at most, within 8 kcal/mol of the best, separated by more than 0.5 Å after symmetry-aware fitting. This retained 61 of 360. Pool poses using the smooth score minus 0.25 times relative conformer strain. Prune poses within 2 Å of a higher-ranked representative. More conformers increase the search budget, so this comparison does not isolate flexibility at equal compute cost.

**External search.** [AutoDock Vina](https://autodock-vina.readthedocs.io/en/stable/docking_basic.html) and [Vinardo](https://doi.org/10.1371/journal.pone.0155183) start from the lowest-energy generated conformer. Both use Meeko preparation, explicit heavy-atom index checks, a 22 Å search cube, one CPU per process, exhaustiveness 4, up to 10 modes and an 8 kcal/mol output window. The selected function guides both search and ranking. The geometric search uses a different search box and optimizer. Raw scores across methods are not comparable. Receptors are single protein chains without explicit cofactors, metals or water. Ligand ionization follows the supplied graph. The receptor comparison uses fixed coordinates and retains observed heavy atoms with approximate typing when a residue cannot be fully prepared.

**Consensus.** Use one vote from each of the ensemble, Vina and Vinardo pose lists. For each candidate, the strongest vote within a list is the maximum of exp(−j/3 − 0.5(d/1.4)²), where j starts at zero and d is the symmetry-corrected distance in Å to a pose in that list. Sum the three votes and prune redundant placements. This is an exploratory geometric adaptation of [exponential consensus ranking](https://pmc.ncbi.nlm.nih.gov/articles/PMC6435795/). The weights were fixed before evaluating this panel. Two Vina-based lists are correlated. The procedure is not a calibrated probability.

**Other approaches considered.** [GNINA](https://pmc.ncbi.nlm.nih.gov/articles/PMC11874439/) offers a learned scoring comparison. It was not run in this release. Testing it fairly would require a separate compatible runtime and a check of overlap with its training structures. The [PoseBusters study](https://doi.org/10.1039/D3SC04185A) motivates checking physical plausibility as a separate endpoint. The contact control here does not implement the full PoseBusters suite.

## Reproduction

The [released JSON](results.json) and [90-row CSV](paired.csv) require no model service. With a complete Windows Scheduler workspace, use the docking environment from [requirements-dock.txt](../requirements-dock.txt) and supply your own Vina 1.2 executable at `.dockenv/Scripts/vina.exe`. The reference run used Vina 1.2.7, Meeko 0.9.0, RDKit 2026.09.3, NumPy 2.4.6 and SciPy 1.17.1. Up to three seed workers run at a time. Local optimizer, library and platform changes can affect numerical reproducibility.

To reconstruct the study inputs, download the PDB files, ideal ligand SDF files and CCD CIF files named in the manifest from [RCSB PDB](https://www.rcsb.org/). Run `python -X utf8 geometry-study/prepare.py INPUT_DIRECTORY NEW_OUTPUT_DIRECTORY` with RDKit and gemmi. Verify hashes against the manifest. Use `python -X utf8 geometry-study/site_check.py` for the separate geometry controls. To repeat the main study from the bundled inputs use the integrated Scheduler. No patient records are submitted.

**Next test.** Freeze the current panel as development data. On new complexes, compare alternate receptor conformations and complete binding-site assemblies at the same search budget. Measure physical plausibility, top-five coverage and ranking separately.
