# Paired Boltz-2 pose recovery

**Question.** For the same protein sequence and small molecule, does switching on inference-time physics potentials produce a ligand closer to its experimental pose? The primary outcome is the number of complexes within 2 Å after receptor alignment, out of five **per arm**. One first prediction is evaluated per condition and complex. An unavailable or unscorable prediction counts as a miss. This experiment has no affinity endpoint.

## Frozen cases

These are five additional human X-ray complexes. Selection required a short, single protein chain and a resolved organic ligand. Experimental coordinates are used only for evaluation. We used the complete deposited chain A sequence, including unresolved terminal tags, without MSAs, templates or pocket restraints. Only the selected ligand accompanies it.

| PDB | System | CCD | Release | Resolution | Measured Cα / supplied residues | Stratum |
| --- | --- | --- | --- | ---: | ---: | --- |
| [8Z3J](https://www.rcsb.org/structure/8Z3J) | Aha1 and benzbromarone | [R75](https://www.rcsb.org/ligand/R75) | 2025-04-23 | 1.52 Å | 132 / 132 | New family |
| [9EHA](https://www.rcsb.org/structure/9EHA) | SHP2 N-SH2 and phosphotyrosine | [PTR](https://www.rcsb.org/ligand/PTR) | 2026-01-07 | 1.71 Å | 101 / 109 | New family |
| [9ZU4](https://www.rcsb.org/structure/9ZU4) | BRD9 and BZ2 | [XHK](https://www.rcsb.org/ligand/XHK) | 2026-09-16 | 1.05 Å | 103 / 129 | Transfer |
| [8ZCI](https://www.rcsb.org/structure/8ZCI) | FABP3 and R-ibuprofen | [IZP](https://www.rcsb.org/ligand/IZP) | 2025-04-30 | 1.35 Å | 133 / 133 | Transfer |
| [9KH4](https://www.rcsb.org/structure/9KH4) | Galectin-8 and N-acetyllactosamine | [RNQ](https://www.rcsb.org/ligand/RNQ) | 2025-11-12 | 1.75 Å | 150 / 150 | Transfer |

The transfer cases have relatives in earlier Peptide Studio panels (BRD4, FABP4 and galectin-3). [The overlap audit](overlap.py) checks all five against 22 small-molecule targets in the earlier recovery, flexibility, geometry, receptor and ligand-state panels. It also checks for repeats within this panel. None reused a PDB ID or CCD ligand ID. None reached the earlier receptor screening cutoff of 90% exact matches divided by the shorter chain length under the suite's global sequence alignment. This is a coarse duplicate screen. Both PTR and IZP reduce to the same unsubstituted benzene Murcko scaffold as benzamidine in the development panel. "New family" refers only to suite receptor coverage. Neither training-set exclusion nor independence at the chemical scaffold level has been established.

## Predictions and scoring

1. The two conditions are **plain** and **potentials**. Use Boltz-2 and the supplied YAML, seed 149, one diffusion sample, 200 sampling steps and three recycling steps. Keep the backend, precision, weights, ligand cache, MSA policy and execution settings fixed between paired runs. Add `--use_potentials` only for the second arm. Use isolated output directories to avoid stale results. The machine-readable plan is [panel.json](panel.json).
2. RNQ was unavailable in the installed molecule cache. Both arms therefore receive the same CCD-derived isomeric SMILES. [The preparation script](prepare.py) requires a unique stereochemistry-preserving full-graph mapping. It reproduces the per-element canonical naming used in [boltz-community 2.16.2](https://pypi.org/project/boltz-community/2.16.2/). The other four inputs use CCD names directly. No alternative ligand is substituted after a failure.
3. Pass the complete ten-slot ledger to [the evaluator](../studio_boltz_panel.py). Each slot contains one mmCIF byte string or an explicit failure. All slots are hashed before the function opens the separate experimental archive. The evaluator checks for a single model, expected residue identities, complete predicted Cα positions, exact ligand atom names and elements, and unique positions. Mapping failures remain in the denominator.
4. Fit all measured reference chain A Cα positions by their deposited polymer indices. When a reference Cα has alternate positions choose the highest occupancy, then the earliest alternate label for ties. Apply one proper rigid rotation and translation to the predicted receptor and ligand together. Measure ligand heavy-atom RMSD with no extra fit. Report both the original name match and the minimum over the CCD graph automorphisms preserving chirality. The latter is used for the unrounded 2 Å criterion. Keep CCD bond orders fixed, including terminal groups. A separate count flags predicted heavy-atom bonds outside 0.8–2.3 Å, without changing the primary metric.
5. Report successes and failures for each condition, plus paired gains, losses, successes under both and misses under both. Means use scored poses only. One result changes the overall rate by 20 percentage points. A gain here alone is insufficient to change the default.

The ligand is predicted on chain B. The experimental RNQ ligand uses label chain C. Other reference components including solvent, sulfate and ions are omitted from the prediction. [9KH4](https://www.rcsb.org/structure/9KH4) records a 2.955 Å sodium contact to RNQ. [8ZCI](https://www.rcsb.org/structure/8ZCI) includes partial ligand occupancies. Both facts limit interpretation. None of these five proteins is a kinase catalytic domain. The study cannot validate DFG-state recovery, TRKC potency, peptide docking or ranking of pre-existing Vina poses.

## Reproduction

The [preparation script](prepare.py) takes a source directory with the 15 files named in [the manifest](panel.json), then an empty destination folder. Download each structure from `https://files.rcsb.org/download/{PDB}.cif`, and each ligand from `https://files.rcsb.org/ligands/download/{CCD}.cif` and `https://files.rcsb.org/ligands/download/{CCD}_ideal.sdf`. Verify source hashes against the manifest. PDB revisions may alter the current downloads.

From the Scheduler repository root in the docking environment, run the following commands.

```text
python boltz-study/prepare.py SOURCE_DIRECTORY EMPTY_DIRECTORY
python boltz-study/overlap.py SOURCE_DIRECTORY
python -m unittest test_boltz_panel
```

The reference hash covers the decompressed JSON. The tests use synthetic rigid transformations and controlled ligand translations. They check geometry and failure handling without generating or evaluating actual neural predictions.
