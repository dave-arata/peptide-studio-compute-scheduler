# Chai-1 and Boltz-2 in Peptide Studio

**Recommendation.** Test Boltz-2 first for kinase inhibitors. Compare Chai-1 and Boltz-2 on linear peptides. Start the cyclic and modified peptide tests with Boltz-2, verifying the deposited chemistry case by case. Keep the current docking defaults until a new set of proteins supports a change.

## Where the current method fails

The [0.33 experiment](https://github.com/dave-arata/peptide-studio-compute-scheduler/tree/main/state-study) has four proteins, three seeds per protein and 264 saved poses across the original and alternative searches. In the original two-search pool, 2 of 12 trials recovered a ligand pose within 2 Å at rank one. Two more trials had a recoverable pose at a lower rank. No retained pose met the criterion in the other eight trials.

| Experimental structure | First successful rank at seed 149 | At 401 | At 613 |
| --- | ---: | ---: | ---: |
| PIM-1, 5KGD | — | — | — |
| MTH1, 4C9X | — | — | — |
| Adenosine deaminase, 1NDW | 1 | 1 | 2 |
| PPARγ, 7AWC | — | — | 12 |

Even with access to the answer, selecting from this Vina pool could recover at most 4/12 trials. This limit applies only to those retained poses. A useful cofolding model could contribute a new structure as well as select a different pose. Test those effects separately.

## What external data say

I matched Tables S10, S12 and S13 in [Suenaga and Okimoto](https://pmc.ncbi.nlm.nih.gov/articles/PMC13658129/) by kinase, inhibitor and PDB entry, then counted representative structures with reported ligand RMSD ≤2 Å. The authors fitted the kinase domain before measuring the ligand. The groups below use their experimental DFG labels.

| Reference | Complexes | Boltz-2 within 2 Å | Chai-1 within 2 Å | Possible exact Boltz training overlap |
| --- | ---: | ---: | ---: | ---: |
| All | 12 | 11 | 7 | 11 |
| DFG-out | 8 | 8 | 4 | 8 |
| DFG-in | 4 | 3 | 3 | 3 |

The Boltz-2 workflow used physics potentials and selected the structure closest to the median predicted log potency across ten predictions. Chai-1 used the highest aggregate score among five outputs. There was no matched potentials-off control in this comparison. All eight DFG-out pairs had a matching wild-type complex released before the reported Boltz cutoff. That makes memorization possible, without proving training membership. This is a retrospective calculation on other kinases. It cannot demonstrate better recovery on TRKC or compare these models directly to the 0.33 Vina panel.

[KinConfBench](https://pmc.ncbi.nlm.nih.gov/articles/PMC13538545/) found that ligand placement can agree with experiment even when the kinase conformation is wrong. For TRKC, keep ligand placement, DFG orientation, αC position and the integrity of the adjacent pocket as separate outcomes. An apparently correct pose in a collapsed DFG-out pocket needs structural review.

A [31-system linear peptide comparison](https://sciminer.tech/article/SciMiner%20Benchmarks%206%3A%20Protein%E2%80%93Peptide%20Prediction) reported 26/31 first-choice DockQ passes and 19/31 first-choice backbone RMSD passes for Boltz-2. This is one third-party benchmark. The leader can depend on the selected metric and panel. Chai-1 remains a useful comparator.

## How the pilot works

- **Designer source preview.** Open Tools → Ligand states and site preparation → Cofolding pilot. Switch the Vina pool and alignment. Select a cell to inspect the first recovered pose or the closest miss. The reference is already known, so this view is diagnostic.
- **Compute Scheduler.** Queue input export writes four pairs of public inputs using the observed receptor and CCD ligand. No personal records or experimental poses are passed to either model. The task runs locally without model downloads. Open the completed output folder for the README, inputs and hashes.
- **Returned predictions.** The offline checker accepts a single Boltz-2 mmCIF with the matching chain A and a chain B ligand with exact CCD names. It fits the receptor, transfers the ligand with that transform and selects the nearest Vina pose by symmetry-aware RMSD before accessing the experimental coordinates. The reference error of the direct prediction is reported separately. Rejecting ambiguous maps prevents artificially low errors from guessing atom correspondences. Chai-1 SMILES outputs still need an independently verified graph mapping.
- **Limits.** No neural inference ran. The preview has no inference button or automatic GPU routing. The four examples are small molecules. They cannot validate peptide docking. The export omits templates, external MSAs, waters and metal ions. The 1VFL example therefore omits catalytic zinc. In 6L8B, positions 265–273 are missing and the export joins the flanks. Treat that construct as a file-format check until the gap is resolved. The [Boltz instructions](https://github.com/jwohlwend/boltz/blob/main/docs/prediction.md) warn that single-sequence mode can reduce accuracy.

## Next experiment

1. **Feasibility.** Begin with MTH1, 6JVF plus VHS, the shortest receptor at 154 observed residues and a case where Vina missed every seed. Use the paired commands in the input archive. Run the same Boltz-2 release with identical inputs, seed 149 and five samples, toggling only inference-time potentials. Keep separate output folders. Measure peak device memory, elapsed time and any failed outputs. Record the weights, molecule cache and exact command. The single-sequence test checks execution. Repeat with matched, cached alignments before evaluating accuracy.
2. **Direct pose generation.** Choose each run’s top-confidence prediction before looking at any reference. Measure ligand error after receptor alignment, stereochemistry, clashes, internal geometry and protein state. Preserve unsuccessful attempts. Report best-of-five separately to distinguish coverage from selection. A single direct prediction reused against three Vina seeds counts once.
3. **Reranking.** Keep all existing Vina coordinates fixed. Compare the original first pose with the one closest to the cofolded ligand in the receptor frame. Record improvements and losses on the same targets. A confidence score describes the model’s own output and cannot directly score a Vina pose.
4. **Independent validation.** Put the old panels and the twelve published systems in development. Lock the primary endpoint, sample counts, tie-breaks and failure handling before examining new structures. Group related targets and scaffolds together. Check release dates, known templates and near-neighbor overlap against each model. Stratify DFG-in and DFG-out and include matched apo structures. Estimate uncertainty by resampling whole targets. Keep model-assisted ranking optional until it improves first-choice accuracy on new targets without sacrificing physical validity.
5. **Peptides.** Maintain separate linear, cyclic and modified test sets. Report interface DockQ and peptide backbone RMSD after receptor-only alignment. Verify bond closure, chirality, residue identity and any linkers. Model head-to-tail cyclization separately from side-chain bridges. Compare against unmodified inputs only as explicit controls. [Boltz-2](https://github.com/jwohlwend/boltz/blob/main/docs/prediction.md) supports polymer modifications and cyclic chains. Its affinity property accepts one small-molecule ligand. Peptide confidence, small-molecule affinity and pose accuracy require separate validation.
6. **Product integration.** Give Scheduler separate capabilities for input export, compatible inference hosts and result import. Preserve model version, seeds, MSA origin, timing and failures. Keep remote sequence submission opt-in. Designer should show predicted, experimental and Vina structures in separate layers with per-state checks. Investigator should keep predicted potency distinct from assay measurements.

## Hardware

The laptop reported a GTX 1650 with 4 GiB VRAM, about 2.4 GiB of free system memory and 7.84 GiB of free storage during inspection. [Chai-1](https://github.com/chaidiscovery/chai-lab#installation) expects Linux, CUDA and BF16. [Native BF16 requires compute capability 8.0 or higher](https://docs.nvidia.com/deeplearning/transformer-engine/support_matrix.html). The listed desktop cards and T4 are older. Chai-1 needs a suitable host for a supported run.

The [Boltz-2 checkpoints and molecule archive](https://huggingface.co/boltz-community/boltz-2/tree/main) total about 6.2 GB before extraction and environment setup. Use the GTX 1050 PC for staging. Free disk space does not increase GPU memory. The [upstream CPU issue](https://github.com/jwohlwend/boltz/issues/653) documents distorted bond lengths on some inputs. If using the [community fork](https://pypi.org/project/boltz-community/) for a CPU test, verify full precision and identify the implementation separately. Do not pool results from different backends.

## Reproduction

Use the Scheduler docking environment with Python, NumPy, SciPy, Gemmi and RDKit. The commands run from the evaluation kit root or the Scheduler source folder. The first command checks the pilot code using test coordinates. The second exports inputs only. The last two require a real predicted file and the [original article supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC13658129.1/44386_2026_86_MOESM1_ESM.docx), respectively.

```text
python -m unittest test_cofold_pilot test_cofold_comparison
python studio_cofold_pilot.py public-inputs
python state-study/check_cofold.py 6JVF_VHS path/to/selected_prediction.cif
python state-study/kinase_review.py 44386_2026_86_MOESM1_ESM.docx
```

Keep the evaluation kit local. Only the input archive belongs on a prediction host. The kit includes experimental references for scoring after pose selection.
