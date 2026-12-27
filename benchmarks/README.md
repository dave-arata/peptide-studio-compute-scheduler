# Can Designer recover an experimental ligand pose?

Designer 0.11.0 investigates [why the CDK2 searches failed](cdk2/diagnosis/README.md). The analysis compares the direction of each ligand, its internal shape, local refinement and paired global searches. It leaves the original panel and its failed searches intact.

Designer 0.10.0 adds an independent [CDK2 target panel](cdk2/README.md). It retains all 69 poses from eight rigid searches. None recovered a pose within 2 Å. The BRD4 data below remain separate.

This panel asks whether a generated ligand can return to an observed X-ray pose when the protein site is known. Each compound is tested in its own crystal receptor (redocking) and in the two receptors solved with the other compounds (cross-docking). The separate paired control permits one protein side chain to move. All searches go through Designer's local Scheduler worker.

## Results

**The highest-scoring pose did not reliably recover the crystal geometry.** All three reference ligands fit inside each search box. Only 1XB, the ligand from 4LRG, returned within 2 Å of its experimental position. In the two other receptors it did so among the first five poses, but the search ranked a different pose first.

| Rigid receptor test | Receptor–ligand pairs | Searches | Rank 1 within 2 Å | Any of top 5 within 2 Å | Median rank 1 RMSD |
| --- | ---: | ---: | ---: | ---: | ---: |
| Redock | 3 | 6 | 2/6 | 2/6 | 7.10 Å |
| Cross-dock | 6 | 12 | 0/12 | 4/12 | 7.14 Å |

The 18 searches produced 130 poses. The two seeds repeat the same input pair, so the counts describe three complexes. No success-rate estimate for unrelated targets follows from these data. Neither 73B nor 83T reached 2 Å even when inspecting every returned pose. Both limited sampling and the structural or chemical assumptions below deserve investigation before using this workflow to prioritize candidates.

**Paired side-chain control.** In the two additional 4LRG searches, allowing Ile146 to move changed the top 1XB RMSD from 1.17 to 1.02 Å for each seed. The largest Ile146 heavy-atom shift was about 4.79 Å in both poses. All four matched poses already met the 2 Å criterion. A small reduction in ligand error accompanied by a large side-chain displacement in one complex gives little evidence for a general advantage from receptor flexibility.

See the [per-search table](results/searches.csv), [per-pose table](results/poses.csv) and [paired control](results/paired.csv). Raw returned coordinates are in `results/{receptor}-{ligand}.json`, where both IDs refer to PDB entries. The control is in `results/paired.json`.

The [protocol record](results/protocol.json) contains the fixed search settings, success criterion and hashes of the ten raw output files and input manifest. The offline check compares these hashes and recomputes all three tables from the coordinates.

## Experimental inputs

These are X-ray structures of the first bromodomain of human BRD4. All three chains have a common set of 125 positions. The coordinates of the bound ligands are withheld from the docking jobs. Three structures of the same protein give a small test of pose recovery within a known binding site. They provide no independent protein-family test and no estimate of affinity.

| Receptor | Ligand and author residue | Resolution | Box center (x, y, z), Å |
| --- | --- | --- | --- |
| [4BJX](https://www.rcsb.org/structure/4BJX) | [73B](https://www.rcsb.org/ligand/73B), A1169 | 1.59 Å | 11.388, 3.819, 9.520 |
| [4LRG](https://www.rcsb.org/structure/4LRG) | [1XB](https://www.rcsb.org/ligand/1XB), A201 | 2.21 Å | 6.472, −18.957, −0.870 |
| [4CLB](https://www.rcsb.org/structure/4CLB) | [83T](https://www.rcsb.org/ligand/83T), A1170 | 1.60 Å | −12.541, 12.053, −6.448 |

- **Receptor.** Retain chain A, author residues 44–168. Keep blank and A alternate locations, clearing the alternate flag after selection. Exclude OXT, water, heterogens and input hydrogens. The resulting 1,047 heavy atoms per receptor go to Meeko for preparation.
- **Search input.** Read bonds, elements and charges from the wwPDB Chemical Component Dictionary (CCD). Assign stereochemistry from ideal coordinates, verify against the CCD isomeric SMILES and write a 2D input. All three CCD entries are neutral. No pH-specific ionization, alternative tautomers, water mediation or alternate-location sampling are modeled. These assumptions can affect recovery.
- **Reference.** Match observed ligand heavy atoms by CCD name, require unambiguous occupancy of 1 and check stereochemistry again. Reference files are used for evaluation only. The center of the 26 Å cube is the mean of four protein atom positions (Trp81 CZ2, Tyr97 OH, Asn140 ND2 and Ile146 CD1). No ligand coordinates enter the centering calculation.
- **Search.** Generate eight ETKDGv3 conformers with seed 73291 and select the lowest converged MMFF94s energy after up to 500 iterations. Two independent Vina searches use seeds 127 and 811, one CPU thread, exhaustiveness 2, a maximum of 9 poses and a 4 kcal/mol output range. This is a small desktop budget. A timing pilot at effort 8 was stopped before comparing any pose with the reference. All reported searches use the same lower effort. There was no parameter selection from the RMSD results.
- **Paired control.** Repeat the 4LRG redocking pair with only Ile146 movable. Backbone and Cβ anchors remain fixed. Record the largest heavy-atom displacement within the side chain for each top pose. Keep those two searches outside the rigid summary.
- **Evaluation.** For cross-docking, superpose the reference receptor onto the search receptor by least-squares proper rotation of the 125 matched Cα positions. Carry the reference ligand through the same transform. There is no subsequent ligand alignment. `ordered_A` uses the submitted heavy-atom order. `symmetry_A` is the smallest RMSD over exact graph automorphisms with chirality preserved. Distinct formal charges or bond orders are retained, including distinct resonance labels. The evaluator rejects truncated enumeration beyond 4,096 mappings. Each pose is measured in Å. RMSD ≤2.0 Å is a hit. **Rank 1** uses Vina's first pose for each seed. **Top 5** counts a hit anywhere in the first five returned poses, including when fewer than five are returned. Choosing the closest pose uses the known answer and cannot serve as a prospective ranking rule.

## Reproduce

Use Windows with the Scheduler's optional docking tools, including the Vina executable. Run these commands from the Scheduler directory. The first two checks work offline from the saved coordinates and do not dispatch jobs.

~~~powershell
.\.dockenv\Scripts\python.exe -B benchmarks\test_recovery.py
.\.dockenv\Scripts\python.exe -B benchmarks\evaluate.py benchmarks\results --check
~~~

Run all 20 searches again in a new, disposable local queue. This uses no device registrations, cloud connections or existing job history. The output directory must be new. Keep its raw coordinates to audit discrepancies across software versions.

~~~powershell
.\.dockenv\Scripts\python.exe -B benchmarks\recover.py "$env:TEMP\my-brd4-run"
~~~

To check the public inputs independently, run the optional network rebuild into a new directory. It checks the original PDB and CCD files and the derived structures against [SHA-256 hashes](fixtures/manifest.json). New deposit versions or different depiction libraries can change bytes.

~~~powershell
.\.dockenv\Scripts\python.exe -B benchmarks\rebuild_inputs.py "$env:TEMP\my-brd4-inputs"
~~~

The published run used Windows, Python 3.11.4, Vina 1.2.7, Meeko 0.9.0, RDKit 2026.09.3, NumPy 2.4.6 and Gemmi 0.7.5. The Vina binary digest and software versions are preserved in each raw result. Numerical or pose-ranking differences may occur between systems.

## Data attribution

The coordinate and chemical-component data are derived from the [wwPDB archive under CC0](https://www.wwpdb.org/about/usage-policies). The depositors and associated papers are C. Chung for [4BJX](https://doi.org/10.1371/journal.pone.0072967), S. Ravichandran and colleagues for [4LRG](https://doi.org/10.1021/ml4001485), and C. Chung and S. Atkinson for [4CLB](https://doi.org/10.1039/C3MD00285C).
