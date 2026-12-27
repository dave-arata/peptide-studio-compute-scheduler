# CDK2 pose recovery · Designer 0.10.0

The [0.11 follow-up](diagnosis/README.md) separates orientation, search effort, starting geometry and scoring effects. These were retrospective experiments on the same structures. The original results below remain unchanged.

**None of the eight searches recovered the observed ligand pose within 2 Å.** The best of 69 returned poses was 2.55 Å from its reference. This is a negative result on a second target family. It gives no basis for using docking scores to rank new compounds by binding affinity.

| Test | Receptor–ligand pairs | Searches | Rank 1 within 2 Å | Top 5 within 2 Å | Median rank 1 RMSD | Best RMSD at any rank |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Redocking | 2 | 4 | 0/4 | 0/4 | 6.65 Å | 2.55 Å |
| Cross-docking | 2 | 4 | 0/4 | 0/4 | 6.92 Å | 2.77 Å |

All experimental poses fit inside the search boxes. No ligand–receptor heavy-atom pair was closer than 2 Å in any returned pose. The absence of severe close contacts failed to distinguish the crystal orientation from alternative poses. The protein structures were similar after alignment, with a Cα RMSD of 0.418 Å. These are two related inhibitors from the same study with repeated searches on each pair. Eight searches do not represent eight independent complexes.

## Scope and inputs

These human cyclin-dependent kinase 2 structures were held out from the earlier [BRD4 benchmark](../README.md). Candidate records were reviewed for observed chain completeness, heavy-atom inventory, occupancy, CCD graph consistency and compatibility with receptor preparation before the two entries were selected. The [input manifest](fixtures/manifest.json) specifies both entries, all four receptor–ligand pairings by Cartesian product of those entries, the protein anchors, search settings and acceptance criteria used before running the panel. No results were excluded. The binding site was known. The 3D ligand positions served as independent references for evaluation. They were absent from the temporary Scheduler requests. This is a retrospective test with public coordinates.

| Receptor | Component and author residue | Compound | Resolution | Search center in Å |
| --- | --- | --- | ---: | --- |
| [1E1V](https://www.rcsb.org/structure/1E1V) | [CMG](https://www.rcsb.org/ligand/CMG) A401 | NU2058 | 1.95 Å | 0.934, 29.299, 7.812 |
| [1E1X](https://www.rcsb.org/structure/1E1X) | [NW1](https://www.rcsb.org/ligand/NW1) A401 | NU6027 | 1.85 Å | 0.718, 28.610, 7.825 |

- Each receptor contains 2,334 heavy atoms in the 290 observed chain A residues (1–35 and 44–298). Residues 36–43 were unresolved in both structures. The gap was left open. OXT, the N-terminal acetyl cap, its link record, waters and other heterogens were omitted. The worker adds hydrogens and prepares a rigid receptor with Meeko. This simplified model does not reconstruct a complete native chain or reproduce the crystallization environment.
- Both known-site boxes used the centroid of four receptor atoms, Val18 O, Lys33 NZ, Leu83 O and Leu134 CG. Each was a 26 Å cube. The 2D input graph, bond orders and formal charges came from the wwPDB Chemical Component Dictionary. The observed ligand's 18 heavy atoms were mapped by atom name. Stereochemistry was checked against the CCD isomeric SMILES. The benchmark uses one chemical representation per ligand. Protonation, tautomer and water sensitivity remain untested.
- The [Scheduler harness](../recover.py) used an isolated Windows queue. It generated eight ETKDGv3 conformers with seed 73291 and selected the lowest converged MMFF94s energy after up to 500 iterations. Each pair used Vina seeds 127 and 811, one CPU thread, exhaustiveness 2, up to nine modes and a 4 kcal/mol output window. These modest settings match the BRD4 rigid protocol. Production software included Python 3.11.4, AutoDock Vina 1.2.7, Meeko 0.9.0, RDKit 2026.09.3, NumPy 2.4.6 and Gemmi 0.7.5.
- The [evaluator](../evaluate.py) fits all 290 matched receptor Cα atoms by a proper rigid rotation and translation. It carries the reference ligand into the search receptor frame, without fitting the ligand itself. Ordered and symmetry-aware heavy-atom RMSD are both reported. Recovery uses the lowest RMSD across exact chirality-preserving graph automorphisms, with a 2.0 Å inclusive cutoff. Top five means at least one recovery among the first five returned modes. The shortest-distance flag is diagnostic only. The offline audit checks all strict sub-2 Å heavy-atom pair counts independently by exhaustive distances at V2000 coordinate precision.

## Reproduce

The [per-search table](results/searches.csv), [per-pose table](results/poses.csv), [file digests](results/protocol.json) and four raw JSON files in the results directory contain every attempt. Blank first-hit ranks denote no recovery. The [CDK2 script](../cdk2_panel.py) verifies the input manifest, measurements, pose digests and contact counts. Run from the Scheduler source folder with the optional docking environment. The first three commands work offline and launch no jobs. The third assumes a sibling Designer checkout.

~~~powershell
.\.dockenv\Scripts\python.exe -B benchmarks\test_cdk2.py
.\.dockenv\Scripts\python.exe -B benchmarks\cdk2_panel.py
.\.dockenv\Scripts\python.exe -B benchmarks\cdk2_panel.py --check-example ..\designer\examples\pose-recovery-2.json
~~~

The next commands are optional. The first launches all eight searches in a fresh Scheduler copy, the second downloads public source records and checks regenerated inputs, and the last exports the verified published results. Use a new output path for each. Versions and hardware may affect results.

~~~powershell
.\.dockenv\Scripts\python.exe -B benchmarks\cdk2_panel.py --run "$env:TEMP\my-cdk2-run"
.\.dockenv\Scripts\python.exe -B benchmarks\cdk2_panel.py --rebuild "$env:TEMP\my-cdk2-inputs"
.\.dockenv\Scripts\python.exe -B benchmarks\cdk2_panel.py --write-example "$env:TEMP\my-cdk2-example.json"
~~~

## Attribution

Coordinate and component records are derived from the [wwPDB archive under CC0](https://www.wwpdb.org/about/usage-policies). Both structures accompany the [study by C. E. Arris and colleagues](https://doi.org/10.1021/jm990628o).
