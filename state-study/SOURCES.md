# Ligand-state panel sources

Four mammalian proteins represent distinct binding regions and ligand chemistry. Each has a ligand-free receptor, a second crystal used to check water positions and a separate experimental answer. The last step of [preparation](prepare.py) extracts the experimental ligand coordinates and chain A Cα traces into a separate answer archive. Neither is included with the search inputs.

## Deposited structures

Links point to the [RCSB Protein Data Bank](https://www.rcsb.org/). Each PDB chain is author chain A. Numbers in parentheses are crystallographic resolutions in Å.

| System | Primary receptor | Water check | Experimental answer | Ligand and copy |
| --- | --- | --- | --- | --- |
| Human PIM-1 kinase | [1XQZ](https://www.rcsb.org/structure/1XQZ) (2.10) | [4JX3](https://www.rcsb.org/structure/4JX3) (2.50) | [5KGD](https://www.rcsb.org/structure/5KGD) (1.98) | [6SL](https://www.rcsb.org/ligand/6SL) A420, pyridylbenzimidazole |
| Human MTH1 / NUDT1 | [6JVF](https://www.rcsb.org/structure/6JVF) (1.73) | [6AA3](https://www.rcsb.org/structure/6AA3) (2.00) | [4C9X](https://www.rcsb.org/structure/4C9X) (1.20) | [VHS](https://www.rcsb.org/ligand/VHS) A1157, S-crizotinib |
| Bovine adenosine deaminase | [1VFL](https://www.rcsb.org/structure/1VFL) (1.80) | [1KRM](https://www.rcsb.org/structure/1KRM) (2.50) | [1NDW](https://www.rcsb.org/structure/1NDW) (2.00) | [FR2](https://www.rcsb.org/ligand/FR2) A1001, FR221647 |
| Human PPARγ ligand-binding domain | [6L8B](https://www.rcsb.org/structure/6L8B) (2.10) | [1PRG](https://www.rcsb.org/structure/1PRG) (2.20) | [7AWC](https://www.rcsb.org/structure/7AWC) (1.74) | [BRL](https://www.rcsb.org/ligand/BRL) A501, rosiglitazone |

All unbound inputs lack an organic ligand. The bovine enzyme retains a native zinc ion in the deposited structure. The support crystal 1KRM contains a different ligand, and 6AA3 includes zinc and sulfate. Only protein Cα and water positions are used from the support crystals.

## Site definitions

The center is the arithmetic mean of the Cα positions at the listed residues in each primary receptor. The links give background on the binding region. These input landmarks were selected before docking. Author numbers can differ between structures. Phe62 of 1VFL corresponds to Phe65 of 1NDW.

| Region | Primary receptor positions | Center in Å (x, y, z) |
| --- | --- | --- |
| [PIM-1 hinge and ATP site](https://pmc.ncbi.nlm.nih.gov/articles/PMC3480357/) | 44, 52, 67, 104, 120, 121, 123, 174, 185, 195 | 72.80, 34.21, −3.43 |
| [MTH1 nucleotide pocket](https://pmc.ncbi.nlm.nih.gov/articles/PMC5054044/) | 9, 27, 33, 72, 81, 83, 117, 119, 120, 123, 139 | 26.32, 8.00, −15.61 |
| [ADA active site](https://pubmed.ncbi.nlm.nih.gov/16060665/) | 12, 14, 17, 62, 65, 66, 70, 181, 182, 211, 214, 238, 262, 292, 295, 296 | 46.30, 48.84, 23.49 |
| [PPARγ ligand-binding cavity](https://www.nature.com/articles/hr201217) | 247, 281, 282, 285, 286, 288, 289, 323, 326, 327, 330, 341, 342, 363, 449, 473 | 17.18, 19.30, 14.27 |

The ligand graphs and ideal atom coordinates come from the PDB Chemical Component Dictionary. The SDF element sequence and coordinates must match the CCD ideal positions to within 0.002 Å per Cartesian component. Atoms are reordered by CCD atom name before writing the MOL block. The isomeric SMILES must agree after writing and reading that block. All four supplied graphs have zero net formal charge. The experimental solution species may differ.

## Water and ion hypotheses

Superpose the support crystal on the input crystal by fitting chain A Cα atoms sharing author residue numbers. Consider water oxygens in both crystals at occupancy ≥0.5, with a blank or A alternate-location label. An input water must lie within 7 Å of the center and 3.5 Å of a protein N or O. Match oxygen positions within 1 Å. Resolve competing matches greedily by shortest displacement and retain at most three sites nearest the center. Use each primary oxygen at its original coordinates.

| Input and support | Shared Cα atoms | Cα RMSD | Water IDs, input → support | Oxygen displacement |
| --- | ---: | ---: | --- | --- |
| 1XQZ and 4JX3 | 274 | 0.3970 Å | A326 → A438, A320 → A444 | 0.8290 Å, 0.0154 Å |
| 6JVF and 6AA3 | 154 | 0.6893 Å | None | — |
| 1VFL and 1KRM | 349 | 0.8136 Å | None | — |
| 6L8B and 1PRG | 261 | 0.8233 Å | A562 → A500, A547 → A550 | 0.6341 Å, 0.9558 Å |

The metal filter accepts primary Mg, Ca or Zn within 7 Å at occupancy ≥0.5. Only Zn A501 in 1VFL passes. Its distances to His14 NE2, His12 NE2, His211 NE2 and Asp292 OD1 are 2.00, 2.10, 2.21 and 2.42 Å. The archive keeps the ion and waters separate from protein coordinates. A recurring oxygen does not establish water orientation, occupancy during binding or the benefit of retaining that water. A metal coordinate alone cannot model coordination energetics.

## Missing regions and limitations

Protein preparation retains observed C, N, O and S atoms with positive occupancy and a blank or A alternate-location label. PDB records use standardized occupancy and temperature-factor columns. No atoms are built for unresolved loops. The observed amino acids in all four inputs had their expected heavy-atom counts. Meeko assigned all retained residues using its templates. No other deposited protein chain had an atom within 9 Å of these centers in the asymmetric units.

| Input | Unresolved positions from REMARK 465 | Local interpretation |
| --- | --- | --- |
| 1XQZ | 14–31, 309–313 | Terminal regions only |
| 6JVF | 1–2 | N terminus |
| 1VFL | −1–0, 350–354 | Terminal regions only |
| 6L8B | 195–204, 265–273 | The nearer Cα flanking the 265–273 gap lies 14.14 Å from the center. The actual loop trajectory is unknown. |

The gap list in the input records internal numbering jumps or Cα separations above 4.5 Å. Terminal omissions are reported separately here. Cys285 in 6L8B has two side-chain conformations at 0.50 occupancy each. Only A is retained. Its sulfur position differs by about 2.35 Å from B. These choices and limited receptor sampling constrain any conclusions.

## Reproduction

[panel.json](panel.json) records SHA-256 digests for each of the 20 source files and both decoded archives. Use `https://files.rcsb.org/download/{filename}` for PDB records and `https://files.rcsb.org/ligands/download/{filename}` for CCD CIF and ideal SDF files. Archive revisions can change exact file contents. The original preparation used Python 3.11, RDKit 2026.09.3, NumPy 2.4.6 and Gemmi 0.7.5.

Run these commands from this directory in the docking environment.

```text
python prepare.py SOURCE_DIRECTORY REBUILT_DIRECTORY
python check_rms.py COMPLETED_JOB_DIRECTORY
```

[check_rms.py](check_rms.py) checks the prediction file hashes and accepts a separate report path as its second argument. It shares amino-acid correspondence with the evaluator. It recomputes global and site-local receptor rotations independently using [SciPy](https://docs.scipy.org/doc/scipy/reference/generated/scipy.spatial.transform.Rotation.align_vectors.html), then checks named and symmetry-corrected global errors and symmetry-corrected local errors using [RDKit CalcRMS](https://www.rdkit.org/docs/source/rdkit.Chem.rdMolAlign.html). It does not fit the predicted ligand to the experimental ligand.
