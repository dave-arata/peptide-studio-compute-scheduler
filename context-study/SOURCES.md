# Receptor selection and preparation

This panel asks how well an experimental receptor can place a ligand whose bound coordinates are withheld during search. Five proteins each have an unbound input, a second experimental input and a third structure used for evaluation only. The panel was selected for known sites and availability of these records. It is an internal retrospective test, and the seeds are repeated searches on the same proteins. The [manifest](panel.json) records each source file hash, the two data hashes and the three seeds.

## Which structures were used?

The first two columns of PDB entries are the inputs. The final structure supplies only the answer for the stated ligand and a chain A Cα trace. All links point to the [RCSB Protein Data Bank](https://www.rcsb.org/).

| Protein | Initial receptor | Alternative receptor | Experimental answer | Ligand and copy |
| --- | --- | --- | --- | --- |
| Human adipocyte fatty acid-binding protein | [3RZY](https://www.rcsb.org/structure/3RZY) | [7FZA](https://www.rcsb.org/structure/7FZA), cubic apo crystal | [5Y0G](https://www.rcsb.org/structure/5Y0G) | [8JL](https://www.rcsb.org/ligand/8JL) A200 |
| Human transthyretin | [3CFM](https://www.rcsb.org/structure/3CFM) | [3D2T](https://www.rcsb.org/structure/3D2T), diflunisal removed | [3TCT](https://www.rcsb.org/structure/3TCT) | [3MI](https://www.rcsb.org/ligand/3MI) A128, tafamidis |
| Human galectin-3 carbohydrate recognition domain | [3ZSL](https://www.rcsb.org/structure/3ZSL) | [3ZSM](https://www.rcsb.org/structure/3ZSM), room-temperature apo crystal | [5EXO](https://www.rcsb.org/structure/5EXO) | [5SY](https://www.rcsb.org/ligand/5SY) A302 |
| Rat GluA2 ligand-binding core | [1FTO](https://www.rcsb.org/structure/1FTO) | [1FW0](https://www.rcsb.org/structure/1FW0), kainate removed | [1FTM](https://www.rcsb.org/structure/1FTM) | [AMQ](https://www.rcsb.org/ligand/AMQ) A428, AMPA |
| Human BACE1 catalytic domain | [1W50](https://www.rcsb.org/structure/1W50) | [1W51](https://www.rcsb.org/structure/1W51), L01 removed | [5I3V](https://www.rcsb.org/structure/5I3V) | [68M](https://www.rcsb.org/ligand/68M) A404, aminoquinoline |

Two alternatives are also unbound. The other three keep the protein geometry observed with a different ligand. This distinction matters because a measured difference could reflect crystal conditions, ligand-induced geometry or missing atoms. It does not isolate a molecular mechanism of flexibility.

## How the search sites were defined

A site is the arithmetic mean of Cα positions at the specified PDB author residue numbers. The residue lists below are panel choices that span established binding regions, including surrounding positions. They were fixed before docking. Neither the experimental ligand centroid nor interactions from the withheld coordinates define these centers. Numbers refer to the deposited constructs, including the GluA2 core. The same numbers were used in both receptor forms. The links provide background on site identity.

| Binding region | Chains | Residue landmarks | Matched Cα count and fit error |
| --- | --- | --- | --- |
| [FABP4 cavity](https://pubmed.ncbi.nlm.nih.gov/28810126/) | A | 19, 23, 25, 32, 40, 55, 57, 59, 75, 93, 106, 116, 126, 128 | 131 · 0.640 Å |
| [Transthyretin thyroxine site](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0006290) | A and C | 15, 17, 106, 108, 110, 117, 119 on both chains | 115 · 0.152 Å |
| [Galectin carbohydrate site](https://www.sciencedirect.com/science/article/pii/S0165614723001268) | A | 144, 158, 160, 162, 165, 174, 181, 184, 186 | 138 · 0.242 Å |
| [GluA2 agonist cleft](https://pmc.ncbi.nlm.nih.gov/articles/PMC1760717/) | A | 61, 89, 91, 96, 138, 142, 143, 193, 196 | 257 · 1.483 Å |
| [BACE1 active site](https://pmc.ncbi.nlm.nih.gov/articles/PMC6151429/) | A | 30, 32, 33, 35, 71, 72, 108, 198, 228, 230, 231, 232, 235 | 372 · 0.865 Å |

[Preparation](prepare.py) aligns the second input to the first by least squares over all common chain A Cα positions, using a proper rotation. All shared chain A numbers match in amino acid identity. The fit errors above quantify that receptor alignment. The same transformation applies to all retained chains. Bound answer coordinates are aligned separately after predictions have been sealed.

## Assembly choices and omissions

For transthyretin, biological assembly 1 uses deposited chains A and B plus the second BIOMT operation in REMARK 350 to create C and D. The A/C interface defines one of the two binding sites. The single-chain control removes B, C and D **after** computing the tetramer center. In [3TCT](https://www.rcsb.org/structure/3TCT), A128 has two symmetry-related positions, each deposited at 0.25 occupancy. The primary answer uses alternate location A. The sensitivity analysis takes the smaller symmetry-corrected displacement for A or B at this site. It does not switch to the other binding site.

For the four other pairs the PDB author assembly for the selected construct is monomeric. Only chain A is included. A fragment such as GluA2 here represents the isolated binding domain. This experiment cannot assess the full channel.

The input retains observed protein C, N, O and S atoms with positive occupancy and residue numbers ≥1. Alternate locations are blank or A, except for 3D2T A119, where the only observed side chain is C. Coordinates are stored to 0.001 Å with standardized occupancy and B-factor columns. No missing loops or side chains are built. Water, ions and other HETATM records are removed. Ligands use ideal heavy-atom coordinates and chemistry from the PDB Chemical Component Dictionary. All five supplied ligand graphs have zero net formal charge. Microstates and pH were not varied.

[The input audit](audit_inputs.py) checks for unexpected heavy-atom counts in observed residues with any atom within 8 Å of each center. No short counts were found in these spheres. No omitted protein chain in the deposited asymmetric unit entered the same region. This is a local check and cannot establish that a complete biological assembly or hydration network has been reproduced. The 8 Å sphere does not span the whole 22 Å docking cube.

| Pair | Ordered water records removed within 8 Å, primary / alternative | Other nearby omitted records | Internal numbering gaps in the input |
| --- | --- | --- | --- |
| FABP4 | 16 / 0 | None | None |
| Transthyretin | 20 / 2 | Diflunisal (1FL) in the alternative | Alternative B and D 99–103 |
| Galectin-3 | 12 / 8 | None | None |
| GluA2 | 5 / 9 | Kainate (KAI) in the alternative | None |
| BACE1 | 16 / 4 | L01 in the alternative | Primary and alternative A158–167, plus alternative A311–313 |

No metal or additional cofactor fell inside the audit radius on the selected source chains. Water counts use deposited residue IDs and include symmetry copies for transthyretin. The observed chain ends and incomplete residues outside this region can still affect calculations. Meeko template failures retain observed heavy atoms with approximate types, and each search records affected residue IDs.

## Reproduce the inputs and check the answers

Download each filename in the manifest’s `sources` object, preserving case and original bytes. PDB files use `https://files.rcsb.org/download/{filename}`. CIF and ideal SDF files use `https://files.rcsb.org/ligands/download/{filename}`. Source records can change after deposition. Compare hashes before treating rebuilt files as identical. The archived inputs were built using RDKit 2026.09.3, NumPy 2.4.6 and Gemmi 0.7.5.

From this directory, run the following with a separate output directory.

```text
python prepare.py RCSB_DIRECTORY REBUILT_DIRECTORY
python audit_inputs.py RCSB_DIRECTORY
python check_rms.py COMPLETED_JOB_DIRECTORY
```

The [independent distance check](check_rms.py) also accepts a report path as a second argument if it is stored separately. It checks prediction-file hashes, shares the residue correspondence with the study, refits the receptor with [SciPy](https://docs.scipy.org/doc/scipy/reference/generated/scipy.spatial.transform.Rotation.align_vectors.html) and compares all three error fields using [RDKit CalcRMS](https://rdkit.org/docs/source/rdkit.Chem.rdMolAlign.html). It never fits the ligand to the answer. With no alternate position the third field repeats the symmetry result. The original run had 457 poses, including 108 with two answer positions. All 1,371 reported error fields agreed within 0.000000005 Å.
