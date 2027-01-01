# Retrospective controls on the 0.32 panel

These are development checks on five structures with known answers. The new four-protein validation panel is excluded. The calculations measure geometry only. They do not dock a ligand, estimate a pKa, or rank compounds.

## Does a different receptor shape make room?

For each of the [five earlier pairs](../context-study/SOURCES.md), align the experimental structure to the unbound receptor using chain A Cα positions. Carry the bound ligand along with this transform and leave it fixed. The primary deposited ligand position is used in the transthyretin case.

Use the intersection of chain, residue ID, amino-acid name and atom name in the original and prealigned alternative receptors. Require a shared N, Cα and C at each retained position. Apply exactly this mask in all four conditions. For the side-chain exchange, include residues with a side-chain atom within 8 Å of the transferred ligand in either receptor. Define a local frame at Cα using Cα→C and the N–Cα–C plane. Transport observed side-chain coordinates into the other backbone frame. Keep the receiving backbone atoms, including carbonyl oxygen. Side chains outside the 8 Å selection remain on their own backbone.

Count heavy atom pairs closer than 75% of summed van der Waals radii. Compare the second and third columns with the first. The fourth contains the observed alternative coordinates. The transplants are hypothetical geometry controls. They are not minimized structures. Side-chain bond geometry, neighboring loops and the backbone can interact, so the two isolated differences need not add up to the full change.

| Experimental structure | Original | Exchanged side chains | Alternative backbone with original local side chains | Alternative |
| --- | ---: | ---: | ---: | ---: |
| 5Y0G | 2 | 2 | 3 | 3 |
| 3TCT | 0 | 1 | 0 | 2 |
| 5EXO | 0 | 1 | 0 | 0 |
| 1FTM | 8 | 32 | 1 | 6 |
| 5I3V | 39 | 26 | 43 | 31 |

The GluA2 transfer had eight overlaps on the original receptor. Replacing nearby side chains alone raised the count to 32, while switching backbone frames and retaining the original local side chains reduced it to one. The fully alternative structure had six. The large spread suggests sensitivity to coupled domain and side-chain geometry. BACE1 remained obstructed in all four configurations. Its side-chain transplant also produced one protein–protein pair below 1.5 Å between different residues after excluding C–N pairs. This warns against interpreting its lower count as a physically stable improvement. The primary transthyretin coordinates already had two such close pairs.

## Do the sampled ligand shapes resemble the deposited ligand?

For each ligand and each of the previous three seeds (149, 401 and 613), call [enumerate_states](../studio_microstates.py) with up to six states including the input and three retained conformers per state. Every accepted molecule has the original one-based heavy atom order. Fit each generated shape directly to the experimental ligand by an optimal proper rotation and translation, minimizing heavy-atom RMSD over stereochemistry-preserving symmetries of the original CCD graph. This explicitly removes placement and orientation. It answers whether a known shape is available for docking. It cannot show whether a search would find or rank that pose.

The baseline is the first conformer of the supplied state for the same protein and seed. For protonation or tautomer controls, compare the first accepted conformer of each eligible state and record the closest fit in that family. For ring changes, require an alternative input-state conformer with at least 0.20 Å of measured ring displacement. Counts and baseline averages are limited to rows where that comparison exists. A ring change may accompany other torsions. Each best-fit choice uses the answer after generation and favors larger candidate sets. It cannot establish a preferred chemical state.

| Geometry check | Eligible trials | Closer than baseline | Paired baseline mean (Å) | Compared mean (Å) |
| --- | ---: | ---: | ---: | ---: |
| Best supplied-state shape | 15 | 11 | 1.582 | 0.832 |
| Alternative ring | 1 | 0 | 1.280 | 2.497 |
| Protonation alternative | 12 | 8 | 1.687 | 1.331 |
| Tautomer alternative | 9 | 7 | 1.909 | 1.473 |
| Best across all choices | 15 | 14 | 1.582 | 0.626 |

The 178 retained shapes show that conformer selection changes the error even without changing ligand chemistry. Only one trial supplied an alternative ring conformation meeting the criterion in the original state, so this panel cannot establish the value of ring diversification. The lower best-case error across chemical states is an upper bound on what these candidates could offer with perfect knowledge of the answer. It is not an improvement in docking accuracy.

## Reproduce the controls

Run `python development.py` from this directory using the docking environment and the bundled 0.32 context-study files. [development.json](development.json) retains the previous panel hash, RDKit version, state descriptions, one-based atom maps, conformer diagnostics and four-way contact counts. Each result is a repeated measurement on one of five receptors. The eligible subsets differ across geometry checks.
