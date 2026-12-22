# Can local refinement recover the submitted Fab–lysozyme pose?

We used the [1FDL D1.3 Fab–lysozyme structure](https://www.rcsb.org/structure/1FDL) bundled with Designer. Chains H and L stayed fixed together. The worker moved chain Y as a rigid body. The same complex supplied the starting structures and the comparison coordinates. This is a controlled perturbation test on one structure. It provides no estimate of performance on unseen complexes or independently solved partners.

## Result

Two of five searches returned a first-ranked pose less than 2 Å from the input by mobile Cα RMSD. Both retained all 42 input residue contacts and introduced one heavy-atom pair closer than 2.2 Å. The remaining three searches increased RMSD relative to their perturbed starts. None of those three had a placement within 2 Å in the first five. A proximity check alone would miss the clashes.

| Seed | Start RMSD (Å) | Rank 1 RMSD (Å) | Lowest RMSD among five (Å) | Input contacts retained at rank 1 | Clashes at rank 1 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 123 | 6.599 | 0.863 | 0.863 | 1.000 | 1 |
| 234 | 6.449 | 9.009 | 7.661 | 0.143 | 0 |
| 345 | 6.597 | 8.309 | 7.270 | 0.238 | 1 |
| 456 | 6.534 | 6.912 | 6.912 | 0.429 | 0 |
| 567 | 6.370 | 0.863 | 0.863 | 1.000 | 1 |

These are five random starts for one complex. The 2 Å cutoff is a descriptive check for this example. The score has no affinity units. Recovery of the same geometry twice does not validate a therapeutic design or rank new binders.

## Reproduce

Use the full Scheduler environment with NumPy and SciPy. In the Scheduler folder run

~~~powershell
.\.venv\Scripts\python.exe -B -X utf8 test_partner.py
.\.venv\Scripts\python.exe -B -X utf8 test_partner.py --benchmark ..\designer\examples\1FDL.pdb
~~~

Adjust the last path to your Designer checkout. This test reads a file directly, uses the CPU and creates no jobs. Recorded with Python 3.11.4, NumPy 2.4.6 and SciPy 1.17.1. The input SHA-256 after LF normalization was `2f634d7f3d7e53edd4676afa6f782c9a1194e1d0373959fdaa5f0f605ef8d91c`. Different optimizer versions or numerical libraries can affect local minima.

## Method

1. **Perturbation.** For each seed, rotate chain Y by 20° around a random axis through its heavy-atom centroid and displace it by 5 Å along an independent random direction. The recovery perturbation uses a separate random stream. We supplied no patch labels or contact restraints.
2. **Search.** Evaluate the perturbed start and 127 random rotations and translations around it. Refine up to eight distinct candidates with bounded L-BFGS-B optimization of three rotation and three translation variables. Use the same local search as the ordinary refinement mode. The optimizer has no access to the inverse perturbation, reference RMSD or input contact map.
3. **Rank.** A dimensionless geometric score rewards contacts near element-specific separations and penalizes compressed heavy-atom pairs. The reward tapers to zero from 5 to 6 Å. Select up to five placements in descending score order with 1 Å minimum mobile Cα separation in the fixed frame. No water, hydrogen, solvent, protonation, entropy or induced-fit term is included.
4. **Compare.** Calculate chain Y Cα RMSD directly against the input without refitting. Count a contact once per cross-partner residue pair with a minimum heavy-atom distance at most 5 Å. Divide the number of recovered input contacts by the number in the submitted structure. Extra contacts do not reduce this fraction. Count clashes separately as cross-partner heavy-atom pairs under 2.2 Å.

In the separate **guided** mode, a patch on each partner defines an approach axis. The worker samples relative twists and tilts and slides the bodies to first contact. Patch membership increases geometric contact rewards. Optional distance restraints penalize each Å of excess above the submitted nearest-heavy-atom limit quadratically. The result includes measured distances and any violations. Antibody, peptide and protein selections share this rigid-body engine. It does not model CDR or peptide backbone flexibility.
