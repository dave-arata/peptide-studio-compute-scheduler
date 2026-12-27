# Why the CDK2 docking panel failed

**The two largest problems were incomplete sampling and a scoring preference for the reversed ligand.** All eight original rank-1 poses pointed almost backwards. A broader search found some correct orientations, but the scoring function still preferred the wrong one. These results concern the specific CDK2 receptors, ligand representations and rigid model in the [0.10 study](../README.md).

## What moved?

Each ligand has an aromatic ring system and a cyclohexyl ring. We drew an axis between their heavy-atom centroids and compared its direction in each pose to the experimental reference in the receptor frame. A 0° angle means both ends point in the same direction as the reference. A 180° angle means the ends are reversed. The [pose table](poses.csv) reports direction, shape, hinge proximity and recovery for every pose.

| Receptor | Ligand source | Original rank-1 direction error | Original rank-1 RMSD in receptor frame | After superimposing ligands |
| --- | --- | ---: | ---: | ---: |
| 1E1V | 1E1V | 157° | 7.04–7.05 Å | 0.94–0.95 Å |
| 1E1V | 1E1X | 159–160° | 6.45 Å | 1.04 Å |
| 1E1X | 1E1V | 164° | 7.40–7.41 Å | 0.69–0.70 Å |
| 1E1X | 1E1X | 172° | 6.25–6.27 Å | 1.14–1.15 Å |

The last column measures internal shape after fitting away orientation and translation by a proper rigid rotation. **Only the receptor-frame RMSD counts toward recovery.** Both measures use all 18 heavy atoms, with exact chirality-preserving graph symmetry. The decline in error after fitting shows that placement dominated the top-pose error. Heteroatom positions on the ligand were also informative. A ligand N or O fell within 3.5 Å of a backbone N or O on both Glu81 and Leu83 in all four references and on neither residue in any original rank-1 pose. This is a proximity check. Hydrogen orientation and hydrogen bonding were not established.

Each reference was in the search box. The reference mapping matched the input graph, the heavy-atom identity check passed and both original redocking complexes failed even without any cross-structure alignment. None of the 69 original poses had severe close contacts under the strict 2 Å heavy-atom cutoff. Changing the clash filter or ignoring receptor alignment would therefore miss the main problem.

## What did the paired controls change?

| Global search | Returned poses | Recovered at rank 1 | Among top 5 | At any rank |
| --- | ---: | ---: | ---: | ---: |
| Original, effort 2 | 69 | 0/8 | 0/8 | 0/8 |
| Higher effort 8 | 72 | 0/8 | 5/8 | 7/8 |
| Crystal-derived shape, effort 2 | 64 | 0/8 | 2/8 | 2/8 |

The same four receptor–ligand combinations were searched with both original seeds. Each new global search was a held CPU job released into an isolated copy of Compute Scheduler. The [raw baseline](../results), [higher-effort results](effort), [bound-shape results](shape), [local controls](local), [per-search measurements](searches.csv), [local measurements](local.csv) and [digests](digests.json) preserve every attempt. The original 0.10 data are unchanged.

**Local score checks.** In each receptor we started separate Vina score-only and local-only calculations from the reference and both original first poses. Each started from its own heavy-atom coordinates with hydrogens rebuilt through the same Meeko preparation. The coordinate round trip was verified within 0.001 Å. The same Vina binary, CPU count, box and local seed 127 were used. All four reference starts stayed within 0.45–1.13 Å after local refinement. The eight wrong starts remained over 6 Å away. Each wrong start scored more favorably after local refinement than the corresponding refined reference by 0.585–1.312 kcal/mol in Vina score units. This compares scores within a given pair only. It does not measure affinity.

The reference-start calculations test whether a near-experimental local solution exists. They use the crystal geometry and cannot count as independent recoveries. More than one conformation or atom-typing choice can affect Vina scores. Receptor flexibility, missing waters, hydrogen placement and alternate chemical states were not tested. The results identify a model preference on this panel without attributing that preference to a single chemical cause.

**Search effort.** Raising only Vina exhaustiveness from 2 to 8 yielded 72 poses. Seven of eight searches recovered a pose within 2 Å, at ranks 4, 4, 4, 5, 5, 6 and 8. Five succeeded among the top five and none succeeded at rank 1. The seven recovered orientations were 1.8° to 13.1° from their references and all retained both hinge proximities. The first choices again pointed backwards. For example, 1E1V redocking with seed 127 returned a 1.10 Å match at rank 8 while the 7.04 Å rank-1 pose retained a more favorable score. This shows why higher effort alone cannot rescue a workflow that keeps only the top-scored pose.

**Starting shape.** We replaced each generated conformer with its experimental internal geometry, centered at the origin and reoriented by a cyclic permutation of its axes. Vina still searched the whole box with ligand torsions enabled at the original effort of 2. Two searches returned a correct pose, both at rank 3. All eight first choices still pointed backwards. This positive control uses reference information. It tests sensitivity to starting coordinates and preparation, including the choice to keep the supplied geometry. It cannot measure independent predictive performance.

**Hinge proximity alone also failed.** In the original 69 poses, four satisfied both proximity criteria. None of them recovered. Of 72 higher-effort poses, 13 satisfied both criteria and seven of those recovered. A geometric observation that helps explain failures is insufficient as a standalone rule for selecting a pose.

## Interpretation and reproducibility

The two inhibitors came from one study. Repeated searches are paired technical checks. None of the follow-ups validates a new protocol on independent structures. Keep scores separate from potency predictions. A new method should be tested against untouched receptor–ligand complexes with a prespecified rank cutoff, search budget and threshold. The original failures remain useful controls.

From the Scheduler source directory, use the optional docking environment described in the [original panel](../README.md). The first two commands verify the archive offline. The last creates new isolated Scheduler copies and requires a fresh destination. Only the temporary copy registers the local score-check task. The personal queue, production task registry and remote hosts are untouched.

~~~powershell
.\.dockenv\Scripts\python.exe -B benchmarks\test_cdk2_diagnosis.py
.\.dockenv\Scripts\python.exe -B benchmarks\cdk2_diagnosis.py
.\.dockenv\Scripts\python.exe -B benchmarks\cdk2_diagnosis.py --run "$env:TEMP\my-cdk2-diagnosis"
~~~

The [analysis](../../cdk2_diagnosis.py) verifies the original panel, recalculates receptor-frame errors and severe clash counts, checks engine versions and every local start, and produces the [Designer dataset](diagnostics.json). Each row includes the best geometric match at any rank for a single search. The local reference and original first-pose comparison fields repeat across control arms for convenience. They are the same 12 local trials throughout. The per-search results and the raw controls are descriptive. Their exact numerical values can change with versions or hardware.
