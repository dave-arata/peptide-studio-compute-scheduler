# Receptor flexibility and pose ranking

**No method recovered a top-ranked ligand pose within 2 Å on the new panel.** All three returned a qualifying pose among the five retained candidates in 3 of 12 attempts. The result does not support changing standard docking defaults. This is an internal held-out comparison on four receptor–ligand pairs. Each pair was run with three seeds. It does not estimate performance on antibodies, TRKC or clinical outcomes.

In Peptide Studio choose **Tools → Receptor flexibility and ranking**. Select **Queue study · local CPU** to reproduce the [report](results.json) offline. The new study runs through Scheduler with NumPy and SciPy and uses only the bundled structures. History and Queue reopen a verified completed run. The CSV lists each method, complex and seed, including failures. The controls remain separate.

## What changed

All methods use the **same 4,096 ligand placements per seed** in a specified binding site. This isolates ranking and receptor adjustments from candidate generation. The baseline is the exploratory Sobol search and local minimization introduced in the 0.29 [diagnostic replay](../comparison-study/README.md), not the original 512-placement search. The ligand retains its ideal CCD conformation. We report displacement of matching heavy atoms in Å after aligning the receptor by matching Cα sites. Atom-name matching does not minimize over chemically equivalent permutations.

1. **Baseline.** Rank using the previous contact score. Preserve the local search settings and up to five geometrically diverse representatives.
2. **Reranked.** Saturate the reward per atom, account for polar atom geometry and penalize overlaps. Retain a small preference for the original score with a 0.10 slope and a maximum penalty of one score unit.
3. **Flexible.** Apply the new score and allow up to three receptor residues per placement to change χ1. The search considers up to 12 eligible sites near the pocket and tries ±15°, ±30° and ±120° rotations, with movement costs and receptor clash checks. This is a greedy local test with a fixed backbone. The ligand does not translate or rotate again in response to the new receptor geometry. Scores have no binding-energy units.

The development cases were [3PTB](https://www.rcsb.org/structure/3PTB) and [3HS4](https://www.rcsb.org/structure/3HS4). The baseline recovered 3/6, with 4/6 after reranking and 4/6 after receptor changes. The gained hit was 3HS4 seed 331. No top pose in that development set required side-chain motion. We froze [the ranking function](../studio_flex_rank.py) before running the new panel.

## Independent panel

| Receptor and experimental reference | Ligand | Closest placement in any search | Best possible rigid fit to the answer | Top hits per method | Five-pose hits per method |
| --- | --- | ---: | ---: | ---: | ---: |
| T4 lysozyme L99A [4W51](https://www.rcsb.org/structure/4W51) → [9R4G](https://www.rcsb.org/structure/9R4G) | [Indole](https://www.rcsb.org/ligand/IND) | 0.36 Å | 0.02 Å | 0/3 | 3/3 |
| BRD4 [4LYI](https://www.rcsb.org/structure/4LYI) → [4J0R](https://www.rcsb.org/structure/4J0R) | [Dimethylisoxazole derivative](https://www.rcsb.org/ligand/1H2) | 2.45 Å | 1.85 Å | 0/3 | 0/3 |
| HSP90α [1YER](https://www.rcsb.org/structure/1YER) → [1UY7](https://www.rcsb.org/structure/1UY7) | [Purine derivative](https://www.rcsb.org/ligand/PU4) | 2.66 Å | 2.13 Å | 0/3 | 0/3 |
| Serum albumin [1AO6](https://www.rcsb.org/structure/1AO6) → [2BXD](https://www.rcsb.org/structure/2BXD) | [Warfarin](https://www.rcsb.org/ligand/RWF) | 1.75 Å | 0.85 Å | 0/3 | 0/3 |

The answer-informed control superposes the ideal ligand directly on the reference. It is evaluated after prediction and excluded from the hit counts. For 1UY7, the rigid conformer cannot meet 2 Å with this mapping, even with perfect placement. This case stays in the denominator. For 4J0R a rigid fit could barely qualify, but none of the placements reached it. In 9R4G the five-pose list always contained a close solution. In 2BXD close solutions were sampled but never retained. Six misses therefore implicate ranking or candidate retention and six reflect search coverage or ligand geometry.

| Endpoint across 12 seeded attempts | Baseline | Reranked | Flexible |
| --- | ---: | ---: | ---: |
| Mean first-pose RMSD | 6.18 Å | 6.31 Å | 6.10 Å |
| First pose within 2 Å | 0 | 0 | 0 |
| Any returned pose within 2 Å | 3 | 3 | 3 |
| Any sampled endpoint within 2 Å | 6 | 6 | 6 |

Among 49,152 placements, 45,829 accepted at least one penalized side-chain change. The first pose used one or more changes in only three runs, all 2BXD. The small mean difference cannot establish improvement. The primary endpoint failed on all four complexes. Local refinement reported optimizer nonconvergence in 100 of 384 subsearches. Each run retained the same baseline endpoints for all arms and records its warnings. The objective is an approximate geometric score without explicit water, metal or electrostatic treatment. Further tests should separate internal ligand conformation, side-chain sampling, alternate receptor structures and optimizer behavior on another untouched set.

## What was held back

- The [manifest](panel.json) defines receptor chain A, named ligands, source hashes, three seeds (137, 383, 593), sample budget, partitions and endpoint. The specified Cα landmarks are in [the preparation script](prepare.py). This is known-site docking. Independent means new coordinate sources and scaffolds within this study, not third-party blinding.
- Compared with the earlier ligand panel and with each preceding new case, no exact coordinate ID, CCD ID or nonempty RDKit Murcko scaffold was reused. The largest identity estimate was 65% using matched residues in a global alignment divided by the shorter observed sequence length. This is a duplicate check. It cannot demonstrate absence of all biological relatedness.
- To rebuild the study, place each source file listed in the manifest in one folder. The PDB files come from the [RCSB archive](https://www.rcsb.org/) and the CIF and ideal SDF files from the Chemical Component Dictionary. Run `python -X utf8 flex-study/prepare.py INPUT_FOLDER NEW_OUTPUT_FOLDER` in an RDKit environment. Verify the source hashes before comparison.
- [The worker](../studio_flex_validation.py) verifies inputs and records all trial transforms, rankings and side-chain moves. It checks ligand placements are identical across arms and writes the 18 compressed prediction files and their digests before opening reference coordinates. A separate Scheduler run reproduced all results and the final report checksum on the release laptop. Numerical differences are possible on other machines.
- [1STP](https://www.rcsb.org/structure/1STP) and [2DRI](https://www.rcsb.org/structure/2DRI) repeat familiar controls with the old seeds, 127, 331 and 557. All three methods recovered 2/6 first poses, both for biotin. No prior control contributes to the 12 independent-panel attempts.
