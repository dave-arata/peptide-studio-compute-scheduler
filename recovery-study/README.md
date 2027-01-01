# Recovery from unbound coordinates

**None of the 12 held-out first-ranked poses met the 2 Å criterion.** All 21 searches completed. A second, disposable Windows Scheduler installation reproduced the saved JSON byte for byte. This establishes reproducibility for this environment. The geometric scores do not establish placement accuracy or binding affinity.

## Results

The [report](results.json) retains every planned complex, seed, representative transform, member ID and unassigned trial ID. In the table, **best** spans the five retained ranks over all three runs. **Transfer** uses the answer to position the unbound partner. Its error quantifies the residual difference after fitting that partner to the known bound placement. It is a separate control and never contributes to a hit. All errors below are in Å.

| Complex | Unbound protein and partner | Split | First pose for seeds 127, 331, 557 | Best | Transfer |
| --- | --- | --- | --- | ---: | ---: |
| [1AHW](https://www.rcsb.org/structure/1AHW) 5G9 and tissue factor | [1FGN](https://www.rcsb.org/structure/1FGN) LH + [1TFH](https://www.rcsb.org/structure/1TFH) A | Development | 68.63, 61.86, 48.10 | 46.74 | 1.39 |
| [1WEJ](https://www.rcsb.org/structure/1WEJ) E8 and cytochrome c | [1QBL](https://www.rcsb.org/structure/1QBL) LH + [1HRC](https://www.rcsb.org/structure/1HRC) A | Held out | 55.68, 42.99, 41.17 | 23.01 | 0.35 |
| [3MXW](https://www.rcsb.org/structure/3MXW) 5E1 and hedgehog domain | [3MXV](https://www.rcsb.org/structure/3MXV) LH + [3M1N](https://www.rcsb.org/structure/3M1N) A | Held out | 27.76, 67.04, 67.87 | 24.87 | 0.46 |
| [3PTB](https://www.rcsb.org/structure/3PTB) trypsin | [2PTN](https://www.rcsb.org/structure/2PTN) A + [BEN](https://www.rcsb.org/ligand/BEN) | Development | 3.93, 2.55, 3.04 | 1.84 | 0.07 |
| [1STP](https://www.rcsb.org/structure/1STP) streptavidin | [1SWB](https://www.rcsb.org/structure/1SWB) A + [BTN](https://www.rcsb.org/ligand/BTN) | Held out | 6.82, 2.95, 7.44 | 2.95 | 1.21 |
| [3HS4](https://www.rcsb.org/structure/3HS4) carbonic anhydrase II | [2CBA](https://www.rcsb.org/structure/2CBA) A + [AZM](https://www.rcsb.org/ligand/AZM) | Development | 7.04, 5.45, 4.84 | 2.78 | 1.18 |
| [2DRI](https://www.rcsb.org/structure/2DRI) ribose-binding protein | [1URP](https://www.rcsb.org/structure/1URP) A + [RIP](https://www.rcsb.org/ligand/RIP) | Held out | 8.56, 6.35, 5.90 | 3.56 | 0.05 |

For every complex the first-ranked rate is 0/3. The corresponding 95% Wilson interval is 0–56.15% per complex. This describes seed-level uncertainty. Three seeds on one complex are repeated computational trials. Conclusions about other structures require a larger independent set. A single lower-ranked trypsin pose passed the threshold on a development example. The workflow does not promote a lower rank using the experimental result.

## Split and blinding

- The antibody pairs follow the [protein docking benchmark 5.5](https://zlab.wenglab.org/benchmark/benchmark5.5.html) by Guest and colleagues. The study files contain transformed excerpts from the PDB entries linked above. The exact source hashes, chain mappings and CCD conformer selections are in [panel.json](panel.json) and [prepare.py](prepare.py).
- A first six-case run included 3HS4 in the test partition. A subsequent check of the [older transfer study](https://github.com/dave-arata/peptide-studio-designer/tree/main/pose-transfer) identified prior exposure. The final manifest moves 3HS4 to development and adds 2DRI to the test set. The other six searches retained their original seeds, inputs, scores and ranks. This was an amended internal validation, without prospective third-party blinding. The initial panel SHA-256 was `a49d575f1879c5521c4583b01c5ffe30ffeabcde84a493bf75da2178109571d9`.
- The two partitions share no listed coordinate source, assigned antibody family, or exact RDKit Murcko scaffold. For each development/test comparison, the input check also rejects 85% or higher heavy-chain similarity over the first 110 observed residues or 90% or higher antigen or receptor similarity. These checks count identical residues in a deterministic global alignment divided by the shorter sequence length. They guard against close duplicates within this panel. They cannot rule out all biological relatedness or prior exposure in external tools.
- Before prediction, Scheduler verifies the [manifest](panel.json) and the uncompressed input hash. Each search receives only unbound data and the fixed settings. All predictions and execution failures are written to `predictions.json` and hashed before the scoring phase reads the separate reference archive. This separation is implemented in code. The answers remain public for reproduction.
- The final [worker](../studio_recovery.py) compares the complete ordered case and seed list, checks membership exactly once for each sampled ID and records unassigned trials. A failed attempt remains in the denominator. Queue review verifies the report digest stored with that job.

## Measurement

**Antibodies.** Select protein heavy atoms from independently solved partners. Keep the Fab chains together. The global rigid-body search samples 64 orientations per seed without a supplied epitope, mask or pair restraint. Score rank is fixed before measuring RMSD. Align the bound receptor Cα sites onto the corresponding unbound coordinates. Compare the transformed mobile Cα sites directly without refitting. Only exact sequence matches enter the least-squares fits. Coverage below 75% of the longer chain or 20 or fewer matches prevents scoring.

**Ligands.** The control uses a rigid ideal conformer from the PDB Chemical Component Dictionary in a known pocket. Only the ideal coordinate columns are used. The pocket center is the mean of specified Cα landmarks selected by the study author in the unbound structure. These include [reported ribose-site positions](https://pmc.ncbi.nlm.nih.gov/articles/PMC3676853/). The protocol samples 512 orientations and centers within ±5 Å per axis. A simple distance score rewards contacts near 3.6 Å and penalizes overlaps below 2.8 Å. Compare by CCD heavy-atom name after receptor alignment. Equivalent atom permutations are not minimized. The 3HS4 reference uses AZM A 701. This baseline neither calls Vina nor searches the entire receptor.

**Interpretation.** The report retains five score-ordered representatives wherever possible. A member must fall within 2 Å of a representative in the receptor frame. A predicted hit uses the first representative at or below 2 Å RMSD. This deliberately strict internal cutoff is not a general classification of acceptable docking. Both tracks omit cofactors, waters, flexibility and additional assembly chains. Pocket location is supplied for the ligand track. Repeated global partner trials and the ligand baseline measure different tasks and should be interpreted separately.

## Reproduction

Open **Tools → Blinded complex recovery** in Peptide Studio. Choose the Scheduler run control, then reopen the completed study from Queue or History. The shipped report works offline. Running the panel requires NumPy and SciPy in the local CPU environment. No patient data, remote devices, network or external docking program are required.

To reproduce directly from a clean Scheduler checkout with its normal dependencies, run the following in the repository root.

~~~powershell
.\.venv\Scripts\python.exe -B -X utf8 test_recovery_panel.py
.\.venv\Scripts\python.exe -B -X utf8 -c "import studio_recovery as r; r.run(r.KIND, dict(protocol=r.PROTOCOL), 'recovery-replay')"
~~~

To rebuild the frozen inputs, place the PDB files, CCD CIFs and ideal SDFs named in the manifest in one directory. Run `python recovery-study/prepare.py source-directory new-directory` in an environment with RDKit. Compare the generated manifest and uncompressed hashes before replacing any data. Updated PDB or CCD releases may differ.

The panel SHA-256 is `f698c797618973be15ad8a2fb91a5da1fb6fbf3114cf5367dcb0934c73ba5587`. The reproduced prediction SHA-256 is `e5976880bd2fda7631c2cb4ebd2267a4222bc9198c384c219c6022b190ac2f9d`. The release report SHA-256 is `8b8cd2599ae4b0d568920e57ca44d83a44b80aba5dde5210d5dbc2ad2c62ac8f`. Numerical libraries and platform differences can change floating-point values.
