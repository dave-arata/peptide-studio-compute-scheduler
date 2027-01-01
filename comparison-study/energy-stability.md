# Reference values for residue interactions and stability

## Helical residue interactions

[Fisinger, Serrano and Lacroix (2001), Table 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC2373962/) compares three side-chain pairs separated by four positions. FI, KI and TI identify Phe, Lys or Thr paired with Ile. Each observation is the calibrated row derived by fitting AGADIR to the circular-dichroism data in Table 3. It is an experiment-informed estimate of a pair term. The measurements were made at pH 5 and 278 K. FI is zero to the paper's precision. The prediction uses the first Perla setting in Table 4 (two 5° steps, 303 K sampling). Negative coupling favors the helix. The baseline is zero coupling. The reported sensitivity ranges vary fitted helicity by about five percentage points and are not statistical confidence intervals.

## Unfolding stability

[Rothfuss and colleagues (2023), Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC10626973/) supplies all eight non-WT rows. Observations and predictions use columns four and five. The common WT is omitted because it defines the origin. The measured endpoint is the variant's unfolding free energy in water minus WT's value, from guanidine hydrochloride equilibrium denaturation tracked by circular dichroism at 25 °C. Positive values indicate stabilization. EmCAST used WT structure 6W2H. The baseline predicts no change. The reported experimental errors propagate deviations of fit results from three titrations. These are neither independent protein families nor 95% confidence intervals.

## Interpretive limits

All values are in kcal/mol. These are retrospective comparisons of published predictions with published outcomes. Peptide Studio did not run Perla or EmCAST. Neither panel is an independent validation of a Peptide Studio scoring function. Pairs from a single peptide series share controls. The UBA(1) variants were selected for favorable effects, and combinations reuse substitutions. Keep each endpoint in one family and suppress family-level generalization. The 1 kcal/mol threshold is a common display setting only. It exceeds the full spread of the three coupling estimates, so report errors against the zero baseline as well as threshold counts.
