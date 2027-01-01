# Peptide Studio Compute Scheduler

**Peptide Studio 1.0.0 release candidate** · [Windows wizard and quick setup](https://github.com/dave-arata/peptide-studio-designer/releases/tag/v1.0.0-rc.1) · [Queue checks](https://github.com/dave-arata/peptide-studio-designer/blob/main/SCHEDULER-ACCEPTANCE.md)

The integrated app includes Designer, Investigator, Campaigns and Compute Scheduler. Use this repository for the compute engine, worker setup and development. Concurrent submissions now reuse identical coordinates and reject conflicting inputs. Install the [Peptide Studio suite](https://github.com/dave-arata/peptide-studio-designer) for the current desktop interface. Design and review pipelines under **Investigator → Campaigns**. Compute Scheduler owns the queue, progress, task history, device settings and backups. Molecular library has eight optional identity policies. Choose **Group by molecular identity** to generate registration.csv with original row numbers, identifiers, group sizes, match reasons and available InChIKeys. The default is Off. Registration does not combine measurement rows. Extra CSV columns are opt-in. Review retained SDF properties before sharing. The optional local RDKit runtime also powers single-molecule previews in Designer. Large imports and registration run as checkpointed Scheduler tasks.

Campaigns can branch a plan, reuse verified outputs and monitor saved coordinator snapshots. Molecular library accepts CSV or SDF with optional gzip compression. Preview local rows, choose how to handle invalid records and resume verified batches. Use records.csv to reconcile the input, issues.csv to review omissions and summary.json to check hashes and units. Live remote reconnection and chemistry acceptance remain pending.

### Paired evaluation

A frozen Boltz-2 evaluation reserves one local held task per registered row. The queue returns the original ID on an identical duplicate and rejects conflicting settings. An ordinary copy starts outside the register. Review through the Scheduler evaluation endpoint to verify both the sealed report and the bytes of recorded prediction files. Keep the original queue, reference files and results together. The portable recount alone cannot remeasure a pose.

### Trajectory feature tracks

Choose **Add task → Trajectory feature tracks → Choose trajectory and atoms** in Peptide Studio. The form uses a completed Designer dynamics task on this computer. It stores the task identity, verified atom numbers, replicas, production window, stride and measurements. The local CPU uses the RDKit environment and reads the selected source blocks in place. No frame files are copied.

Each task supports up to 10,000 samples across replicas, or 2,000 when measuring shape or pocket volume, and at most 150,000 individual feature measurements. Reduce the window or increase the stride to fit these limits. The JSON report is limited to 16 MiB. The worker writes track.csv and track.json. **Open feature chart** checks the saved report and lets you export a CSV with additional mapping and provenance rows. Playback checks the exact source block before showing a linked frame.

**Pocket volume.** Supply 3–4,096 noncollinear fit atoms and either 1–32 center atoms or an XYZ position in the input frame. Each aligned frame uses a fixed spherical grid of radius 0.5–12 Å with spacing 0.25–2 Å. The probe adds 0–5 Å to the elemental radii. Only mapped protein heavy atoms count. Optionally omit up to 256 atoms from a second count on the same grid. The difference counts newly unblocked points, including no contribution where another atom still blocks the point. Missing observations remain empty. The JSON and Designer CSV preserve grid geometry, atom numbers, radii, preparation and trajectory IDs. The result measures local space and does not establish connectivity or ligand binding.

### Local peptide and chemical checks

The optional RDKit runtime checks small peptide conversions and reports chemical alerts from named filters or custom SMARTS patterns. The peptide preview accepts up to 64 residues and 512 atoms. These checks run locally without submitting a compute job or changing a campaign. Review any conversion warnings before exporting a sequence.

### Fragment and reaction tools

Designer passes small graph inspections, R-group comparisons, reaction reviews and combination previews to the local RDKit runtime. Use **Molecular library → Multi-site combinations** for larger work. Supply a mapped core with two to four sites and a local UTF-8 CSV with site, id and smiles columns. The preview shows up to six attempts. The cap counts attempted combinations, including rejected and repeated rows, before deduplication. The last site changes fastest.

The Designer handoff pins the source checksum and opens the task for review. Keep the file unchanged or review the new version. The task uses CPU checkpoints and retains its input rows in records.csv. The summary records the number beyond the cap. Cancellation stops output publication. A worker resuming a verified checkpoint checks the file, settings, chemistry code and RDKit version.

### Reviewed variations and peptide motion

Open **Structure variations** in Designer to stage a local .psvariation file. Molecular library checks its digest, helper versions, RDKit version and sample before processing up to 1,000 attempts. Repeated and rejected rows count. For some rules the count past the cap is unknown. Resuming regenerates the bounded list and skips committed rows. The staged file contains the source structure. Keep it local unless sharing is intended. These operations test graph transformations only.

**Peptide chemistry → Simulated motion** reads results from Replica comparison. New analyses start held. A comparison needs compatible simulation settings, production clocks and residue addresses. Keep both parent jobs and their analysis files available.

### Local pharmacophore and 3D measurements

Pharmacophore builder inspects a full-ligand Gobbi Pharm2D fingerprint or tests one supplied 3D pose against an editable spatial pattern. A bounded one-to-one assignment reports missing sites, failed constraints, exclusion contacts and inconclusive searches separately. New embeddings use the existing conformer queue.

The 3D properties inspector runs one local molecule at a time. The geometry engine isolates native surface and descriptor calculations in a bounded subprocess. A failed family is marked unavailable. The inspector checks the input hash, radius, atom order and charge sums before displaying results. Neither local preview requires a remote worker.

### Local pose and shape comparisons

Designer sends two 3D MOL records to the local chemistry runtime through Scheduler. The bounded previews use RDKit, NumPy and SciPy from the docking environment. They never start a queue worker or dispatch a calculation remotely. Source records stay unchanged. The optional heavy-atom preparation retains a map to the original input. Pose review keeps fixed-frame distances separate from fitted values. Shape review reports the supplied pair and two independently aligned copies. Each failed fit keeps its own error in the report.

### Conformer ensemble and minimization

Choose **Conformer ensemble and minimization → Choose molecules and settings** in Add task, or open **Conformer lab** in Designer. Review source states before scheduling a local CPU job. The .psconformers input contains the selected molecules, state choices and settings. Keep it with its checksum. Multiple source structures can be used together. Atom-specific constraints use one source at a time. No external service is involved.

The worker rechecks the engine and input, then writes shapes.sdf, shapes.csv and conformers.json. An empty or partially failed ensemble is possible. Review the report before using the structures. **Inspect conformers** reopens a completed task with the saved geometry, optimizer outcomes and state mapping. Candidate structures and energies are model outputs.

### Paired evaluation preview

A frozen plan in Designer creates a held local direct Boltz-2 task for each selected held-out case. Keep the evaluation receipt with the original case. The worker checks the exact inputs and references before execution and requires a staged model cache. Each setting uses one prediction with the same seed. Opening or reviewing the plan cannot start inference. The normal unplanned direct workflow still defaults to physics on.

The task report records the input checksums and both prediction settings. Resource observations cover the inference process peak resident memory and PyTorch peak CUDA allocations when available. Missing counters stay blank. The desktop audit reads the earliest matching submission and verifies the stored report checksum. Retain failed attempts and the original queue with the exported plan.

### Local compound search and comparison

Choose **Scheduler → Add task → Compound search and comparison** (`library_search`) or **Queue search** in Designer’s **Compound series** window. This local CPU task uses the docking environment’s RDKit installation. Choose an SDF or a CSV with a SMILES column and optional ID column. Both formats support gzip. A campaign can also use compatible output from a preceding stage.

1. Compare the collection, match an exact molecule, find structures containing a fragment, find smaller structures within a query or rank by fingerprint similarity. For a first test, choose **substructure** and enter `c1ccccc1` to find a benzene ring. Additional SMARTS constraints can require a core or exclude a pattern. Tautomer-aware matching requires a molecular query.
2. Choose the fingerprint, similarity metric, properties and optional representative selection. MaxMin, Leader, Butina and hierarchical clustering operate on the retained hits. Hierarchical clustering needs SciPy. Similarity measures the chosen molecular representation and cannot establish binding affinity.
3. Review the limits. The default scan budget is 120 seconds, checked between records. The default result limit is 500, adjustable from 1 to 512. Similarity searches retain the highest scores, breaking ties in source order. Other modes retain the earliest matching rows. The matrix and representative selection cover only those retained rows.

Open **Output** and check `summary.json` for settings, counts, warnings, hashes and the `limited` and `timedOut` flags. A timeout can leave matches undiscovered. Review `issues.csv` for unreadable records. The worker writes `results.csv` and `results.sdf` for retained hits, `matrix.csv` for pairwise similarities and `selected.csv` and `selected.sdf` for representatives. With selection set to None, all retained hits are selected. Use `selected.sdf` to pass the subset to a compatible downstream task.

Eligible substructure searches use an RDKit index in batches. Generic-group and tautomer-aware searches use exhaustive matching. **Keep local index for reuse** is off by default. Enabling it retains derived fingerprints and screening data under `runs/studio-queue/series-index`. Reuse depends on the input hash, RDKit and worker versions, column mapping and fingerprint settings.

**From a preview to Campaigns.** Designer can preview up to 64 records, 2 MiB of molecule text and 4,096 atoms in total. Check the desired hits and choose **Send to Campaigns**. Only complete molecules can transfer. The suite writes a verified `selection.sdf` and a `selection.json` manifest containing source IDs, hashes, settings and the RDKit version under `runs/studio-queue/inputs/series`. This adds a local **Molecular library** stage to the draft with canonical registration enabled and duplicate removal disabled. Review the stage before starting the plan. The handoff itself submits no job.

### Existing installations

The installation steps below are for the legacy WPF client and existing compute workspaces. The suite can continue using these workspaces.

Use the single **Peptide Studio** shortcut, then **Tools → Compute Scheduler** or **File → Research Campaigns**. The standalone WPF interface is retained for older workspaces.

**Boltz-2 prediction and pose ranking → Predict complex** starts with a protein sequence and ligand. Physics potentials are enabled by default for new direct predictions. Choose a local CPU or CUDA environment, a configured Linux host or manual Colab notebook exchange. Standard inference, matched on/off comparisons, model imports and optional reranking of saved Vina poses remain available. See [setup, reference checks and verification status](BOLTZ.md). The [paired validation protocol](boltz-study/README.md) compares five complexes under both settings. The [development controls](site-sensitivity/report.md) cover ring conformers, water, metal and state weights. The [cofold pilot](state-study/COFOLD-PILOT.md) separates missing poses from ranking errors.

Independent workers can publish [progress and results](TRACKED-TASKS.md) to the same Tasks, Queue and History views.

**Ligand states and site preparation** adds two local CPU workflows. Prepare conformers and alternative protonation and tautomer states for a selected compound, then review explicit coordinates and charge before docking. The separate [four-protein validation study](state-study/README.md) replays equal-budget searches and records 264 poses. The baseline recovered 2/12 at rank one and both alternatives recovered 1/12. The new strategies remain optional.

**Receptor ensembles and rescoring** runs a [paired study of five new proteins](context-study/README.md). It compares original and alternative receptor structures, with a matched chain removal control on a tetramer. It measures fixed-coordinate scoring, geometry flags and symmetry-aware errors. Run locally using the docking environment with Vina 1.2.7. The original coordinates and report are available offline.

**Fixed pose review.** Designer can rescore ordinary rigid Vina poses with Vinardo on the coordinator. The original ranks are preserved. The optional scoring receipt is checked against the returned pose files. Use **Docking → Poses** in the combined suite to export a single result with an Investigator site.

**Ligand geometry and ranking** runs the [five-complex benchmark](geometry-study/README.md) on local CPUs. The report compares rigid placement, a smooth optimizer, RDKit conformers, AutoDock Vina, Vinardo and consensus. Use the docking environment with Vina 1.2. The suite opens the recorded report offline without those dependencies.

For ordinary docking, the scoring selection is recorded with the calculation. Vina is the default. Vinardo changes search and ranking. Compare scores only within the same model.

**SSH recovery check.** The [opt-in Windows test](monitor_handoff.py) uses a dedicated disposable worker on an authorized SSH device. It interrupts only its own connection. The observed test recovered the original worker and ran one successor. It did not change the network adapter or account configuration.

**Receptor flexibility and pose ranking** compares the same 4,096 ligand placements per seed across three scoring methods. The [new panel](flex-study/README.md) recovered no first-ranked poses in 12 attempts. Use the integrated report to distinguish search, ligand geometry and scoring limitations. This local CPU study leaves ordinary docking unchanged.

**SSH recovery** can reattach the monitor to a tracked worker after a coordinator restart. A network interruption keeps monitoring pending. An unrecognized session, stale connected worker or replacement triggers review. Reattachment never issues a second launch. The isolated [outage rehearsal](campaign_ssh_recovery.py) uses a real local CPU job and simulated SSH transport. Use a disposable test environment for rehearsals. Existing untracked sessions still require review.

**Docking diagnostics** replays the [seven-complex panel](comparison-study/README.md) on a local CPU and records all 42 searches. Review the original and revised poses by seed in the integrated suite. The replay requires Node.js 22+, NumPy and SciPy. The bundled report opens without a job. Investigator also includes seven comparison panels with the original units, exclusions, baseline errors and family-level uncertainty.

**Protein partner docking** adds global rigid-body search and C2/C3 cyclic review. Select compatible chain groups, verify antibody CDR sites if masking contact rewards, and inspect distance violations. Results include all sampled transforms, representative memberships and unassigned trials. The integrated suite lets you reopen a pose on its original revision or export the trial table. Existing local and guided jobs remain readable.

**Blinded complex recovery** queues a [frozen seven-complex study](recovery-study/README.md) on a local CPU with NumPy and SciPy. The reference run and a clean Scheduler replay agreed across all 21 attempts. Zero of 12 held-out first-ranked poses met the 2 Å cutoff. Use **Open recovery report** in Queue or History to inspect the result and compare the separate transfer control.

**Motion and helicity** adds two local CPU tasks. Normal modes uses a uniform-spring Cα network with 4–1,000 sites, a 6–20 Å cutoff and up to 20 positive modes. Peptide helicity reads selected production frames from a completed Designer dynamics job. It measures consecutive backbone angles, keeps missing intervals separate and reports per-replica and per-site fractions with equal weighting across measurable replicas. From Queue or History, choose **Open motion report** to inspect or export the result. Offline reports retain summaries and selections. 3D trajectory playback needs the original verified source.

**Antibody numbering** now saves `numbering-map.csv` alongside `design-result.json`. The local CPU task uses the optional ANARCII environment. The table maps one-based observed positions to author residue numbers with insertion codes and the available IMGT, Kabat and Chothia labels. Region names follow IMGT. Unassigned chains retain a failure reason. Each row includes the engine version and input digest. [Designer’s isolated three-structure check](https://github.com/dave-arata/peptide-studio-designer/blob/main/examples/antibody-references.md) verifies the exported positions and the reference cache.

**Template and loop validation** runs on the local CPU with Node.js 22 or later. In **Add task**, choose the full panel to evaluate chain assignments and ten masked segments from the [bundled PDB entries](template-study/README.md). The job writes a short report, separate CSV tables for assignment and reconstruction, and a JSON record. The reference run recovered eight of ten first-ranked segments within 2 Å. Both six-residue attempts exceeded this threshold. Treat this as a short-loop regression check.

**Local residue refinement** runs on the CPU for a complete standard protein chain with no heterogens, hydrogens, alternate locations or cross-links. The chain must include OXT. The Designer tool uses one-based positions and converts them to zero-based indices for the Scheduler task. Choose up to 32 side chains or 1–12 consecutive internal loop residues. The task checks the input digest, fixed coordinates, saved report and source revision before results can be applied to a copy. Its restrained OpenMM energy describes the local model only.

Queue a protein structure check, prepare an OpenMM simulation, and review the output of each run in one Windows desktop app. The scheduler runs independently of [Peptide Studio Designer](https://github.com/dave-arata/peptide-studio-designer). It starts with an empty queue and one device, your computer.

## Structure search and modeling

With [Designer 0.23.0](https://github.com/dave-arata/peptide-studio-designer) installed, the task form opens its Peptide Explorer. Pick an entry and choose **Use in Scheduler**. Scheduler receives a PDB ID and loads the structure into its own cache. The standalone browser remains available on installations without a compatible Designer.

The local CPU task **design_variant_fold** accepts a reviewed human UniProt accession and a single amino acid substitution. Investigator also supplies a reference sequence checksum. The worker checks the accession, species, starting amino acid and model sequence. It writes a PDB model and JSON provenance into the job folder. Downloads use the public accession. The substitution is applied locally.

* **AlphaFold DB + OpenMM** uses the v6 reference structure, PDBFixer and local ff14SB minimization with the backbone fixed. It supports a complete reference sequence of 2–1,600 standard residues. The resulting side-chain model cannot establish a change in fold, stability or binding.
* **ColabFold single sequence** requires a local colabfold_batch executable and weights. It runs a single AlphaFold2 pTM prediction on CPU, for up to 600 residues. The optional engine needs separate installation. No remote MSA is requested.

## Get started

Use a writable folder on 64-bit Windows with the .NET Framework 4.8 WPF compiler, Windows PowerShell, and 64-bit Python 3.11 with the Python launcher. Keep at least 6 GiB free on the project drive for the dispatcher's space check. Long simulations can need much more.

For a first run, open PowerShell in the source directory and run

~~~powershell
.\setup.ps1 -Minimal -Proof
.\.venv\Scripts\python.exe -X utf8 test_scheduler.py
& '.\bin\Peptide Studio Compute Scheduler.exe'
~~~

The minimal setup installs the queue, structure inspector and NumPy for surface-area measurements. Other task forms remain visible and require additional packages. The proof renders the desktop views in `bin/`. The test creates a temporary project, submits a held inspection, releases it, runs a CPU worker and checks its report. It uses synthetic coordinates and leaves your own queue alone.

1. Choose **Add task** and select the structure inspection task.
2. Open a local PDB file. Optionally specify a chain and comma-separated residue numbers for a contact table. Choose **Browse** to compare seven [offline examples](molecule-examples/README.md), rotate the first model’s backbone and inspect chain details. Filter by molecule category, method, resolution or number of chains. Searching the wider RCSB archive requires internet access.
3. Choose this computer. Queue the task or hold it for review. Release held tasks when ready.
4. Open the completed task's folder. Read `report.txt` and `contacts.csv`. With no residue numbers or exact site selected, the report lists chain coverage and the table contains only its header.

For legacy WPF installations only, run `.\install.ps1 -Open` to create separate shortcuts. Keep the source folder in place. After editing the WPF files, close the app and run `.\build.ps1` to rebuild.

## Reconnect checks for Designer 0.20.0

Run `python -m unittest test_campaign_reconnect -v` inside the configured environment. The tests exercise the campaign database, session record and artifact checks against a simulated SSH worker. They inject loss of contact during monitoring and result download. The original task must finish without another launch, and a dependent stage must remain blocked when the result is corrupt.

A separate hardware exercise used an isolated queue and two short CPU validation stages on a registered Windows worker. The test closed only its monitoring connection after receiving status on each stage. Each worker launched once. Both reports came back over a second connection with their original task IDs. The coordinator and remote worker stayed up. A full machine restart is a different recovery case.

## Two-stage CPU check with Designer 0.19.0 or later

Open **Research Campaigns** with an empty plan and choose **CPU check**, or import the [portable example](examples/cpu-validation.pscampaign). Both stages use this computer by default. To test an SSH device, enable it as a destination, change each stage through **Edit task** and review the resulting plan. Import and preview do not dispatch work.

The first stage runs the full fixed panel. The second runs the short installation check only after the first report passes verification. Check that each completed stage links to its original task and report. A short installation check can complete without any usable structure pairs. Use the full panel for comparisons.

A separate physical SSH trial returned both reports under their original task IDs. The full repeat returned nine pairs in five groups, with no first choice within 2 Å by either method. [Inspect the repeat](https://github.com/dave-arata/peptide-studio-designer/blob/main/cpu-study/remote-comparison.json). The exercise tested normal delivery. The separate reconnect checks above cover a closed monitoring connection.

Run `python -m unittest test_validation_plan` for the isolated preview and target-permission checks. Use `python test_evaluation.py --timed` to exercise a disposable local worker and the SSH package locally. These checks use no live queue.

## Evaluate predictions with Designer 0.18.0 or later

In **Add task → Analysis**, choose a validation task. Both protocols use fixed, public structural data. They also work as campaign stages. Their settings stay separate from the current molecule. Open **Tools → Evaluate predictions** in Designer to view the bundled studies, start another run and select a completed report from this queue.

* **Time-matched loop validation** compares Guided and Long loop on the same nine structures. Three seeds receive six CPU seconds per method per structure. This runs locally or on an enabled SSH CPU with the required scientific libraries. The two-case installation check exercises the worker and can finish without a valid selection. Do not use it to evaluate accuracy.
* **Independent complex validation** tests three previously unused complexes. Run locally with NumPy, SciPy and Node.js 22 or newer on PATH. Install the optional docking environment for the two ligand trials. Missing ligand tools leave those cases in the report as failures. The [panel notes](structure-study/independent-study/README.md) explain each threshold.

Output includes `evaluation.json`. The readback checks the frozen protocol and case identities. Seeds and sites within one complex remain related observations. No measured affinity ranking is enabled. See the [Designer documentation](https://github.com/dave-arata/peptide-studio-designer#readme) for the experiment and assay workflow.

Run `.\.venv\Scripts\python.exe -B -X utf8 test_evaluation.py --timed -v` for a temporary local queue and a locally executed SSH worker package. Neither test submits to a live device.

## Run a reusable research campaign

**Campaigns** shows the stage, worker, progress, latest verified simulation checkpoint, analysis status and any reason a stage is waiting. Select a stage to find its queue job. The monitor is read-only. Use **Open editor** with [Designer 0.17.1 or later](https://github.com/dave-arata/peptide-studio-designer) connected to this same Scheduler folder to create, pause, resume or review plans. A separately deployed fixed study remains independent.

* Save a draft or exchange a version 1 .pscampaign file. The file contains settings and local paths. Transfer the referenced inputs separately and review the paths and workers before launch.
* Add tasks from the catalog. Each stage can wait for several earlier stages. Choose a previous output in a task field or use `@s1` for its output directory and `@s1/relative-file` for a file within that directory. Paths and settings that require an upstream result are checked again when it becomes available.
* Set an allowance per stage and a budget for the plan. Preview checks the sum against the budget and requires space beyond the 6 GiB disk reserve. The default non-dynamics allowance is one hour and 100 MB. Dynamics starts with 2 GPU hours or 24 CPU hours per simulated ns per replica, plus 256 MB per replica and 0.1 MB per estimated frame. Replace these rough assumptions with measurements from your system. They do not cap the running process.
* Select local or configured SSH computers. **Automatic** permits any compatible enabled worker. The editor excludes interactive notebook jobs. Plan-owned tasks keep their settings and destination policy. Reuse the run as a new draft to change them.
* The default gate records verified output checksums. Changes hold dependent work until the verified files are restored. For human review, choose the approval gate and inspect the output before approving. Completion-only gates omit the archive checksum check. Direct input files are fingerprinted. Direct input directories remain live.
* Run state is in the local queue database. Closing the windows leaves the dispatcher running. After an interruption, reopen Scheduler. Only a qualifying interrupted local dynamics task can auto-continue once from a verified checkpoint. Inspect failures and remote workers before restarting work. Deliberate campaign pauses persist. Progress is the unweighted mean across stages.

### Check recovery without touching a live queue

Run `python -m unittest test_campaigns test_pdb_browser` in the configured environment. With OpenMM installed, run `python campaign_recovery.py`. It starts a disposable Windows coordinator, interrupts a synthetic CPU simulation, tests a pause across a restart, damages and restores a copied trajectory block, and checks ten contiguous frame times and a single downstream analysis. Run `.\build.ps1 -Staging -CampaignProof` for the native monitor with synthetic queue data.

## Scientific tools

Run setup again without `-Minimal` to add dependencies to the same environment. You can combine the two optional switches.

| Command | What it installs |
| --- | --- |
| `.\setup.ps1` | OpenMM, PDBFixer, analysis, plotting and movie dependencies |
| `.\setup.ps1 -Cuda` | The same environment with OpenMM CUDA 12 support for compatible NVIDIA systems |
| `.\setup.ps1 -Docking` | Main environment plus a separate RDKit and Meeko environment |

For docking searches, obtain the Windows executable from [AutoDock Vina releases](https://github.com/ccsb-scripps/AutoDock-Vina/releases). Verify the download and place the executable at `.dockenv\Scripts\vina.exe`. It is distributed separately. GPU drivers are also separate. Benchmark your device with a short test before scheduling a large run.

The 18 task types cover antibody numbering, side-chain minimization, structure inspection, system preparation, benchmarking, dynamics, receptor and ligand preparation, library generation, docking, contact and pocket analysis, torsions, frame extraction, assay comparison, structure comparison, viewing and movies. OpenMM preparation uses Amber14 and TIP3P water. Single-chain mode removes other chains and heterogens and may repair short gaps. Select all protein chains with `*` for an intact standard protein assembly. This replaces water and rejects unsupported chemistry, ambiguous sites or missing internal residues. Check the prepared structure before interpreting a run. Docking scores alone do not establish experimental binding affinity.

## Designer integration

In [Designer](https://github.com/dave-arata/peptide-studio-designer) 0.5 or later, choose **Tools → Compute Scheduler** and select this installation. Designer 0.5.1 adds the standalone catalog and device settings in the docked and detached panes. **Add task** opens the full catalog. Choose **Hold until I release it** to review a standalone task before dispatch. **From design** submits a **Held** task tied to the active molecular revision. The Tasks view distinguishes live ns/day from previous measurements and checks configured SSH computers in the background. Use the dockable Scheduler pane for queue controls and playback of completed Designer dynamics runs. Check the queue and select **Release** to start each task. Editing a frozen submission is disabled. To change parameters, submit a new task from Designer or duplicate as a separate calculation in Scheduler.

- Structure inspection returns a digest-checked report. It works with the minimal installation.
- Antibody numbering uses the optional CPU ANARCII environment. Use `.\setup-numbering.ps1` with the Windows Python 3.11 launcher. The same environment can be shared by both programs.
- Side-chain minimization needs the full OpenMM installation and a complete standard chain without ligands or hydrogens. The task uses the author residue number and optional insertion code.
- Protein preparation returns an atom map for review. Designer requires a matching reviewed system before it can submit Dynamics. The reviewed chain scope must match the dynamics job. All-chain mode checks interchain contacts and disulfides. The check covers identity and continuity and cannot establish chemical correctness.

The Designer bridge stores revision-specific task links in the local queue database. It never releases a job automatically. The two CPU design tasks are also available directly through **Add task → Design**.

### Designer 0.17 · Inspect a reviewed site

For a mapped observation in Designer, check the structure revision, author chain, residue number, insertion code, contact radius and CPU destination. The inspection enters the queue **Held**. Release it in Scheduler after reviewing the request. Local and compatible SSH CPUs use the same inspection code. Automatic routing can send the frozen PDB to a configured remote computer.

You can also select **Add task → Structure inspection → Exact site** directly. Leave **Chain ID** and **Residue numbers** empty. The exact address selects just one protein residue while retaining contact partners on all chains.

| Exact site | Selected residue |
| --- | --- |
| `A:42:B` | Chain A, author number 42, insertion B |
| `A:42:` | Chain A, author number 42, no insertion |
| `:-1:` | Blank chain, author number −1, no insertion |

The first model must contain a unique matching protein site with a Cα atom. The inspector uses ATOM records and blank or A alternate locations. The report lists up to 30 nearest contacts within the radius. The CSV contains the full table, including adjacent residues. These distances describe the submitted coordinates only.

Designer verifies the task ID against the original revision, identity, PDB digest and settings before reopening a linked report. A retried task receives its own ID. Reconnect the original Scheduler queue and structure if the referenced task is unavailable. An independent standalone task does not acquire an Investigator link. Run `python -B -m unittest test_exact_inspection` in the configured Scheduler environment for local and packaged SSH checks with synthetic coordinates.

### Designer 0.16 · Long-loop sampling

In **Designer → Tools → Predict loop conformations**, choose Long-loop. Review the start count, seed list and ranking before releasing the held job. Eligible segments have 12–18 residues, a Cys and Trp on either side with the required atoms, a well-defined anchor frame and a 4.5–7.5 Å anchor Cα separation. Other selections use the Guided algorithm. The worker accepts **anchored-loop-v3** on local and SSH CPUs and keeps older methods available. The optional consensus-v1 ranking is unchanged. This CPU task does not allocate a Colab GPU.

[Review the nine-case test](https://github.com/dave-arata/peptide-studio-designer/blob/main/examples/sampling-validation.md) for retained-model and first-pick errors. No model in this set was within 2 Å of its reference. [See the suite roadmap](https://github.com/dave-arata/peptide-studio-designer/blob/main/SUITE-ROADMAP.md) for the distinction between the shared queue, research campaigns and Investigator projects.

### Designer 0.15 · Cross-run loop ranking

Choose **Rank models across runs** for a three- or five-seed Guided loop task in [Designer](https://github.com/dave-arata/peptide-studio-designer). The held local or SSH CPU job scores the combined candidate pool after sampling. It preserves the original geometry scores and model order. Existing plans with no ranking field keep their previous behavior. The same input PDB and batch.json can also be used in the standalone task editor.

The optional ranking field in settings is **consensus-v1**. The worker considers protein contacts, per-residue geometry penalty, distance to the nearest candidate in every other successful seed, and severe clashes. Lower scores are preferred within a job. A supporting seed has a Cα trace within 2 Å. A low distance can coexist with high experimental error.

With at least two successful seeds, design-result.json includes the ordered seed and model references, score, support count and RMS of nearest distances. With just one, the ranking is empty and the surviving models remain available. The CSV preserves within-seed ranks and adds consensus columns. The report identifies the overall first choice. [Long-loop comparison and limitations](https://github.com/dave-arata/peptide-studio-designer/blob/main/examples/rank-validation.md).

### Designer 0.14 · Guided loop search and seed comparisons

Choose **Tools → Predict loop conformations** in [Designer](https://github.com/dave-arata/peptide-studio-designer), then **CDR-H3** or a selected segment. Guided searches mix hairpin and ordinary starts where the flanks allow it. The worker revisits side-chain packing if a refined structure still has a close overlap. Classic plans and prior results remain readable.

One held CPU task runs 1, 3 or 5 consecutive seeds on a single compatible local or SSH worker. Each run has its own start count and model limit. The total is capped at 4,096 starts. Seed values wrap to zero after 2,147,483,647. Progress identifies the seed and search step. Check the task report for any failed searches. If every seed fails, the task fails. Otherwise the result contains all run records, and the compatibility model list contains the first successful run. The report includes the RMS of pairwise first-ranked Cα distances, median and range. Designer also shows that variation per residue. Low spread measures agreement, which can coexist with high structural error.

The [matched CDR-H3 comparison](https://github.com/dave-arata/peptide-studio-designer/blob/main/examples/h3-validation.md) covers seven previously unused H3 sequences. The longest case regressed. Consult the per-structure errors before using the models.

### Queue and review loop conformations

Start from a CDR in Designer or a contiguous selection of 2–18 internal protein residues. The **Predict loop conformations** task runs on a local or SSH CPU with NumPy. Automatic assignment uses compatible CPU workers. The desktop workflow creates a held task containing the frozen structure and a matching batch.json with independent site templates, start count, model limit and seed. Release it here. Open **Review loop models** from Designer's Scheduler history with the parent revision open. Repeating an identical submission on that revision can return the existing job. Choose a new seed for another search.

The worker samples trans-peptide backbones between fixed anchors, fits side chains jointly, and filters for distinct solutions. On success it writes design-result.json, loops.csv and report.txt. The output contains candidate coordinates and geometric penalties. It cannot determine affinity, rank biological activity or assign calibrated confidence. See [results and experimental controls](https://github.com/dave-arata/peptide-studio-designer/blob/main/examples/loop-validation.md).

Run `python -B -m unittest test_loop_model test_loops test_loop_rank` in the configured environment to test masked coordinates, packing, output validation and equivalence between local and packaged SSH workers. These tests use disposable local workspaces.

### Designer 0.12 and Investigator 0.2

**Antibody workbench** reuses the versioned variant batch protocol. Designer sends only the chosen substitutions against a frozen parent. A held CPU job can run locally or on a compatible SSH worker. Review completed contact changes in Batch variant design on the same parent revision. Numbering continues to use the local ANARCII installation. Contact counts provide a geometry check for one substitution at a time.

**MRI display intensity profile** is a CPU task. Investigator submits a held, local task bound to the dimensions and SHA-256 of a bundled display volume. Release the task here and refresh the profile in Investigator. The task also accepts an uncompressed unsigned 8-bit .bin file up to 64 MiB and its X, Y and Z dimensions. Use de-identified data approved for the selected device. Choosing an SSH target sends the input to that machine.

The worker saves a 256-bin histogram, a CSV of display values and counts, and a summary. The mean, median and nearest-rank 95th percentile include zero padding. Investigator also derives the median above zero from the histogram. These measurements describe the rescaled display data. They cannot quantify tumor burden or scanner signal. Run the volume tests with Python's unittest module and test_volume from the Scheduler source folder to check local readback and a packaged worker in isolation.

### Designer 0.11 variant batches and docking controls

**Variant contact comparison** takes a frozen parent PDB and a matching **batch.json** prepared by Designer. Start from **Tools → Batch variant design** in Designer, choose the sites and replacements and release the held task here. The standalone task also accepts these two matching input files for repeat runs. Each task compares 1–384 separate single substitutions. The worker runs on local or compatible SSH CPUs. It does not request a GPU. Run `python test_variants.py` for input, result and transport checks.

The output includes `variants.csv`, `report.txt` and `design-result.json`. Side-chain contacts are measured against the rest of the structure at a user-selected 2–8 Å cutoff. The count of pairs closer than 2 Å is a separate check. Each comparison uses one initial placement and a fixed backbone. Designer validates the submitted revision and result before drawing contacts. A variant with fewer close pairs may still be unfavorable after relaxation.

The [CDK2 follow-up](benchmarks/cdk2/diagnosis) separates search effort, starting shape and local scoring. The CPU jobs run in disposable Scheduler queues. Increasing Vina exhaustiveness recovered a pose within 2 Å in 7/8 searches, with 0/8 at rank 1. These results support continued review of alternative poses and do not establish a way to predict binding affinity.

### Designer 0.10 molecular surfaces and pose review

**Solvent-accessible surface area** runs on the local CPU or a compatible SSH worker with NumPy. Choose a PDB file, probe radius (0–3 Å) and sampling density (96–4,096 points per atom). Designer submits a held job with the coordinate revision and settings. The local preview is interactive and does not submit jobs. The worker returns `surface.csv`, `design-result.json` and `report.txt`. The Designer link checks the input digest, settings and area totals before showing results.

The [Shrake–Rupley method](https://pubmed.ncbi.nlm.nih.gov/4760134/) estimates the fraction of each expanded atomic sphere that is exposed. The worker uses Fibonacci sampling, a 1.4 Å default probe and 960 points per atom. It reads the first model, retains shared atoms and the highest mean occupancy alternate per residue, and skips water, hydrogen isotopes and unoccupied sites. Unknown elements use a reported 1.70 Å fallback radius. Limits are 12 MB and 100,000 retained atoms. Enclosed cavities can contribute. The chain burial total counts the loss on both faces. Ligands are grouped by their PDB chain ID.

Run `python test_surface.py` to check the geometry and execute an isolated copy of the SSH payload locally. It requires no remote account.

**Vina pose reports** now count receptor–ligand heavy-atom pairs closer than 2 Å for each returned pose, using moved side chains when present. Designer compares results for the same ligand and protocol across open aligned receptors. The [CDK2 panel](benchmarks/cdk2) adds eight CPU searches and 69 poses to the [BRD4 panel](benchmarks). None of these CDK2 poses recovered the crystal geometry at 2 Å. Compound affinity ranking remains disabled.

### Designer 0.9 docking and preparation

Use **Protein partner docking** to submit a rigid-body search for a multichain PDB. Choose fixed and moving chain groups, the search method, samples, seed and optional upper distance restraints. The worker requires NumPy and SciPy. Release held tasks in Scheduler. Pausing and resuming repeats the seeded search. [Fab recovery test and limitations](PARTNER_BENCHMARK.md)

Small-molecule docking supports paired rigid and flexible receptor files. In Designer select up to four eligible side chains and review the resulting pose-specific coordinates. The [experimental panel](benchmarks/README.md) includes all 20 CPU searches, input provenance, scripts and observed failures. Scores alone did not reliably recover the experimental pose.

The all-chain CHARMM36 path accepts one ATP⁴⁻ or ADP³⁻ with optional nonbonded Mg²⁺. Use @ATP or @ADP. Review the minimized coordination shell before starting dynamics. The synthetic ADP software fixture derives from the ATP fragment below by removing its terminal phosphate. It is not an experimental ADP structure.

### Designer 0.8 docking

Use `.\setup.ps1 -Docking` and install the Vina executable as described above. Open **Docking** in the matching Designer build, choose a small molecule, define the box and review which protein chains to retain. The **Dock** tab queues one held `dock_vina` job per selected ligand. Release a job in Scheduler to start local CPU preparation and a search for each seed. The public integration uses local CPU search. GPU dynamics and cloud compute are separate.

The task records the project revision and inputs. Meeko prepares a rigid protein receptor without input hydrogens or heterogens. Check the exclusions before interpreting a pose. The output includes `chain.pdb`, `target.pdbqt`, the prepared ligand under `ready/`, `protocol.json`, `all_modes.csv`, `top_ranked.csv` and `poses.sdf`. Return to the same structural revision in Designer and open **Poses** to inspect the results. A reference comparison requires 3D coordinates already in the receptor frame. RMSD uses corresponding heavy atoms without fitting or symmetry correction. A Vina search score alone cannot establish affinity.

Run `.\.venv\Scripts\python.exe test_ligand.py` for offline checks. To exercise Vina as well, run `.\.venv\Scripts\python.exe test_ligand.py --vina ..\designer\examples\1L2Y.pdb` with the path adjusted to your Designer files. This creates a temporary queue, uses the included synthetic ethanol test record and checks result integrity. It tests the software without measuring predictive accuracy.

### Designer 0.7 analysis

After a completed Designer dynamics run, choose **Analyze replicas** in playback to select measured sites, fit sites and optional contact partners. Release the held job from Scheduler. **View comparison** returns the linked result to the original trajectory. The standalone **Add task → Analysis → Replica comparison** form also accepts site lists such as `A:12,B:17A` and writes files directly into the new task folder.

This CPU task reads sampled production frames and checks the parent system, atom map and times. For an SSH target, the worker receives the mapped reference, analysis recipe and required trajectory blocks. Each block carries a checksum. For more than 20,000 transferred blocks choose a shorter interval or run locally. Each comparison is limited to 70,000 residue-by-replica rows including time blocks.

`replicas.csv` contains per-site Cα RMSF in Å and optional heavy-atom contact frequency. Each site counts once per frame if any atom falls within the inclusive cutoff of any partner. No periodic wrapping is applied. Results include the per-replica values, contiguous blocks and between-replica sample SD. `design-result.json` records the settings and input fingerprint. Adjacent frames can be correlated. Block variability alone cannot establish convergence.

New analyses also record within-run effective sample size, classical split R̂, half-to-half drift and periodic image warnings. A diagnostic sample is the aligned Cα displacement from the input or the contact indicator. Large traces are uniformly subsampled for these extra measurements and clustering, with a target of at most 8,192 frames per run and two million residue observations in total. RMSF and occupancy still use the full requested sample. Choose 1–12 clusters for aligned Cα k-means, or 0 to disable clustering. Designer can reopen representatives and export the frame assignments.

In Designer, **Compare jobs** checks author positions, fit and partner masks, production clocks, block count, cutoff, engine and simulation settings against a second job. Each analysis stays attached to its own input and its own trajectory. A new matching task is held until released. The exported comparison includes the component replica values, means, sample SD and signed differences. Short test trajectories demonstrate the workflow only.

### Protein assemblies and the ATP preset

Enter `*` in **PDB chain** to keep the supported protein complex. This mode accepts explicitly charged, unlinked, fully occupied NA and CL HETATM sites with matching atom, residue and element names. Check the report for the retained system particles and Amber14 TIP3P nonbonded parameters. These ions are outside the protein trajectory.

Enter `@ATP` to choose the CHARMM36 ATP⁴⁻ preset for a named protein chain or assembly. This fixes the ligand charge independently of the protein pH. It accepts one complete 31-heavy-atom ATP, water and optionally one fully occupied Mg²⁺ with resolved oxygen neighbors. It rejects unexpected heterogens, alternate ligand sites, incompatible connectivity and uncertain charge assignments. It checks the [ATP component graph](https://www.rcsb.org/ligand/ATP), ribose stereochemistry, CHARMM36 template and system particle charges, bonded terms and ligand mapping. Coordination is modeled nonbondedly. First-shell water oxygens are retained and the audit compares Mg–O distances before and after minimization. Check this review before releasing dynamics. Playback covers the protein only.

The software test fixture `atp-fragment.pdb` uses residues 131–134 and 143–147 from [PDB 1HCK](https://www.rcsb.org/structure/1HCK), two artificial termini pairs, a relabeled second fragment, GLN 131 alternate A, ATP, one water and a modeled fully occupied Mg²⁺. It tests parameterization and mapping on this fragment. It cannot validate binding energetics, other ligand states or other metals. Run `python test_cofactor.py --openmm` with the full engine installation to prepare and minimize it on one CPU thread.

### Moving a calculation

In Designer, select a queued job and choose a compatible computer. **Automatic** uses enabled, available computers. Inspection, side-chain minimization, protein preparation and dynamics support SSH. ANARCII stays local. For a running or paused calculation, transfer requires a supported Dynamics source and portable checkpoints. Native-only extensions stay tied to the original device.

A transfer pauses at a committed block and verifies local model files, frame times, trajectory and state. Only after the original worker stops can the destination continue. Transfer records and new seeds are saved under the job's `transfers` folder. The OpenMM State preserves positions, velocities, time, parameters and box. Random streams restart on a new device. Keep the same replica identity when analyzing a split trajectory.

**Fastest** uses measured throughput on comparable CUDA jobs. It requires two observations, discounts old samples, waits two minutes before moving and looks for a 20% gain. It avoids transfers during the final 5% of a run. Without measurements, the first available compatible device can start work. The scheduler continues to check availability in the background.

Run `python -m unittest discover` from this folder with the Scheduler environment. Tests use temporary queues and synthetic inputs. Run `python test_complex.py --openmm`, `python test_complex.py --ions` and `python test_transfer.py --openmm` in the full environment for short CPU checks of the multichain preparation and checkpoint restart.

## Scheduling and privacy

Queue state, device settings, recent paths and run artifacts are local to this installation under `runs/`. Treat this directory as private. Task folders can contain copies of your inputs. Closing the window allows the background dispatcher to continue. Pausing the queue stops new dispatches. Where supported, pause a running job separately and wait for its checkpoint. Cancellation retains existing output.

Optional SSH support is experimental. Add only computers you administer. The remote end needs Windows or Linux, a compatible NVIDIA driver, Python 3.11 with venv and pip, SSH/SFTP, and sufficient disk space. Check the server's ED25519 SHA256 fingerprint independently. Supply a path to an ED25519 identity file on your computer. This version has no password or key passphrase prompt.

**Adding a device writes to its home directory.** Setup uses a PeptideStudio folder, creates a Python environment and installs OpenMM and CUDA packages. Preparation may install PDBFixer, MDTraj and SciPy. Remote inspection, side-chain minimization, preparation, dynamics and replica comparison tasks transfer scripts and input data to the selected computer. Other tasks run locally. Newly added devices participate in automatic placement by default. Choose an explicit local target for private inputs. Idle-only operation is optional per device. Removing a device from settings leaves its remote files in place.

The public build includes no preconfigured remote machines, Google account integration, cloud sessions or research history. SSH, CUDA and docking depend on your hardware and external installations and are outside the local smoke test.

## License

[MIT](LICENSE). Third-party tools and downloaded data retain their own licenses.
