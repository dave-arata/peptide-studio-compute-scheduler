# Peptide Studio Compute Scheduler

Queue a protein structure check, prepare an OpenMM simulation, and review the output of each run in one Windows desktop app. The scheduler runs independently of [Peptide Studio Designer](https://github.com/dave-arata/peptide-studio-designer). It starts with an empty queue and one device, your computer.

## Get started

Use a writable folder on 64-bit Windows with the .NET Framework 4.8 WPF compiler, Windows PowerShell, and 64-bit Python 3.11 with the Python launcher. Keep at least 6 GiB free on the project drive for the dispatcher's space check. Long simulations can need much more.

For a first run, open PowerShell in the source directory and run

~~~powershell
.\setup.ps1 -Minimal -Proof
.\.venv\Scripts\python.exe -X utf8 test_scheduler.py
& '.\bin\Peptide Studio Compute Scheduler.exe'
~~~

The minimal setup installs the queue and structure inspector. Other task forms remain visible and require additional packages. The proof renders the desktop views in `bin/`. The test creates a temporary project, submits a held inspection, releases it, runs a CPU worker and checks its report. It uses synthetic coordinates and leaves your own queue alone.

1. Choose **Add task** and select the structure inspection task.
2. Open a local PDB file. Optionally specify a chain and comma-separated residue numbers for a contact table. The Protein Data Bank search requires internet access.
3. Choose this computer. Queue the task or hold it for review. Release held tasks when ready.
4. Open the completed task's folder. Read `report.txt` and `contacts.csv`. With no residue numbers selected, the report lists chain coverage and the table contains only its header.

Run `.\install.ps1 -Open` to add Desktop and Start menu shortcuts. Keep the source folder in place. After editing the WPF files, close the app and run `.\build.ps1` to rebuild.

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

### Moving a calculation

In Designer, select a queued job and choose a compatible computer. **Automatic** uses enabled, available computers. Inspection, side-chain minimization, protein preparation and dynamics support SSH. ANARCII stays local. For a running or paused calculation, transfer requires a supported Dynamics source and portable checkpoints. Native-only extensions stay tied to the original device.

A transfer pauses at a committed block and verifies local model files, frame times, trajectory and state. Only after the original worker stops can the destination continue. Transfer records and new seeds are saved under the job's `transfers` folder. The OpenMM State preserves positions, velocities, time, parameters and box. Random streams restart on a new device. Keep the same replica identity when analyzing a split trajectory.

**Fastest** uses measured throughput on comparable CUDA jobs. It requires two observations, discounts old samples, waits two minutes before moving and looks for a 20% gain. It avoids transfers during the final 5% of a run. Without measurements, the first available compatible device can start work. The scheduler continues to check availability in the background.

Run `python -m unittest discover` from this folder with the Scheduler environment. Tests use temporary queues and synthetic inputs. Run `python test_complex.py --openmm` and `python test_transfer.py --openmm` in the full environment for short CPU checks of the multichain preparation and checkpoint restart.

## Scheduling and privacy

Queue state, device settings, recent paths and run artifacts are local to this installation under `runs/`. Treat this directory as private. Task folders can contain copies of your inputs. Closing the window allows the background dispatcher to continue. Pausing the queue stops new dispatches. Where supported, pause a running job separately and wait for its checkpoint. Cancellation retains existing output.

Optional SSH support is experimental. Add only computers you administer. The remote end needs Windows or Linux, a compatible NVIDIA driver, Python 3.11 with venv and pip, SSH/SFTP, and sufficient disk space. Check the server's ED25519 SHA256 fingerprint independently. Supply a path to an ED25519 identity file on your computer. This version has no password or key passphrase prompt.

**Adding a device writes to its home directory.** Setup uses a PeptideStudio folder, creates a Python environment and installs OpenMM and CUDA packages. Preparation may install PDBFixer, MDTraj and SciPy. Remote inspection and dynamics tasks transfer scripts and input data to the selected computer. Other tasks run locally. Newly added devices participate in automatic placement by default. Choose an explicit local target for private inputs. Idle-only operation is optional per device. Removing a device from settings leaves its remote files in place.

The public build includes no preconfigured remote machines, Google account integration, cloud sessions or research history. SSH, CUDA and docking depend on your hardware and external installations and are outside the local smoke test.

## License

[MIT](LICENSE). Third-party tools and downloaded data retain their own licenses.
