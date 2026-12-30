# mdflow

[![License](https://img.shields.io/github/license/BILAB/mdflow)](https://github.com/BILAB/mdflow/blob/main/LICENSE) [![Release](https://img.shields.io/github/v/release/BILAB/mdflow)](https://github.com/BILAB/mdflow/releases/latest) [![CI](https://github.com/BILAB/mdflow/actions/workflows/ci.yml/badge.svg)](https://github.com/BILAB/mdflow/actions/workflows/ci.yml)

English | [日本語](README.ja.md)

**mdflow** runs **AMBER-force-field molecular dynamics (MD)** for soluble and membrane-embedded enzyme–substrate complexes from one structure and one `system.yaml`. It covers topology preparation, staged MD on `pmemd`, `sander`, or OpenMM (optionally accelerated with NVIDIA cuPotential), **MM/PBSA** (Molecular Mechanics/Poisson–Boltzmann Surface Area) and **MM/GBSA** (Generalized Born) binding-energy estimates, trajectory analysis, snapshot extraction from saved trajectory frames, and reproducible HTML/Markdown reports. The Python package, CLI, and agent skill are all named `mdflow`.

<img src="docs/figures/overview.svg" alt="1. Inputs: system.yaml paired with either the structure of an enzyme–substrate complex (CIF or PDB) or prebuilt parm7 and rst7 files. 2. prepare solvates and neutralizes a CIF/PDB complex (ff19SB, OPC, GAFF2), or imports prebuilt parm7 and rst7 files, writing one shared topology to a_top/. 3. For each independent replica (rep01 to rep03, locally or submitted to HPC via mdflow submit), mdflow runs minimize (b_min/, 2 stages), equilibrate (c_eq/, NVT + 8 NPT; 10 ns default, about 50 ns recommended for large complexes), the equilibration gate before the next MD stage, optional rest_pr (d_rest_pr/, 50 ns default) and pre_pr (e_pre_pr/, gradual restraint release, about 10 ns default) when restraints are configured, production (f_pr/, unrestrained by default, 200 ns default), and mmpbsa (g_mmpbsa/, GB or PB binding energy). 4. From the trajectories (md.nc) and analysis.yaml, mdflow analyze, mdflow sample, and mdflow report produce analysis/, snapshots/, and report.html." width="840">

## Quick start

### 1. Install

```bash
git clone https://github.com/BILAB/mdflow
cd mdflow
conda env create -n mdflow -f conda-env.yml   # installs AmberTools from conda-forge
conda activate mdflow
pip install -e '.[report]'                    # adds plotting and HTML/Markdown reports; .[mcp] is optional
```

`conda-env.yml` installs AmberTools (`tleap`, `antechamber`, `cpptraj`, `sander`, `MMPBSA.py`, `packmol-memgen`). If you install from a released wheel (`pip install 'mdflow[report]'`), AmberTools must still be installed separately; examples and docs are bundled under `<env>/share/mdflow/`. For production runs, install `pmemd` (the default MD engine) separately from <https://ambermd.org/GetAmber.php>; see [Engines and AMBER builds](docs/engines.md) for `pmemd`, `sander`, and OpenMM.

### 2. Verify your installation (1UBQ)

From the repository root with the `mdflow` environment active, run the bundled 1-replica CPU `sander` check (equilibration gate disabled for speed; ~25 s):

```bash
cd examples/1ubq_protein && mdflow run -c system.yaml --to production
```

### 3. Run your own system

For a new soluble complex using `pmemd`:

```bash
mdflow init mysys                      # writes starter mysys/system.yaml
cp my_complex.cif mysys/complex.cif    # place your input structure
# edit mysys/system.yaml (set input.pdb, engine, custom ligand files, and mmpbsa partition if needed)
mdflow run -c mysys/system.yaml --to production   # omit --to production to run MM/PBSA as well
mdflow status -c mysys/system.yaml
```

Choose the guide matching your system before editing `system.yaml`:

| Starting point | Guide |
|---|---|
| Soluble complex from CIF or PDB | [Configuration](docs/configuration.md) and [`examples/trypsin_benzamidine/`](examples/trypsin_benzamidine/README.md) |
| Membrane protein in a Lipid21 bilayer | [Membrane proteins](docs/membrane.md) (start a fresh YAML rather than adding to `mdflow init`) |
| Pre-built AMBER `parm7` and `rst7` | [Systems built elsewhere](docs/imported_systems.md) |
| Reaction distance or angle restraints | [Configuration — Restraints](docs/configuration.md#restraints-two-atoms-give-a-distance-three-give-an-angle) |
| Cluster submission (PBS, TORQUE, Slurm, UGE) | [HPC submission](docs/hpc.md) |

## Workflow stages

`mdflow run` builds the topology once in `a_top/` and runs the stages below for each of 3 independent replicas (`rep01/`–`rep03/`), chaining each stage from the previous final restart:

**prepare → minimize → equilibrate → rest_pr → pre_pr → production → mmpbsa**

| Stage | Directory | What it does | Default length |
|---|---|---|---|
| `prepare` | `a_top/` | Solvates and neutralizes the complex in water (`tleap`) or packs a Lipid21 bilayer (`packmol-memgen`) once for all replicas | |
| `minimize` | `b_min/` | Two-stage energy minimization | |
| `equilibrate` | `c_eq/` | Constant-volume (NVT) heating to 300 K and 8 constant-pressure (NPT) segments with positional restraints stepped down; checked by the equilibration gate before the next MD stage | 10 ns (~50 ns rec. for large complexes and membrane systems) |
| `rest_pr` | `d_rest_pr/` | Restrained MD with configured distance/angle restraints at full strength | 50 ns |
| `pre_pr` | `e_pre_pr/` | Gradual restraint release (multiply the force constants by factors from 1 to 0.01) | ~10 ns |
| `production` | `f_pr/` | Unrestrained MD by default | 200 ns |
| `mmpbsa` | `g_mmpbsa/` | Generalized Born (GB) or Poisson–Boltzmann (PB) binding-energy estimates with per-residue and pairwise decomposition (skipped for membranes) | |

`rest_pr` and `pre_pr` run only when restraints are configured and their stage is enabled. See [Running the pipeline](docs/running.md) for the full output layout, equilibration length recommendations, gate criteria, and resuming.

## Features

- Start from a CIF or PDB structure, or from a `parm7` and `rst7` built elsewhere ([Systems built elsewhere](docs/imported_systems.md)).
- Embed a membrane protein in a planar Lipid21 bilayer of your chosen composition with ring-piercing and lipid-geometry checks ([Membrane proteins](docs/membrane.md)).
- Hold distance and angle restraints at full strength through `rest_pr` and release them stepwise before unrestrained production ([Configuration](docs/configuration.md)).
- Validate equilibration against an acceptance gate and resume interrupted runs safely with provenance hash checks ([Running the pipeline](docs/running.md)).
- Run MD on `pmemd`, `sander`, or OpenMM (with optional NVIDIA cuPotential for soluble systems) ([Engines and AMBER builds](docs/engines.md)).
- Run one job per replica locally or submit it through PBS, TORQUE, Slurm, or UGE ([HPC submission](docs/hpc.md)).
- Analyze trajectories, extract saved trajectory frames as snapshots, and build an HTML/Markdown report from an explicit `analysis.yaml` ([Trajectory analysis and reports](docs/analysis.md)).
- Let AI coding agents drive the workflow with bundled skills and an MCP server ([Agent skills and MCP](docs/agents.md)).

All documentation pages are indexed in [docs/index.md](docs/index.md).

## CLI subcommands

| Subcommand | Role |
|---|---|
| `init NAME` | Write a starter `NAME/system.yaml` (`--with-cofactor` adds cofactor placeholders) |
| `run` | Run all stages, or a subrange with `--from` and `--to`; re-running resumes |
| `prepare`, `minimize`, `equilibrate`, `rest_pr`, `pre_pr`, `production`, `mmpbsa` | Run one stage (stages after `prepare` require completed prior outputs) |
| `status` | Show, per replica, which stages finished or were skipped |
| `gate` | Check finished equilibrations against the acceptance gate |
| `membrane` | Write bilayer area, thickness, leaflet lipid counts, and core water per saved frame to `repNN/membrane.tsv` |
| `submit` | Write one job script per replica and submit it (`--dry-run` writes scripts without submitting) |
| `analyze`, `sample`, `report` | Analyze trajectories, extract native-frame snapshots, and build reports |
| `help` | Print top-level help (`mdflow --version` prints the installed version) |

MD subcommands take `-c system.yaml` (and optional `-w/--workdir` to place outputs outside the YAML directory). `analyze` takes `-a analysis.yaml -o DIR`; `sample` and `report` read that directory with `-a`. Run `mdflow SUBCOMMAND --help` for all options.

## Agent skills

`skills/` ships the `mdflow` skill and the supporting `mdflow-parameters` bundle for nonstandard ligands, cofactors, and modified residues. Copy both into `~/.claude/skills/` for Claude Code or `~/.agents/skills/` for Codex, or load the bundled plugin manifest for Claude Code, Codex, or Antigravity. Structure prediction and docking belong to the separate `pairzyme` skill. See [Agent skills and MCP](docs/agents.md) for the MCP server and file reference.

## License

MIT (see `LICENSE`). AMBER itself is licensed separately by the AMBER consortium; this package only orchestrates AMBER binaries you have legitimate access to.

## Citation

If you publish results obtained with this pipeline, cite at minimum:

- Miller III, B. R.; McGee, T. D.; Swails, J. M.; Homeyer, N.; Gohlke, H.;
  Roitberg, A. E. *J. Chem. Theory Comput.* **2012**, *8*, 3314–3321.
  doi: 10.1021/ct300418h
- AMBER Reference Manual — <https://ambermd.org/Manuals.php>
