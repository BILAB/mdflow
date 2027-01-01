# Scope and known limits

English | [日本語](scope_and_limits.ja.md)

## Scope: AMBER force fields only

This package targets the **AMBER force-field family** (`ff19SB` / `OPC` in water, `ff14SB` / `TIP3P` / `Lipid21` for planar membranes, and `GAFF2` / ABCG2 by default for ligands) driven by `pmemd`, `sander`, or OpenMM (aqueous systems only), with binding-energy analysis via `MMPBSA.py` for aqueous systems. GROMACS and CHARMM are not wrapped as MD engines. A system that another tool built in an AMBER force field can be supplied via `input.parm7` and `input.rst7` ([Systems built elsewhere](imported_systems.md)).

RESP and AM1-BCC remain available when requested. Use GAFF2/RESP, or the
documented GAFF/AM1-BCC combination with `forcefield.general: gaff`; keep
each model's charges, typing, and bonded parameters together. PySCF can supply
the HF/ESP calculation for RESP, followed by AmberTools `resp`; matching the
surface grid and validating its export are required before claiming backend
equivalence. See `skills/mdflow/forcefield_setup.md` for the preparation routes.

If you need a different stack:

- **CHARMM36m force field** (for example for lipids or glycans that Lipid21 and GLYCAM lack) or
  **free-form OpenMM scripting**: use OpenMM directly.
  OpenMM reads AMBER `parm7` and CHARMM `psf` through the same API, so the
  output of `prepare` (`a_top/`) is reusable as input. (`md.engine: openmm`
  runs mdflow's aqueous MD stages, `minimize` through `production`, with OpenMM.)
- **GROMACS-driven MD with subsequent MM/PBSA**: use
  [`gmx_MMPBSA`](https://pypi.org/project/gmx-MMPBSA/), which is purpose-built
  for that pipeline.

The `prepare` stage writes `a_top/` (CIF/PDB → solvated, neutralized AMBER
`parm7` + `rst7`) and is the most reusable component if you only want
topology prep for a different MD engine downstream:

```bash
mdflow run -c system.yaml --to prepare     # a_top/complex.parm7 + complex.rst7 only
mdflow run -c system.yaml --to equilibrate # also repNN/c_eq/md9.rst7 (last equilibration segment)
```

Both are plain AMBER files that any tool reading `parm7`/`rst7` takes as is.

## Empirical validation

The initial enzyme benchmark covers three systems, three independent replicas
per system, and 10 ns unrestrained production per replica; see
[benchmark.md](../benchmark.md) for completed stages, models, tests, and limits.
For subsequent validation—including GROMACS-free preparation, restrained `pmemd` runs, Lipid21 membrane preparation routes and production runs, and OpenMM/cuPotential checks—see [validation.md](validation.md).
The trypsin input carries six disulfide annotations, which `prepare` turns into
S–S bonds (see [Known limits](#known-limits) below). Validate the actual system, force-field
combination, and protocol used for scientific conclusions.

## Known limits

What can still stop or mislead a run, and what to do about it.

- **The gate follows the output cadence.** When trajectories are kept, the 50-frame NPT check fails for `ntwx` above 100000
  with the default 10 ns ladder (`25000` saves 196 NPT frames). For short test runs, set `md.gate.enabled: false`.
- **The gate is judged again on every resume that reaches an enabled automatic gate,** using `c_eq/` outputs and cpptraj (checking `c_eq/md*.nc` for the frame count when `keep_trajectories: true`). With `keep_trajectories: false`, `equilibrate` deletes `c_eq/md*.nc` and the gate marks the frame-count check `SKIP` while still checking the remaining criteria (cpptraj is still needed for solute RMSD). Manually deleting `c_eq/md*.nc` while `keep_trajectories: true` causes the frame-count check to fail on resume. The end
  temperature is one sample, so a system of a few thousand atoms may fail it by chance; the
  solute RMSD limit (2 Å) compares the final equilibration structure with the minimized one.
- **Changing only a restraint's `comment`** changes `disang.rst`, so finished stages refuse to resume.
- **Disulfides are bonded only when the input declares them** (PDB `SSBOND`, mmCIF
  `struct_conn` `disulf`): `prepare` renames those Cys to `CYX`, writes a tleap `bond` for
  each pair and stops unless the final topology has exactly that many S–S bonds, each at
  most 2.5 Å. Two SG atoms closer than 2.5 Å without a record stop
  `prepare`. Other inter-residue bonds
  (PDB `LINK`, mmCIF `covale`, inter-residue `CONECT`) are rejected: use a separately
  prepared, bond-validated AMBER topology for those inputs and give it as
  `input.parm7`. A metal LINK must be resolved explicitly; an mmCIF
  metal-coordination annotation is not a covalent bond.
- **Membranes** are planar bilayers of Lipid21 lipids, run with pmemd or sander and without the `mmpbsa` stage
  ([Membrane proteins](membrane.md#limits)).
- **An interrupted `--force` rerun** (a stage, or `prepare`) must be redone with `--force`
  before resuming. Before changing outputs, mdflow writes `.recompute_incomplete.json` and
  archives previous stage artifacts and logs under that stage's `.previous/run-*/`.
  The marker blocks reuse, including prerequisites before `--from`, until all native outputs
  and any production concatenation pass validation. Each reused segment must have a latest
  `run_record.jsonl` entry matching the current topology and predecessor restart hashes;
  missing or changed proof stops with a stage-specific forced-rerun command.
  `--force` on `mmpbsa` replaces the previous results without archiving them.
- **A prepare lock from another host** needs manual recovery if the owner has
  stopped. The waiting message names the owner and how to remove the lock.
  See [HPC submission](hpc.md).
- **Spaces or shell characters** (`$(`) in the work directory or a custom file
  name can break the submit script and LEaP. The equilibration gate, the join of production
  segments, MM/PBSA and the analysis work in paths with spaces.
- **Salt ions count as solvent wherever they are.** The default masks cover the monovalent ions
  (Na⁺, K⁺, Li⁺, Rb⁺, Cs⁺, Cl⁻, Br⁻, F⁻, I⁻) by residue name, so an ion of that kind bound in the
  protein is moved with the solvent in the first minimization and stripped for MM/PBSA. To keep it
  for MM/PBSA, spare it by its residue number in the topology, for example
  `strip_mask: ":WAT,Na+,Cl-,K+&!:305"`. Mg²⁺, Zn²⁺ and other metal ions stay with the receptor.
  The log lists the ions and water that stay.
- **MM/PBSA of a ligand that coordinates a metal ion gives far too negative energies**, for example
  −151 kcal/mol for catecholate bound to Mg²⁺ in catechol O-methyltransferase. Compare such
  energies only between ligands with the same charge and coordination.
- **`solvent.ion_pos` and `ion_neg` take these monovalent ions only.** Build a system with other
  salt elsewhere and give it as `input.parm7`.
- **The GB decomposition stops at K⁺, Mn, Fe, Co, Ni and Cu,** because sander has no surface
  parameters for these atom types. Set `mmpbsa.decomp: []` for the binding energy without a
  decomposition, or `mmpbsa.method: pb`.
- **`mdflow submit` with `site: local`** runs the whole pipeline inside the call and prints at
  the end.
- **Each equilibration stage restrains positions to the structure it starts from,** not to
  the minimized one.
