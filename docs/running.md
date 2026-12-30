# Running the pipeline

English | [日本語](running.ja.md)

`mdflow run` builds the system once (`prepare`) and then runs the stages below
for each replica, each stage in its own directory.

## Stages and output directories

The pipeline runs up to seven stages in order: `prepare` (`a_top/`), `minimize` (`b_min/`), `equilibrate` (`c_eq/`, 1 NVT heating segment `md1` and 8 NPT segments `md2`–`md9`), `rest_pr` (`d_rest_pr/`), `pre_pr` (`e_pre_pr/`), `production` (`f_pr/`), and `mmpbsa` (`g_mmpbsa/`). `rest_pr` and `pre_pr` run only when `restraints.distance` is non-empty and the stage's `enabled` flag (`md.rest_pr.enabled`, `md.pre_pr.enabled`) is `true`; `mmpbsa` is skipped for membrane systems.

<img src="figures/stages.svg" alt="The stages run in the order prepare (a_top), minimize (b_min), equilibrate (c_eq, 10 ns default; about 50 ns recommended for large complexes and membrane systems), rest_pr (d_rest_pr, 50 ns default), pre_pr (e_pre_pr, about 10 ns default), production (f_pr, 200 ns default) and mmpbsa (g_mmpbsa, skipped for membrane systems). Positional restraints on the solute heavy atoms act during equilibrate only, and their force constant steps down from 10 to 0.1 kcal/mol/Å²: 10 in the NVT heating from 100 to 300 K (md1), then 10, 10, 5, 2, 1, 0.5, 0.2 and 0.1 in eight NPT segments (md2 to md9). The distance and angle restraints set in system.yaml are at full strength in minimize, equilibrate and rest_pr, are scaled by 1, 0.5, 0.2, 0.1, 0.05, 0.02 and 0.01 in pre_pr, and are off in production by default. The equilibration gate runs before the next MD stage (rest_pr, pre_pr, or production). rest_pr and pre_pr run only when restraints are set and enabled.">

By default, outputs are written to the parent directory of `system.yaml`; pass `-w`/`--workdir` to write elsewhere (pass the same `-w` to `status`, `gate`, and `membrane`). Relative input structure and custom parameter paths always resolve relative to the directory containing `system.yaml`, even when `-w` is set.

```
mysys/
├── system.yaml              # config (input, force field, MD, MMPBSA, HPC)
├── complex.cif              # your structure
├── a_top/                   # tleap solvate + ions (shared by all replicas)
├── rep01/ … rep03/          # one directory per replica
│   ├── b_min/               # 2-stage minimization
│   ├── c_eq/                # NVT heat (md1) + 8 descending positional-restraint NPT segments (md2..md9)
│   ├── d_rest_pr/           # restraints at full strength, no positional restraints
│   ├── e_pre_pr/            # gradual restraint release (force constants scaled down)
│   ├── f_pr/                # production MD, segments md1..mdN joined into md.nc
│   ├── g_mmpbsa/            # ante-MMPBSA + per-residue + pairwise decomp (water only)
│   └── membrane.tsv         # bilayer area, P–P distance, leaflet counts, core water (mdflow membrane)
└── submit_mdflow_r01.sh …   # one submit script per replica (mdflow submit)
```

<img src="figures/layout.svg" alt="The work directory holds system.yaml and the structure file given by the user, a_top (built once and shared by all replicas, with complex.parm7, complex.rst7 and complex.pdb), one directory per replica (rep01 to rep03, each with run.log, status.json, and membrane.tsv when mdflow membrane is run) and one submit script per replica. A replica directory holds the stage directories in the order b_min (minimization), c_eq (equilibration segments md1 to md9, with gate.json), d_rest_pr (restraints at full strength), e_pre_pr (gradual restraint release), f_pr (production segments md1 to mdN joined into md.nc) and g_mmpbsa (RESULTS_MMPBSA.dat). Every MD stage directory holds run_record.jsonl.">

Every MD stage directory has a `run_record.jsonl`: per segment, the engine and
its arguments, the seed pmemd used, and the SHA-256 hashes of the input, topology,
starting coordinates, and restraint files. Set `md.seed` for fixed per-segment
seeds (replica, stage, and segment each get their own); otherwise pmemd draws one.

## Equilibration length

Equilibration runs for 10.0 ns by default: 200 ps of NVT heating (`md1`), followed by 10 ps (`md2`), 190 ps (`md3`), and six 1.6 ns NPT segments (`md4`–`md9`, `800000` steps each at 2 fs) with `ntwx: 25000` (one frame every 50 ps; a segment with fewer than `ntwx` steps uses its step count). For a large complex or a membrane protein, lengthen the equilibration to about 50 ns (50.2 ns total) by extending the last six NPT segments to 8.3 ns each while keeping the first NPT segment short, because box dimensions change fastest during that segment:

```yaml
md:
  equilibrate:
    # 50.2 ns: heating 200 ps, then 10 ps, 190 ps and 6 x 8.3 ns
    npt_steps: [5000, 95000, 4150000, 4150000, 4150000, 4150000, 4150000, 4150000]
```

## Equilibration gate

The automatic gate runs right before the first post-equilibration MD stage (`rest_pr`, `pre_pr`, or `production`). Stopping with `--to equilibrate` does not run the gate automatically; run `mdflow gate -c system.yaml` to inspect it right after equilibration (`mdflow gate` evaluates the criteria even when `md.gate.enabled: false`). For imported starts after equilibration (`input.start` set to `rest_pr`, `pre_pr`, `production`, or `mmpbsa`), the automatic gate is skipped.

The gate checks the finished equilibration from its own files: the `restraintmask` recorded in `c_eq/md1.in` against the expected mask (overridable with `md.equilibrate.restraint_mask_template`), the final temperature (`|T − temp_final| < 15 K`), the solute RMSD from the minimized structure (`< 2 Å`, or from the supplied coordinates when `input.start: equilibrate`; see [Systems built elsewhere](imported_systems.md)), the net charge (`|q| < 0.001 e`), that the `&rst` block count matches the first-row column count in each restraint trace, and—when `keep_trajectories: true`—that at least 50 frames were saved over the NPT segments. When `keep_trajectories: false`, the frame-count check is marked `SKIP` while the other criteria still run. If one criterion
fails, the run stops; `c_eq/gate.json` lists every criterion. Change the bounds under `md.gate` (keys
in `defaults.py`), re-check with `mdflow gate -c system.yaml`, or set
`md.gate.enabled: false`.

The RMSD fit uses the solute Cα atoms. If there are fewer than three, it uses
the solute backbone heavy atoms, then all solute heavy atoms if needed.
`c_eq/gate.json` records the mask. To choose the atoms, set
`md.gate.rmsd_mask` to an AMBER mask that selects at least three atoms.

## Resuming

MD stages require completed native output and a restart;
production also checks the final step, trajectory atom/frame counts, finite
coordinates and native time sequence. Re-running the same command continues
at the first unfinished segment. Reuse requires matching rendered inputs and
restraints, plus recorded topology and predecessor-restart hashes that match
the current files. Missing provenance or a mismatch stops with a stage-specific
rerun instruction. Stages before `--from` must be finished and pass the same
hash check; their inputs are compared only when the stage itself is run.
Every reused segment must have run with the selected `md.engine`. Use a new
output directory to change engines. Restore the recorded engine to reuse the results.
Production trajectory concatenation accepts paths that contain spaces.
Use `mdflow run -c system.yaml --from STAGE --to STAGE --force` to redo one stage; a bare
`--force` redoes every stage from prepare for every replica. For `prepare` and MD stages, forced runs archive
old outputs separately and leave an incomplete marker until successful
completion, so an interrupted run cannot silently reuse old later segments; a forced `mmpbsa` run replaces previous results directly without archiving.

In `mdflow status`, `mmpbsa: true` reports that a binding energy was read from `RESULTS_MMPBSA.dat`. When `mdflow run` decides whether to reuse `mmpbsa`, it also checks requested decomposition files, solvent model, and provenance.

## Watching a run

Each run directory (`repNN/`, and the work directory for `prepare`)
holds two files that a monitor can read without parsing pmemd output. `run.log`
has one JSON object appended per line: `ts`, `event`, `stage`, `segment`, and the fields of
the event (`pipeline_start`, `stage_start`, `segment_start`, `segment_done`,
`stage_done`, `stage_skipped`, `gate`, `failed`, `interrupted`, `pipeline_done`). `status.json` is
rewritten at every change: `state` (`running`, `failed`, or `done`), `stage`, `segment`,
`updated`, `host`, `pid`, and, for a failure, `error` (its type and message). A replica
that fails records the failure in its own directory's files only, so
`jq -r '[input_filename, .state, .stage, .segment] | @tsv' rep*/status.json` lists every
replica at once; a rejected gate is `stage: gate` with the criteria and their reasons in
`run.log`. A run killed from outside (walltime, node loss) cannot write `failed`: its
`status.json` retains `state: running` with a stale `updated` timestamp after the recorded `pid` has stopped on `host`.
mdflow makes no control decisions based on these files, and failing to write them only emits a warning.
