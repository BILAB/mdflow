# HPC submission

English | [日本語](hpc.ja.md)

Bundled site profiles (`local`, `pbs`, `torque`, `slurm`, `uge`) live under
`src/mdflow/sites/` and contain only generic placeholders (at minimum replace `conda_init`, the AMBER script paths, and CPU/GPU resource settings for cluster profiles). Cluster-specific
values (queue name, AMBER path, conda env, node selector) must be filled in a
profile you keep outside this package, then referenced from `system.yaml`:

```yaml
hpc:
  site_file: ~/site_profiles/our_cluster.yaml
```

```bash
mdflow submit -c system.yaml --jobname myrun --dry-run
mdflow submit -c system.yaml --jobname myrun
```

`submit` writes one script per replica (`submit_<jobname>_rNN.sh`, each running
`mdflow run ... --replica N`) and submits them; the first replica job to start
builds `a_top/` while the others wait for it. By default, `submit` covers `prepare` through `mmpbsa` with `--jobname mdflow` and writes to the directory containing `system.yaml`. It supports
`-w/--workdir`, `--site {local,pbs,torque,slurm,uge,<path>}`, `--jobname`, `--from <stage>`, `--to <stage>`, `--replica N`, and
`--dry-run` (writes scripts without submitting or running locally). Use `--dry-run` to inspect the scripts before submitting.
When `hpc.site_file` is set in `system.yaml`, passing `--site` overrides it and prints a warning; omit `--site` to use the profile in `system.yaml`.

Settings merge in order from lowest to highest precedence: built-in defaults, the selected site profile, then explicit non-`null` values under `hpc` in `system.yaml` (`null` values are skipped during merging; `--site` selects that profile's `scheduler`). MPI defaults to the final `ncpus` value after merging. To use fewer ranks, set `mpi_np_minimize` to a value from 1 through
`ncpus`.

For UGE, `queue` sets `-q`. Set `uge_gpu_resource` to your site's GPU resource
name when `ngpus` is above 0 (if `uge_resources` already specifies a GPU resource matching `ngpus`, `uge_gpu_resource` can be omitted). Set `uge_parallel_env` to your site's parallel
environment name when `ncpus` is above 1. mdflow writes the GPU count and CPU
slots from those settings. Remove corresponding raw requests from
`uge_resources` and `extra_pbs_directives` when migrating a profile.

A job that hits its walltime can resume with the same script. If `prepare`
was killed, mdflow reclaims `a_top/.prepare.lock` when it can confirm that
the process on the current host has stopped. For a lock held on another host,
the waiting message names the owner and lock path. Confirm that the process
and its job have stopped, run the removal command in the message, and resubmit.

After submission, check the job with your scheduler's queue command (replace `<jobid>` with the ID printed at submission; `site: local` runs synchronously inside `mdflow submit` without a queue):

```bash
# PBS / TORQUE / UGE
qstat -u "$USER"          # list your jobs
qstat '<jobid>'           # check one job on PBS / TORQUE (use `qstat -j '<jobid>'` on UGE)

# Slurm
squeue -u "$USER"         # list your jobs
squeue -j '<jobid>'       # check one job
```
