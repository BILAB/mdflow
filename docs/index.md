# Documentation

English | [日本語](index.ja.md)

Start with the [README](../README.md) for the workflow diagram, installation, and the first run.

| page | content |
|---|---|
| [Running the pipeline](running.md) | stages and output directories, equilibration gate, resuming, watching a run |
| [Configuration](configuration.md) | minimal `system.yaml`, water models, input structure, restraints, equilibration options, defaults |
| [Systems built elsewhere](imported_systems.md) | `input.parm7` and `input.rst7`, the start stage, velocities |
| [Membrane proteins](membrane.md) | Lipid21 planar bilayer: orientation, composition, settings, safety checks, `mdflow membrane` |
| [Engines and AMBER builds](engines.md) | pmemd and sander, OpenMM and cuPotential, AmberTools with MPI, AMBER versions, engine selection |
| [HPC submission](hpc.md) | site profiles, `mdflow submit` |
| [Trajectory analysis and reports](analysis.md) | `analysis.yaml`, `mdflow analyze`, `mdflow sample`, `mdflow report` |
| [MM/PBSA setup reference](../skills/mdflow/run_mmpbsa.md) | GB and PB solvent models, receptor/ligand partition, decomposition, strip masks |
| [Scope and known limits](scope_and_limits.md) | supported force fields, other stacks, what can stop or mislead a run |
| [Agent skills and MCP](agents.md) | MCP server, the `mdflow` and `mdflow-parameters` skills |
| [Validation scope](../benchmark.md) | systems, models and tests of the release validation |
| [Validation record](validation.md) | what was run on which engine, platform and version, and the results |
| [Examples](../examples/) | `1ubq_protein/` (install verification), `trypsin_benzamidine/` (protein–ligand workflow) |
