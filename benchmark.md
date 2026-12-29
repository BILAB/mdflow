# Validation scope

English | [日本語](benchmark.ja.md)

The release candidate of 16 November 2026 completed the short three-system validation below. The production defaults remain three
independent replicas with 50 ns restrained sampling, staged restraint release,
and 200 ns unrestrained production; this validation ran 10 ns of production per replica and did not test the default 200 ns duration.
For later validation entries—including GROMACS-free preparation, restrained `pmemd` stages, Lipid21 membrane preparation routes and production runs, and OpenMM/cuPotential comparisons—see [docs/validation.md](docs/validation.md).

| Check | Result | Scope |
| --- | --- | --- |
| Python tests | 198 passed, 0 skipped, 0 failed | Numerical analysis/report controls, atom-identity and connectivity regressions, and interrupted-resume controls; the final analysis controls also passed with real cpptraj and AmberTools reference outputs |
| Real coordinate engine | cpptraj V6.29.13 in numerical controls; V6.24.0 in all three enzyme cases | Periodic imaging, common fit, RMSD/RMSF/PCA, geometry and native-frame extraction |
| MM/PBSA | PB/GB parser controls and actual enzyme PB calculations | All nine enzyme replicas, 20 native production frames per replica; reported uncertainty is not corrected for frame correlation |
| Three-replica report control | Passed | Separate energy summaries, visible failed result, missing-result rejection |
| HTML display | Light and dark, 1400 px | No horizontal page overflow or browser errors; figures and tables inspected |
| Agent evaluation | Nine replicas and all three systems' analysis, sampling and reports verified | Three enzyme–substrate systems, three independent replicas each, 10 ns production; 1,800 native frames and 36 sampled structures; GAFF2/ABCG2 with a provisional NADP RESP exception; failures and parent interventions retained |

Campaign state verified on 16 November 2026:

| System | Verified native output | Scientific scope |
| --- | --- | --- |
| 2DHC | All three independently minimized/equilibrated replicas each completed 10 ns of production and saved 200 frames; RMSD/RMSF/PCA, PB, 12 actual snapshots and HTML/Markdown reports verified | Short trajectories do not establish equilibrium convergence or reproduce experimental kinetics |
| 4YMZ | All three independently minimized/equilibrated replicas each completed 10 ns of production and saved 200 frames; RMSD/RMSF/PCA, PB, 12 actual snapshots and HTML/Markdown reports verified | The prepared structure passed standard AMBER equilibration and atom, bond, and stereochemistry checks; the PB endpoint treats two substrates jointly against the intact dimer; near-attack conformation (NAC) is not defined |
| 2HK9 | All three independently minimized/equilibrated replicas each completed 10 ns of production and saved 200 frames; RMSD/RMSF/PCA, nine distance/angle observables, PB, 12 actual snapshots and HTML/Markdown reports verified | NADP uses five-conformer PySCF HF/6-31G(d) and two-stage RESP with unresolved ESP-grid sensitivity; four SKM proper-torsion analogies remain unvalidated; NAC is not defined |

Earlier 2DHC trajectories under a superseded charge protocol are preserved
as reference evidence and are not added to the current campaign count.

The coordinate controls use designed numerical trajectories, rather than fresh
enzyme MD. Their known geometry checks the calculation and extraction logic.
They do not measure force-field quality, docking accuracy, convergence or NAC
populations in an enzyme. Environment-specific tests require
`MDFLOW_TEST_CPPTRAJ` and `MDFLOW_TEST_MMPBSA_RESULTS`; unavailable tools produce
explicit skips. ParmEd currently warns when using its SciPy NetCDF fallback.

The agent-run evaluation retains the supplied inputs, exact tool versions,
commands, seeds, independent preparation, native trajectory windows, failures,
supervising-agent interventions, extracted structures, and report/data correspondence.
Supervising-agent recoveries were required to complete the runs, so this is recorded separately from an unassisted-agent success.
