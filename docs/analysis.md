# Trajectory analysis and reports

English | [日本語](analysis.ja.md)

Trajectory analysis takes your topology (`a_top/complex.parm7`), production trajectories (`repNN/f_pr/md.nc`), and an `analysis.yaml` written with [the analysis reference](../skills/mdflow/analysis.md). Analysis and sampling require AmberTools `cpptraj` and the package's numerical dependencies; `mdflow report` also requires the optional `report` extra (`pip install -e '.[report]'`). For bilayer time series (area, P–P distance, leaflet phospholipid counts, core water), run `mdflow membrane -c system.yaml` ([Membrane proteins](membrane.md)).

Frame windows and atom selections in `analysis.yaml` are explicit; there are no universal near-attack conformation (NAC) thresholds. Align the frames before computing root-mean-square fluctuation (RMSF), use one common principal component analysis (PCA) basis across replicas, measure substrate pose after the protein fit, and count natural NAC occurrence only in unrestrained production.
For periodic inputs, cpptraj repairs bonds across box boundaries before imaging
and fitting. Hydrogen bonds and water bridges use the nearest periodic image.

`analysis.yaml` can also request dihedral angles, distances between group
centers, the shortest of several distances, hydrogen-bond occupancies with water
bridges, water counts around a site, radius of gyration, surface area, contacts,
secondary structure, displacement correlations, and the temperature, density, and
energy series of the MD outputs. Averages come with a standard error within each
replica that accounts for correlated frames, and with the mean and standard error
across replicas.

For mechanism studies, `analysis.yaml` can request RMSD clustering of the
frames with a representative frame for each cluster, and the joint distribution
of two observables with the NAC criteria drawn on it. For the NAC it can apply
alternative definitions next to the main one and report the pooled qualifying-frame fraction `p` across
replicas with a block-bootstrap interval, the free energy `−RT ln p`, and
NAC visits (continuous runs of consecutive qualifying frames). `mdflow sample` can take cluster representatives,
frames spread over chosen observables, or a fixed number of frames from each
replica, and can add the waters closest to a site in each frame.
Visits, autocorrelation, and bootstrap blocks stay within continuous segments.
Thermodynamic averages use the union of selected time windows. Each sampled
frame lists its topology in the snapshot manifest.

All output paths must not already exist so existing results are not overwritten. `mdflow report -o` accepts a `.html` or `.md` path and writes `<stem>.html`, `<stem>.md`, and `<stem>_assets/`; none of those three outputs may already exist.

```bash
mdflow analyze -a analysis.yaml -o analysis
mdflow sample -a analysis -o snapshots --method uniform --count 5 --seed 17
mdflow report -a analysis -o report.html --snapshots snapshots
```

If `analysis.yaml` defines `nac` criteria and PCA is available with enough qualifying frames (at least `--count` distinct principal-component vectors), you can sample NAC frames directly in PCA space:

```bash
mdflow sample -a analysis -o nac_snapshots --method cluster --count 5 --seed 17 --nac-only
```

The report shares data with editable Markdown, records failed
or excluded inputs, and preserves source information for each sampled frame.
`mdflow analyze` reads existing MM/PBSA outputs (run `mdflow mmpbsa` beforehand if they have not been computed yet), including the energy terms and per-residue decomposition,
with explicit method, partition, and entropy information.
The report groups compatible MM/PBSA results by solvent model, energy terms,
receptor and substrate selections, and decomposition. It records unavailable
PCA or clustering results with the reason. If no font covers the replica names,
figures use numbered labels and the report gives the corresponding names.
