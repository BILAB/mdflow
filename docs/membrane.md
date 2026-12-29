# Membrane proteins

English | [日本語](membrane.ja.md)

With a `membrane` section in `system.yaml`, `prepare` places the solute in a planar lipid bilayer, and
the MD stages use the settings of the lipid force field Lipid21. With the default `orientation: input`, the input coordinates must already be aligned to the membrane (`z` normal, `z = 0` midplane). Membrane runs use `pmemd` or `sander` (`md.engine: openmm` is refused, and `mmpbsa` is skipped).

<img src="figures/membrane.svg" alt="Five-step membrane workflow in mdflow: 1) orient the protein with OPM or PPM (default orientation: input) or memembed; 2) pack the planar Lipid21 bilayer and water with packmol-memgen (water_A, margin_A) and check for lipids piercing solute or cholesterol rings; 3) run steepest-descent minimization with k = 100 kcal/mol/rad² torsion restraints on lipid double bonds and stereocenters and verify cis/trans and chirality; 4) run Lipid21 MD with ff14SB and TIP3P, semi-isotropic Berendsen pressure coupling (x and y coupled, z independent, zero surface tension), and gamma_ln = 1 ps⁻¹ on pmemd or sander (mmpbsa skipped); 5) track box area in the xy plane, P–P leaflet distance, and core water per frame with mdflow membrane, writing repNN/membrane.tsv.">

Save the block below as a new `system.yaml`. If you start from `mdflow init`, remove `solvent.buffer_A` (which is refused with `membrane`) and remove the aqueous `forcefield.protein` and `forcefield.water` entries so the Lipid21 defaults apply (`solvent.ion_concentration` remains valid).

```yaml
input: { pdb: complex.pdb }      # z is the normal of the membrane, z = 0 its middle
membrane:
  lipids: { POPE: 3, POPG: 1 }   # proportions, the same in both leaflets
```

`packmol-memgen`, which is part of AmberTools, packs the bilayer and the water around the solute with
its hydrogens. Check `command -v packmol-memgen` before running `prepare`; if it is missing, build the bilayer externally and import it ([A bilayer built elsewhere](#a-bilayer-built-elsewhere)). Packing took 20 minutes for systems of 70,000 atoms. mdflow keeps the names, order, and arrangement of the solute, and
adds the salt to the water as in a system without a membrane.

## Orientation of the protein

| `membrane.orientation` | use |
|---|---|
| `input` (default) | `input.pdb` is already in the frame of the membrane. Entries from the [OPM (Orientations of Proteins in Membranes) database](https://opm.phar.umich.edu/) and output from its PPM orientation server provide membrane-aligned coordinates; note the outer leaflet from `DUM` atoms named `O` first if needed, then delete all `DUM` dummy markers |
| `memembed` | `packmol-memgen` places the protein by its hydrophobic surface, always with the N-terminus on the lower side (z < 0). Look at the result in `a_top/complex.pdb` before the MD |

Fit a predicted complex onto the OPM entry of the enzyme or of a relative. Keep an N-terminal anchor in the model if
the enzyme has one.

## Lipids

The composition depends on the organism and on the membrane. mdflow has no default and stops without `lipids`. Starting points:

| membrane | `lipids` |
|---|---|
| bacterial inner membrane | `{ POPE: 3, POPG: 1 }` |
| endoplasmic reticulum | `{ POPC: 2, POPE: 1 }` |
| plain test bilayer | `{ POPC: 1 }` |

The names are those of `packmol-memgen --available_lipids`. Lipid21 has the head groups PC, PE, PG, PS, PA and sphingomyelin,
and cholesterol (`CHL1`); other sterols, such as ergosterol, are refused. Leaflets of different composition are written as

```yaml
membrane:
  lipids:
    upper: { POPC: 1 }           # z > 0
    lower: { POPE: 3, POPS: 1 }
```

In an OPM entry, `DUM` atoms named `O` mark the outer side of the membrane (`z > 0` in 4TQ3 and 3UON). Check which side is outer before removing `DUM` atoms, then set `upper` and `lower` accordingly.
Leaflets of different composition need `orientation: input`, because `memembed` can turn the protein upside down.

| key | default | meaning |
|---|---|---|
| `margin_A` | 15.0 | minimum distance (Å) from the protein to the sides of the box |
| `water_A` | 17.5 | thickness of the water (Å) above the protein and the bilayer, and the same below |

## Settings that change with a membrane

The values follow the validation of Lipid21 ([Dickson et al. 2022](https://doi.org/10.1021/acs.jctc.1c01217)). When building from `input.pdb` with `forcefield.water` omitted or set to `tip3p`, unspecified protein and water force-field keys (`protein`, `water`, `water_box`, `water_frcmod`, `ions_frcmod`) switch to `ff14SB` and `TIP3P`. If you set another water model explicitly, automatic switching does not run, while `packmol-memgen` still uses `--ffwat tip3p`. Any value written in `system.yaml` is kept. For an imported topology (`membrane: {}`), the membrane section switches only the MD settings and leaves the topology's force field unchanged.

| setting | in water | with a membrane |
|---|---|---|
| protein and water | ff19SB, OPC | ff14SB, TIP3P |
| pressure coupling | Monte Carlo, isotropic | Berendsen (`barostat: 1`, 1 ps); x and y together, z on its own, zero surface tension |
| `gamma_ln` | 2 ps⁻¹ | 1 ps⁻¹ |

With the Monte Carlo barostat, the area per lipid of Lipid21 is lower by 3.8 Å² on average, and its authors
recommend the Berendsen barostat. ff14SB is the AMBER protein force field for TIP3P.

The lipids count as solvent: they move in the first minimization, and only the solute is held by the positional restraints
of the equilibration. By default, the first minimization uses steepest descent only (`md.minimize.stage1.ncyc` is set to `maxcyc`),
because pmemd can crash in conjugate gradients while the packed lipids still overlap. The stages are the same as in water.
An equilibration of about 50 ns is recommended
([equilibration length](running.md#equilibration-length)).

## Checks

- When building a bilayer from `input.pdb`, `prepare` stops if a lipid passes through a ring of the solute or of cholesterol, because the MD cannot undo it. Change
  `margin_A` by 1 Å and rebuild `a_top/` with `mdflow run -c system.yaml --to prepare --force` (standalone `mdflow prepare` has no `--force`, so use `run --to prepare --force` whenever an earlier topology or incomplete marker exists). Atoms that are only too close are separated by the minimization.
- The minimization holds the double bonds and the stereocenters of the lipids with torsion restraints. Lipids overlap in the
  packed bilayer, and pushing them apart can turn a cis bond into trans or invert a stereocenter. The stage stops if one has
  changed nevertheless; for an imported bilayer, fix the defect in the upstream builder and re-import.
- When building from `input.pdb`, `a_top/prepare_summary.json` gives the phospholipids per leaflet and the distance between periodic images of the solute,
  in the plane and along the normal.
- The equilibration gate records the area of the box in the plane of the membrane, the distance between the
  phosphorus planes, and the number of water molecules in the middle 20 Å of the bilayer. It sets no bound on them, because
  they depend on the composition and on the protein.
- `mdflow membrane -c system.yaml` writes the stage, time, box area, P–P distance, upper and lower leaflet phospholipid counts (`upper`, `lower`), and core water count for every saved frame to `repNN/membrane.tsv`. For the
  analysis, use the production frames after the area stops drifting.

## A bilayer built elsewhere

For a topology that holds a planar Lipid21 bilayer in the xy plane inside an orthogonal periodic box with at least 32 recognized Lipid21 phospholipids (tail–head–tail order), for example from CHARMM-GUI in AMBER format, give both `input.parm7` and
`input.rst7` ([systems built elsewhere](imported_systems.md)) and an empty section:

```yaml
membrane: {}
```

When starting at `minimize` or `equilibrate`, solute residues must precede water, ions, and lipids in the topology ([systems built elsewhere](imported_systems.md)). `prepare` stops if a topology holds a bilayer and the `membrane` section is missing, because the box would be scaled as in water.

## Limits

- One planar bilayer in the xy plane. Curved membranes, vesicles and nanodiscs are not built.
- `md.engine: openmm` is refused, because OpenMM has no Berendsen barostat.
- The `mmpbsa` stage is skipped. Its implicit solvent is water on all sides of the complex.
