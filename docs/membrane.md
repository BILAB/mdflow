# Membrane proteins

English | [日本語](membrane.ja.md)

With a `membrane` section in `system.yaml`, `prepare` places the solute in a planar lipid bilayer, and
the MD stages use the settings of the lipid force field Lipid21.

```yaml
input: { pdb: complex.pdb }      # z is the normal of the membrane, z = 0 its middle
membrane:
  lipids: { POPE: 3, POPG: 1 }   # proportions, the same in both leaflets
```

`packmol-memgen`, which is part of AmberTools, packs the bilayer and the water around the solute with
its hydrogens. This took 20 minutes for systems of 70,000 atoms. mdflow keeps the names, order and arrangement of the solute, and
adds the salt to the water as in a system without a membrane.

## orientation of the protein

| `membrane.orientation` | use |
|---|---|
| `input` (default) | `input.pdb` is already in the frame of the membrane. The entries of the [OPM database](https://opm.phar.umich.edu/) and the output of its PPM server are; delete their `DUM` atoms |
| `memembed` | `packmol-memgen` places the protein by its hydrophobic surface, always with the N-terminus on the lower side (z < 0). Look at the result in `a_top/complex.pdb` before the MD |

Fit a predicted complex onto the OPM entry of the enzyme or of a relative. Keep an N-terminal anchor in the model if
the enzyme has one.

## lipids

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

The `DUM` atoms named O in an OPM entry mark the outer side of the membrane (z > 0 in 4TQ3 and 3UON).
Leaflets of different composition need `orientation: input`, because `memembed` can turn the protein upside down.

| key | default | meaning |
|---|---|---|
| `margin_A` | 15.0 | minimum distance (Å) from the protein to the sides of the box |
| `water_A` | 17.5 | thickness of the water (Å) above the protein and the bilayer, and the same below |

## settings that change with a membrane

The values are those of the validation of Lipid21 ([Dickson et al. 2022](https://doi.org/10.1021/acs.jctc.1c01217)). A value
that you write in `system.yaml` is kept.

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

## checks

- When building a bilayer from `input.pdb`, `prepare` stops if a lipid passes through a ring of the solute or of cholesterol, because the MD cannot undo it. Change
  `margin_A` by 1 Å and run `prepare` again. Atoms that are only too close are separated by the minimization.
- The minimization holds the double bonds and the stereocentres of the lipids with torsion restraints. Lipids overlap in the
  packed bilayer, and pushing them apart can turn a cis bond into trans or invert a stereocentre. The stage stops if one has
  changed nevertheless.
- When building from `input.pdb`, `a_top/prepare_summary.json` gives the phospholipids per leaflet and the distance between periodic images of the solute,
  in the plane and along the normal.
- The equilibration gate records the area of the box in the plane of the membrane, the distance between the
  phosphorus planes, and the number of water molecules in the middle 20 Å of the bilayer. It sets no bound on them, because
  they depend on the composition and on the protein.
- `mdflow membrane -c system.yaml` writes these values for every saved frame to `repNN/membrane.tsv`. For the
  analysis, use the production frames after the area stops drifting.

## a bilayer built elsewhere

For a topology that holds a Lipid21 bilayer, for example from CHARMM-GUI in AMBER format, give `input.parm7` and
`input.rst7` ([systems built elsewhere](imported_systems.md)) and an empty section:

```yaml
membrane: {}
```

`prepare` stops if a topology holds a bilayer and the section is missing, because the box would be scaled as in water.

## limits

- One planar bilayer in the xy plane. Curved membranes, vesicles and nanodiscs are not built.
- `md.engine: openmm` is refused, because OpenMM has no Berendsen barostat.
- The `mmpbsa` stage is skipped. Its implicit solvent is water on all sides of the complex.
