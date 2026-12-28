# Membrane proteins

For an enzyme, transporter or receptor that sits in a lipid bilayer. A soluble enzyme needs none of this.

## what to settle with the user first

1. **Composition.** There is no default. Take the organism and the membrane from the paper or the gene, propose
   a composition with its source, and let the user confirm it: bacterial inner membrane `{POPE: 3, POPG: 1}`,
   endoplasmic reticulum `{POPC: 2, POPE: 1}`. Write in the report that a mixture stands for the membrane.
2. **Orientation.** Look for the enzyme in OPM. If it is there, fit the complex onto that entry and keep
   `orientation: input`. If not, use the entry of a relative or the PPM server. Use `memembed` as a last resort, and
   look at the side on which each loop and the active site end up: it always puts the N-terminus at z < 0, which turns
   a receptor with an outer N-terminus upside down. Leaflets of different composition are refused with it.
3. **Which part is in the model.** An N-terminal anchor missing from the crystal or cut from the sequence changes the
   depth at which the domain sits. Say so if it is missing.
4. **Length.** Propose an equilibration of about 50 ns ([run_md.md](run_md.md#equilibrate-c_eq)).

## input

`input.pdb` is the solute alone: protein, ligand, cofactors, metals and chosen crystal waters, with z along the normal and
z = 0 in the middle. Remove the `DUM` atoms of OPM files and the fusion partners of receptors. Put lipids of the crystal
structure in the bilayer, not in the input, unless they belong to the active site.

```yaml
input: { pdb: complex.pdb }
membrane:
  lipids: { POPE: 3, POPG: 1 }
  # orientation: input | memembed ; margin_A: 15 ; water_A: 17.5
md:
  equilibrate:                       # about 50 ns
    npt_steps: [5000, 95000, 4150000, 4150000, 4150000, 4150000, 4150000, 4150000]
    ntwx: 25000
```

The section changes the force field and the pressure coupling to those of the Lipid21 validation: ff14SB, TIP3P,
Berendsen coupling with x and y together, `gamma_ln: 1`. Leave them, and do not compare energies or rates
with a system that ran in OPC. The engine must be pmemd or sander.

`prepare` runs `packmol-memgen`, which takes minutes to an hour, on one CPU. Its files are in `a_top/packing/`. If
`prepare` reports a lipid through a ring, or `minimize` a changed configuration of a lipid, change `margin_A` by 1 A
and prepare the system again: the same input packs the same way. If it happens again, look at the place in
`a_top/packing/packed.pdb` and check the orientation. "ENDED WITHOUT PERFECT PACKING" in `a_top/packing/packmol.log`
alone is no failure; the minimization separates atoms that are too close.

## after prepare

Read `a_top/prepare_summary.json`: `upper` and `lower` should differ by a few lipids at most unless the protein is
wider on one side, and `image_distance_in_plane_A` should be above `cut`. Open `a_top/complex.pdb` and check that the
active site is on the side, and at the depth, that the biology requires.

## after the equilibration

`c_eq/gate.json` lists the area, the thickness and the water in the core under `membrane`. The gate does not judge them.
Run `mdflow membrane -c system.yaml` and plot `area_A2` against `time_ps`. If the area still drifts at the end of the
equilibration, lengthen the last NPT stage, or start the analysis later in the production and say from where.

## limits

One planar bilayer. No `mmpbsa` stage: its implicit solvent is water on all sides. No OpenMM. For a bilayer
built elsewhere give `input.parm7` with `membrane: {}`.
