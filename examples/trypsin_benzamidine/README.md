# β-trypsin + benzamidine (PDB 3PTB) — disulfide-bonded protein–ligand example

English | [日本語](README.ja.md)

A standard small-molecule MM/PBSA benchmark: bovine β-trypsin (223 residues) bound to benzamidine (BEN, a +1 amidinium inhibitor).

The protein has six disulfide bonds. `prepare` reads the six `disulf` annotations, renames those Cys residues to `CYX`, bonds each pair in `tleap`, and stops unless the final topology contains six S–S bonds of at most 2.5 Å. Keep the annotations: without them `prepare` cannot bond those pairs and stops on undeclared SG pairs closer than 2.5 Å.

## Files

| File | Source | Notes |
| --- | --- | --- |
| `complex.cif` | RCSB PDB 3PTB | Raw deposit, all entities in auth chain A |
| `prepare_input.py` | This repo | `gemmi` script splitting protein and BEN into chains A / B and dropping Ca²⁺ and waters |
| `complex_2chain.cif` | `prepare_input.py` output | Protein in chain A, BEN in chain B; the input of `system.yaml` |
| `prepare_ligand.sh` | This repo | `antechamber` + `parmchk2`: `BEN.pdb` → `BEN.prep` + `frcmod.BEN` (GAFF2 + ABCG2, charge +1; absorbs serialization rounding into the atom with the largest absolute partial charge to preserve exact +1 total charge) |
| `system.yaml` | This repo | `mdflow` configuration |

## Run

Prerequisites: an active `mdflow` environment (with `antechamber` supporting `-c abcg2` and `parmchk2`) and a separate `pmemd` installation (`pmemd.MPI` + `mpirun` for minimization, `pmemd.cuda_SPFP` or `pmemd.cuda` for MD; see [Engines and AMBER builds](../../docs/engines.md)). For a CPU-only installation check without `pmemd`, use [`../1ubq_protein/README.md`](../1ubq_protein/README.md).

From the repository root:

```bash
conda activate mdflow
cd examples/trypsin_benzamidine

# 1. split BEN out of chain A
python prepare_input.py

# 2. parameterize BEN (source a separate AmberTools amber.sh only if not using conda-forge AmberTools)
bash prepare_ligand.sh

# 3. prepare, check "disulfides": 6 in a_top/prepare_summary.json, then run MD + MM/PBSA
mdflow run -c system.yaml --to prepare
mdflow run -c system.yaml
```

The bundled 1 ns equilibration, 3 ns production, and 60-frame MM/PBSA settings check the pipeline end-to-end and are not a converged binding-energy calculation.

## Configuration summary

- Custom ligand inputs: `tleap` loads `BEN.prep` and `frcmod.BEN` after the standard `ff19SB` / `OPC` / `GAFF2` force fields; `prepare` then solvates the two-chain complex in OPC water with 0.15 M NaCl.
- GAFF2 + ABCG2 is the default ligand route; RESP and AM1-BCC alternatives are in [`skills/mdflow/forcefield_setup.md`](../../skills/mdflow/forcefield_setup.md).
- MM/PBSA partition: `receptor_chains: [A]` and `ligand_chains: [B]`.

## Source

Marquart, M.; Walter, J.; Deisenhofer, J.; Bode, W.; Huber, R. The geometry
of the reactive site and of the peptide groups in trypsin, trypsinogen and
its complexes with inhibitors. *Acta Crystallogr. B* **1983**, *39*, 480–490.
RCSB PDB: <https://www.rcsb.org/structure/3PTB>
