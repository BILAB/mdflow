# 1UBQ install-verification example

English | [日本語](README.ja.md)

Run this single-chain ubiquitin example (PDB 1UBQ, 76 residues) to confirm that `prepare` through `production` works end-to-end in your environment.

## Run

Complete the [README installation steps](../../README.md#1-install) first, then run from the repository root with the `mdflow` environment active:

```bash
cd examples/1ubq_protein
mdflow run -c system.yaml --to production
```

This example runs 1 replica on CPU `sander` from `conda-env.yml` with the equilibration gate disabled for speed (about 25 seconds on two CPU threads with serial `sander`).

## Why the `mmpbsa` stage is omitted

1UBQ is protein-only, so there is no ligand for MM/PBSA. For a worked protein–ligand workflow with MM/PBSA, see [`../trypsin_benzamidine/README.md`](../trypsin_benzamidine/README.md).

## Source

Vijay-Kumar, S.; Bugg, C. E.; Cook, W. J. Structure of ubiquitin refined at
1.8 Å resolution. *J. Mol. Biol.* **1987**, *194*, 531–544.
RCSB PDB: <https://www.rcsb.org/structure/1UBQ>
