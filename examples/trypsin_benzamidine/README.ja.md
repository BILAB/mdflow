# β-トリプシン + ベンズアミジン（PDB 3PTB）：ジスルフィド結合を含むタンパク質–リガンドの例

[English](README.md) | 日本語

低分子 MM/PBSA の標準ベンチマークとして、ウシ β-トリプシン（223 残基）とベンズアミジン（BEN、電荷 +1 のアミジニウム阻害剤）の複合体を扱うサンプルです。

このタンパク質には 6 本のジスルフィド結合があります。`prepare` は 6 件の `disulf` 注記を読み、対象の Cys を `CYX` へ改名して `tleap` で各組を結合します。最終トポロジーに 2.5 Å 以下の S–S 結合が 6 本そろわない場合は停止します。注記は残してください。注記を外すと結合されず、2.5 Å 未満の未宣言 SG 原子ペアで `prepare` が停止します。

## ファイル

| ファイル | 出典 | 備考 |
| --- | --- | --- |
| `complex.cif` | RCSB PDB 3PTB | 登録構造。全分子が auth chain A に含まれる |
| `prepare_input.py` | 本リポジトリ | `gemmi` によりタンパク質と BEN を鎖 A / B に分割し、Ca²⁺ と水を除去 |
| `complex_2chain.cif` | `prepare_input.py` の出力 | タンパク質が鎖 A、BEN が鎖 B。`system.yaml` の入力 |
| `prepare_ligand.sh` | 本リポジトリ | `antechamber` + `parmchk2`：`BEN.pdb` → `BEN.prep` + `frcmod.BEN`（GAFF2 + ABCG2、電荷 +1。書き出し時の丸め誤差のみ部分電荷の絶対値が最大の原子で調整し総電荷 +1 を保持） |
| `system.yaml` | 本リポジトリ | `mdflow` 設定ファイル |

## 実行

前提：有効化した `mdflow` 環境（`-c abcg2` 対応の `antechamber` と `parmchk2` を含む）と、別途導入した `pmemd`（最小化に `pmemd.MPI` + `mpirun`、MD に `pmemd.cuda_SPFP` または `pmemd.cuda`。[エンジンと AMBER のビルド](../../docs/engines.ja.md) を参照）。`pmemd` なしの CPU 動作確認には [`../1ubq_protein/README.ja.md`](../1ubq_protein/README.ja.md) を使ってください。

リポジトリのルートから実行します。

```bash
conda activate mdflow
cd examples/trypsin_benzamidine

# 1. 鎖 A から BEN を分離
python prepare_input.py

# 2. BEN をパラメータ化（conda-forge 以外の AmberTools を使う場合のみ amber.sh を読み込む）
bash prepare_ligand.sh

# 3. prepare を実行し a_top/prepare_summary.json の "disulfides": 6 を確認後、MD と MM/PBSA を実行
mdflow run -c system.yaml --to prepare
mdflow run -c system.yaml
```

同梱の平衡化 1 ns・本計算 3 ns・MM/PBSA 60 フレームの設定はパイプライン全体の動作確認用であり、収束した結合エネルギーを求める設定ではありません。

## 設定の内容

- 独自リガンド入力：`tleap` が標準の `ff19SB` / `OPC` / `GAFF2` の後に `BEN.prep` と `frcmod.BEN` を読み込み、`prepare` が 2 鎖複合体を 0.15 M NaCl の OPC 水で溶媒和します。
- リガンドは GAFF2 + ABCG2 が既定です。RESP と AM1-BCC の手順は [`skills/mdflow/forcefield_setup.md`](../../skills/mdflow/forcefield_setup.md) を参照してください。
- MM/PBSA の分割：`receptor_chains: [A]` と `ligand_chains: [B]`。

## 出典

Marquart, M.; Walter, J.; Deisenhofer, J.; Bode, W.; Huber, R. The geometry
of the reactive site and of the peptide groups in trypsin, trypsinogen and
its complexes with inhibitors. *Acta Crystallogr. B* **1983**, *39*, 480–490.
RCSB PDB: <https://www.rcsb.org/structure/3PTB>
