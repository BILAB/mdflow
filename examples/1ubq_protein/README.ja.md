# 1UBQ によるインストール確認の例

[English](README.md) | 日本語

単鎖のユビキチン（PDB 1UBQ、76 残基）を使い、`prepare` から `production` までの処理が手元の環境で完走することを確認するサンプルです。

## 実行

先に [README のインストール手順](../../README.ja.md#1-インストール) を済ませ、`mdflow` 環境を有効化した状態でリポジトリのルートから実行します。

```bash
cd examples/1ubq_protein
mdflow run -c system.yaml --to production
```

このサンプルは `conda-env.yml` で導入する CPU 版 `sander` を用い、1 レプリカ・平衡化 gate 無効で短時間に実行します（直列 `sander`・CPU 2 スレッドで約 25 秒）。

## `mmpbsa` ステージを省く理由

1UBQ はタンパク質単体でリガンドを含まないため、MM/PBSA の対象になりません。タンパク質–リガンド系の MM/PBSA を含む実例は [`../trypsin_benzamidine/README.ja.md`](../trypsin_benzamidine/README.ja.md) を参照してください。

## 出典

Vijay-Kumar, S.; Bugg, C. E.; Cook, W. J. Structure of ubiquitin refined at
1.8 Å resolution. *J. Mol. Biol.* **1987**, *194*, 531–544.
RCSB PDB: <https://www.rcsb.org/structure/1UBQ>
