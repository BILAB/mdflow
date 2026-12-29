# 膜タンパク質

[English](membrane.md) | 日本語

`system.yaml` に `membrane` の節を書くと、`prepare` が溶質を平面の脂質二重層に埋め込み、MD の各ステージは脂質の力場 Lipid21 に合わせた設定で実行されます。既定の `orientation: input` では、入力構造が膜の座標系（法線 z、中央 z = 0）に合っている必要があります。膜系の MD エンジンは `pmemd` または `sander` です（`md.engine: openmm` は拒否され、`mmpbsa` はスキップされます）。

<img src="figures/membrane.ja.svg" alt="mdflow の膜タンパク質ワークフロー 5 段階。1）OPM または PPM（既定の orientation: input）あるいは memembed でタンパク質の向きを合わせる。2）packmol-memgen で平面の Lipid21 二重層と水（water_A、margin_A）を詰め、脂質による溶質やコレステロールの環の貫通を検査する。3）脂質の二重結合と不斉中心に k = 100 kcal/mol/rad² の二面角拘束をかけて最急降下法のみで最小化し、シス・トランスと立体反転を検査する。4）ff14SB と TIP3P、半等方の Berendsen 圧力制御（xy 連動・z 独立・表面張力 0）、gamma_ln = 1 ps⁻¹ で pmemd または sander により Lipid21 MD を実行する（mmpbsa はスキップ）。5）mdflow membrane で各フレームの xy 断面積、P–P 膜厚、中央部の水分子数を計測し、repNN/membrane.tsv に出力する。">

以下の例は新規の `system.yaml` として保存してください。`mdflow init` の雛形を基にする場合は、膜系でエラーになる `solvent.buffer_A` と、水中系用の `forcefield.protein` および `forcefield.water` を削除して Lipid21 用の既定値が効くようにします（`solvent.ion_concentration` はそのまま使えます）。

```yaml
input: { pdb: complex.pdb }      # z is the normal of the membrane, z = 0 its middle
membrane:
  lipids: { POPE: 3, POPG: 1 }   # proportions, the same in both leaflets
```

AmberTools に含まれる `packmol-memgen` は水素を付けた溶質の周りに二重層と水を詰めます。`prepare` の前に `command -v packmol-memgen` で導入を確認してください。見つからない場合は外部で二重層を構築して取り込みます（[別のツールで構築した二重層](#別のツールで構築した二重層)）。約 7 万原子の系ではパッキングに 20 分かかりました。溶質の名前・順序・立体配置は保たれ、塩は膜のない系と同じ方法で水の中に加えます。

## タンパク質の向き

| `membrane.orientation` | 用途 |
|---|---|
| `input`（デフォルト） | `input.pdb` の座標がすでに膜の座標系にある場合。[OPM（Orientations of Proteins in Membranes）データベース](https://opm.phar.umich.edu/)の構造と、その配向予測 PPM サーバーの出力は膜座標系に合っています。非対称二重層を使う場合は `O` という名前の `DUM` 原子で外側を確認したうえで、`DUM` 原子をすべて削除してください |
| `memembed` | `packmol-memgen` が疎水性の表面からタンパク質の位置を決めます。N 末端は常に下側（z < 0）に置かれます。MD の前に `a_top/complex.pdb` で結果を確認してください |

予測した複合体は、その酵素または近縁の酵素の OPM の構造に重ね合わせてください。N 末端に膜アンカーを持つ酵素ではアンカーをモデルに残します。

## 脂質

組成は生物種と膜の種類によって異なります。デフォルト値はなく、`lipids` がなければ停止します。次の表は出発点の例です。

| 膜 | `lipids` |
|---|---|
| 細菌の内膜 | `{ POPE: 3, POPG: 1 }` |
| 小胞体 | `{ POPC: 2, POPE: 1 }` |
| 試験用の単純な二重層 | `{ POPC: 1 }` |

名前は `packmol-memgen --available_lipids` の表記に従います。Lipid21 が扱うのは、頭部が PC、PE、PG、PS、PA の脂質とスフィンゴミエリン、およびコレステロール（`CHL1`）です。エルゴステロールなど、ほかのステロールは受け付けません。上下の層で組成が異なる場合は次のように書きます。

```yaml
membrane:
  lipids:
    upper: { POPC: 1 }           # z > 0
    lower: { POPE: 3, POPS: 1 }
```

OPM の構造では `O` という名前の `DUM` 原子が膜の外側を示します（4TQ3 と 3UON では z > 0）。`DUM` 原子を削除する前にどちらが外側か確認し、`upper` と `lower` を設定してください。`memembed` ではタンパク質の上下が逆になる場合があるため、上下の層で組成が異なるときは `orientation: input` が必要です。

| キー | デフォルト値 | 意味 |
|---|---|---|
| `margin_A` | 15.0 | タンパク質から箱の側面までの最小距離（Å） |
| `water_A` | 17.5 | タンパク質と二重層を合わせた全体の上と下のそれぞれに置く水の厚さ（Å） |

## 膜系で mdflow が使う既定値（未指定の項目）

値は Lipid21 の検証に使われたものです（[Dickson et al. 2022](https://doi.org/10.1021/acs.jctc.1c01217)）。`input.pdb` から構築するとき、`forcefield.water` が未指定または `tip3p` であれば、未指定のタンパク質・水力場キー（`protein`、`water`、`water_box`、`water_frcmod`、`ions_frcmod`）が `ff14SB` と `TIP3P` に切り替わります。別の水モデルを明示した場合は自動切替は行われません（`packmol-memgen` には `--ffwat tip3p` が渡されます）。`system.yaml` に明記した値はそのまま使われます。持ち込みトポロジー（`membrane: {}`）では MD の設定だけが切り替わり、既存トポロジーの力場は変更されません。

| 設定 | 水中 | 膜 |
|---|---|---|
| タンパク質と水 | ff19SB、OPC | ff14SB、TIP3P |
| 圧力制御 | モンテカルロ法、等方 | Berendsen 法（`barostat: 1`、緩和時間 1 ps）。箱の x と y の長さを同じ倍率で、z の長さを独立に変える。表面張力は 0 |
| `gamma_ln` | 2 ps⁻¹ | 1 ps⁻¹ |

モンテカルロ法のバロスタットを使うと、Lipid21 の脂質 1 分子あたりの面積が平均 3.8 Å² 小さくなるため、力場の著者は Berendsen 法を勧めています。ff14SB は TIP3P と組み合わせる AMBER のタンパク質力場です。

脂質は溶媒として扱います。最初のエネルギー最小化で動き、平衡化の位置拘束は溶質だけにかかります。この最初のエネルギー最小化はデフォルトでは最急降下法だけで行います（`md.minimize.stage1.ncyc` を `maxcyc` と同じ値にします）。詰めた脂質の重なりが残っている間に共役勾配法を使うと、pmemd が異常終了することがあるためです。ステージの構成は水中の系と同じです。平衡化は 50 ns 程度を推奨します（[平衡化の長さ](running.ja.md#平衡化の長さ)）。

## 検査

- `input.pdb` から二重層を構築するとき、脂質が溶質の環またはコレステロールの環を貫通している場合、`prepare` は停止します。貫通は MD では解消しないためです。`margin_A` を 1 Å 変え、`mdflow run -c system.yaml --to prepare --force` で `a_top/` を作り直してください（単独の `mdflow prepare` には `--force` がないため、既存のトポロジーや未完了マーカーがある場合は `run --to prepare --force` を使います）。近すぎるだけの原子はエネルギー最小化で離れます。
- エネルギー最小化では脂質の二重結合と不斉中心を二面角の拘束で保ちます。詰めた直後の二重層では脂質どうしが重なっていて、引き離すときにシスの結合がトランスに変わったり、不斉中心が反転したりすることがあるためです。それでも変わった場合、このステージは停止します。持ち込みの二重層で異常が出た場合は作成元のツールで修正してから取り込み直してください。
- `input.pdb` から構築した場合、`a_top/prepare_summary.json` に、各層のリン脂質の数と、溶質の周期像どうしの距離（膜の面内と法線方向）を記録します。
- 平衡化の判定（gate）で、膜の面に平行な箱の断面積、上下の層のリン原子の面の間の距離、二重層の中央 20 Å にある水分子の数を記録します。組成とタンパク質によって変わるため、基準値は設けていません。
- `mdflow membrane -c system.yaml` は、保存した全フレームについて、ステージ名、時刻、箱の断面積、リン原子の面の間の距離、上下の層のリン脂質数（`upper`、`lower`）、二重層の中央 20 Å にある水分子の数を `repNN/membrane.tsv` に書き出します。本計算の解析には、断面積の持続的な増減が見られなくなった後のフレームを使ってください。

## 別のツールで構築した二重層

直交周期箱内に xy 平面と平行な平面状の Lipid21 二重層があり、mdflow が認識できる Lipid21 形式（tail–head–tail の残基配列）のリン脂質を 32 分子以上含む系（CHARMM-GUI の AMBER 形式出力など）は、`input.parm7` と `input.rst7`（[別のツールで構築した系](imported_systems.ja.md)）に空の節を添えて指定します。

```yaml
membrane: {}
```

`minimize` または `equilibrate` から開始する場合は、トポロジー内で溶質残基を水・イオン・脂質より前に配置してください（[別のツールで構築した系](imported_systems.ja.md)）。トポロジーに二重層があるのに `membrane` 節がない場合、箱が水中の系と同じように伸縮してしまうため、`prepare` は停止します。

## 制限

- 扱うのは、xy 平面に平行な平面状の二重層 1 枚です。曲がった膜、小胞、ナノディスクは構築しません。
- `md.engine: openmm` は使えません。OpenMM に Berendsen 法のバロスタットがないためです。
- `mmpbsa` ステージはスキップされます。このステージの陰溶媒は、複合体の周囲がすべて水であることを前提とするためです。
