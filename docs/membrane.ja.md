# 膜タンパク質

[English](membrane.md) | 日本語

`system.yaml` に `membrane` の節を書くと、`prepare` が溶質を平面の脂質二重層に埋め込み、MD の各ステージは脂質の力場 Lipid21 に合わせた設定で実行されます。

```yaml
input: { pdb: complex.pdb }      # z is the normal of the membrane, z = 0 its middle
membrane:
  lipids: { POPE: 3, POPG: 1 }   # proportions, the same in both leaflets
```

AmberTools に含まれる `packmol-memgen` が、水素を付けた溶質の周りに二重層と水を詰めます。約 7 万原子の系で 20 分かかりました。溶質の名前・順序・立体配置は保たれ、塩は膜のない系と同じ方法で水の中に加えます。

## タンパク質の向き

| `membrane.orientation` | 用途 |
|---|---|
| `input`（デフォルト） | `input.pdb` の座標がすでに膜の座標系にある場合。[OPM データベース](https://opm.phar.umich.edu/)の構造と、その PPM サーバーの出力が該当します。`DUM` 原子は削除してください |
| `memembed` | `packmol-memgen` が疎水性の表面からタンパク質の位置を決めます。N 末端は常に下側（z < 0）に置かれます。MD の前に `a_top/complex.pdb` で結果を確認してください |

予測した複合体は、その酵素または近縁の酵素の OPM の構造に重ね合わせてください。N 末端に膜アンカーを持つ酵素では、アンカーをモデルに残します。

## 脂質

組成は生物種と膜の種類によって異なります。デフォルト値はなく、`lipids` がなければ停止します。出発点の例：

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

OPM の構造では、O という名前の `DUM` 原子が膜の外側を示します（4TQ3 と 3UON では z > 0）。`memembed` ではタンパク質の上下が逆になる場合があるため、上下の層で組成が異なるときは `orientation: input` が必要です。

| キー | デフォルト値 | 意味 |
|---|---|---|
| `margin_A` | 15.0 | タンパク質から箱の側面までの最小距離（Å） |
| `water_A` | 17.5 | タンパク質と二重層の上下に置く水の厚さ（Å） |

## 膜の系で変わる設定

値は Lipid21 の検証に使われたものです（[Dickson et al. 2022](https://doi.org/10.1021/acs.jctc.1c01217)）。`system.yaml` に書いた値はそのまま使われます。

| 設定 | 水中 | 膜 |
|---|---|---|
| タンパク質と水 | ff19SB、OPC | ff14SB、TIP3P |
| 圧力制御 | モンテカルロ法、等方 | Berendsen 法（`barostat: 1`、1 ps）。x と y を一緒に、z を独立に動かす。表面張力なし |
| `gamma_ln` | 2 ps⁻¹ | 1 ps⁻¹ |

モンテカルロ法のバロスタットを使うと、Lipid21 の脂質 1 分子あたりの面積が平均 3.8 Å² 小さくなるため、力場の著者は Berendsen 法を勧めています。ff14SB は、TIP3P と組み合わせる AMBER のタンパク質力場です。

脂質は溶媒として扱います。最初のエネルギー最小化で動き、平衡化の位置拘束は溶質だけにかかります。ステージの構成は水中の系と同じです。平衡化は 50 ns 程度を推奨します（[平衡化の長さ](running.ja.md#平衡化の長さ)）。

## 検査

- 脂質の原子が溶質から 1.7 Å 未満にある場合、`prepare` は停止します。脂質の鎖が芳香環を貫通した構造は、必ずこれに該当します。
- `a_top/prepare_summary.json` に、各層のリン脂質の数と、溶質の周期像どうしの距離（膜の面内と法線方向）を記録します。
- 平衡化の判定（gate）で、箱の面積、上下のリンの面の間の距離、疎水部の水の数を記録します。組成とタンパク質によって変わるため、基準値は設けていません。
- `mdflow membrane -c system.yaml` は、保存した全フレームのこれらの値を `repNN/membrane.tsv` に書き出します。本計算の解析は、面積が一定の傾向で変化しなくなった時点から始めてください。

## 別のツールで構築した二重層

Lipid21 の二重層を含むトポロジー（CHARMM-GUI の AMBER 形式の出力など）は、`input.parm7` と `input.rst7`（[別のツールで構築した系](imported_systems.ja.md)）に、空の節を添えて指定します。

```yaml
membrane: {}
```

トポロジーに二重層があるのに節がない場合、箱が水中の系と同じように伸縮してしまうため、`prepare` は停止します。

## 制限

- 扱うのは xy 平面にある平面の二重層 1 枚です。曲がった膜、小胞、ナノディスクは構築しません。
- `md.engine: openmm` は使えません。OpenMM に Berendsen 法のバロスタットがないためです。
- `mmpbsa` ステージはスキップされます。このステージの陰溶媒は、複合体の周囲がすべて水であることを前提とするためです。
