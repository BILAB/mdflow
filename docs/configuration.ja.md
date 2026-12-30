# 設定

[English](configuration.md) | 日本語

`system.yaml` には MD と MM/PBSA の設定を記述します。`mdflow init NAME` を実行すると水中系向けの雛形が `NAME/system.yaml` に書き出されます（`--with-cofactor` を付けると補因子用のプレースホルダ欄を追加します。パラメータファイル自体は生成しません）。膜タンパク質系では `solvent.buffer_A` を含まない新規ファイルを作成してください（[膜タンパク質](membrane.ja.md)）。

真偽値は引用符を付けずに `true` または `false` と書きます。`replicas` など整数を求める項目には整数を指定し、小数を指定できる項目には整数も使えます。同じ設定ブロック内で各キーは 1 回だけ指定してください。

## 2 鎖のタンパク質–リガンド系の設定例

既定の力場とローカル設定で水中の MD だけを行う場合（`--to production`）、`input: { pdb: complex.cif }` だけで設定が成立します。2 鎖の複合体で MM/PBSA まで行う設定例は次のとおりです。

```yaml
input: { pdb: complex.cif }
forcefield: { protein: ff19SB, water: opc, general: gaff2 }
mmpbsa:
  receptor_chains: [A]
  ligand_chains: [B]
  method: gb             # generalized Born, or pb (Poisson-Boltzmann; settings under mmpbsa.pb)
hpc: { site: local }     # or pbs / torque / slurm / uge / path to your own profile YAML
```

PDB の登録構造の多くのように、リガンドの鎖 ID がタンパク質と同じ場合は、鎖の代わりに `ligand_mask` を指定します。`mmpbsa: { ligand_mask: ":LIG" }` は溶媒を含むトポロジーに対して評価され、`strip_mask` で溶媒・イオンを除いた後に残るリガンド以外の残基を受容体として扱います。`mmpbsa.ligand_mask` は `receptor_chains`・`ligand_chains`・`receptor_extra` と併用できません。
mmCIF 入力では `receptor_chains` と `ligand_chains` に元の鎖 ID をそのまま指定します。
どのキーも指定しない場合は 2 番目の鎖をリガンドとみなします。ほかの分子もリガンドになりうる場合、つまり同じ配列の二量体や、2 番目の鎖がペプチドまたは核酸で複合体に低分子も含まれる場合は停止します。

省略すると別の設定に従う項目が 2 つあります。`mmpbsa.radii` は `mmpbsa.igb` に従い（8 は `mbondi3`、2 と 5 は `mbondi2`、1 は `mbondi`、7 は `bondi`。`igb: 66` も指定できますが推奨半径の自動選択はなく、PB では `mmpbsa.pb.radii` を使用）、`mmpbsa.saltcon` は `solvent.ion_concentration` に従います。

## OPC 以外の水モデル

水中系で `forcefield.water` に `opc` 以外を指定する場合は、`water_box`、`water_frcmod`、`ions_frcmod` の設定も必要です（TIP3P なら `TIP3PBOX`、`frcmod.tip3p`、`frcmod.ionsjc_tip3p`）。これらを省略すると水ボックスとイオンのパラメータが OPC のままになるため、mdflow は設定の読み込み時に停止します（`input.pdb` から膜系を構築する場合、`forcefield.water` が未指定または `tip3p` のときは、未指定のタンパク質・水力場の既定値として `ff14SB` と `TIP3P` が使われます。[膜タンパク質](membrane.ja.md)を参照）。
`prepare` は `solvateBox` の箱を原子の範囲まで縮め、箱の面をはさんで重なる水を取り除きます。このため最初の NPT は約 0.9 g/cm³ の密度から始まります。塩のイオン対の数は平衡化で縮む箱の体積ではなく、水分子の数から決めます。`ion_concentration: 0.15` では水 369 分子に 1 対です。これに加えて溶質の正味電荷を打ち消す対イオンを加えます。

## `input.pdb` には溶質の構造を指定

`prepare` は `input.pdb` を `a_top/complex.cif` にコピーし、`equilibrate` ステージはこのファイルから位置拘束マスクを `:1-{n_solute_residues} & !@H=` と決定します（`md.equilibrate.restraint_mask_template` で変更可）。残基数は `pdb.solute_residue_count()` で算出され、水と塩イオン（`Na+`、`Cl-`、`K+`。残基名は `defaults.py` に定義）は除外されます。したがって、入力に含まれる結晶水は拘束**されません**が、Mg²⁺ などの他のイオンは溶質として数えられます。

このマスクはトポロジー内で溶質残基が先頭に並んでいることを前提としています。tleap は水を溶質の後ろへ移動させますが、それ以外の順序は入力のまま維持します。そのため、入力構造でリガンドより前に塩イオン（`NA`、`CL`、`K`）があると、そのイオンがマスク範囲に入り、リガンドが範囲外へ押し出されてしまいます。この場合、`equilibrate` は該当残基を示すエラーを出して停止するため、塩イオンはリガンドの後ろへ移動するか削除してください。

mmCIF 入力では `a_top/residue_map.json` に溶質の元の鎖 ID、残基番号、挿入コードと、LEaP および最終トポロジーでの残基連番との対応を記録します。

系ごとに一度はマスクを確認してください。ステージが決定した期待マスクは実行時に表示され、最初の平衡化セグメントに書き出されたマスクが `c_eq/md1.in` に記録されます。平衡化の判定（gate）では `c_eq/md1.in` のマスクを期待値と照合します。

```console
$ grep restraintmask rep01/c_eq/md1.in
  ntr=1, restraintmask=':1-234 & !@H=', restraint_wt=10.0,
```

## 拘束：2 原子なら距離、3 原子なら角度

```yaml
restraints:
  distance:
    - atoms: [":11@OG", ":234@PG"]          # 2 atoms -> distance, Angstrom
      r1: 0.0
      r2: 0.5
      r3: 3.3
      r4: 8.0
      k: 10.0                               # kcal/mol/A^2
      comment: forming bond
    - atoms: [":453@O44", ":453@C66", ":453@CAH"]   # 3 atoms -> ANGLE about the middle one
      r1: 0.0                               # r1..r4 in DEGREES
      r2: 85.0
      r3: 135.0
      r4: 180.0
      k: 100.0                              # kcal/mol/rad^2  (AMBER uses k*dtheta^2, no 1/2)
      comment: Buergi-Dunitz window
```

距離の拘束では、どの数値も省略できます。デフォルトは `r1: 0`、`r2: 0.5`、`r3: 3.2`、`k: 2` で、`r4` は 8 Å です（`r3` が 5 Å を超える場合は `r3` + 3 Å）。角度の拘束では `r2`、`r3`、`k` が必須です。どちらの拘束でも、数値の順序が正しくない場合や、範囲の外で力が働かない場合は停止します。

いずれの形式の拘束も同じ `disang.rst` に書き込まれ、`minimize`、`equilibrate`、`rest_pr`、`pre_pr` で適用されます（`md.production.restraints: true` の場合は `production` でも適用されます）。

原子は `:INDEX@ATOM` の形で指定します。`INDEX` はトポロジーの残基の連番で、入力構造の残基番号ではありません。`AA:42@SG` のように鎖 ID を前に付けると、その残基が入力構造で別の鎖に属していた場合に停止します。mmCIF 入力では元の残基番号と連番の対応が `a_top/residue_map.json` に記録されます。

**角度を 1–3 距離で代用しないでください。** 余弦定理による変換では角度を挟む 2 辺の長さを固定と仮定する必要があるため、サンプリングされる距離に応じて角度の範囲がずれます。たとえば r = 3.6 Å（C=O = 1.239 Å）で変換した 85–135° の範囲は、r = 3.40 Å では 94–156°、r = 3.76 Å では 78–123° に変化します。さらに拘束の抜け道も生じます。角度を 75° に保ったまま r を 3.83 Å まで伸ばしても 1–3 距離の下限は同様に満たされるため、代用の距離拘束を強めても角度は固定されず、かえって*距離*のほうが範囲外になります。

## 知っておくとよい平衡化の設定

| キー（`md.equilibrate` 配下） | デフォルト値 | 変更する理由 |
|---|---|---|
| `keep_trajectories` | `true` | `false` にするとステージ終了後に `c_eq/md*.nc` を削除し、平衡化判定（gate）のフレーム数項目が `SKIP` になります（他項目は判定続行）。`true` のまま手動で `c_eq/md*.nc` を削除すると再開時のフレーム数判定で停止します。平衡化の状態確認や拘束座標の再計測を行う場合は `true` のままにしてください。 |
| `ntwx` | 25000 | 25000 ステップ以上のセグメントで 1 フレームあたり 50 ps に相当し（25000 ステップ未満のセグメントではそのステップ数を間隔に使用）、デフォルトの 10 ns の平衡化では NPT 全体で 196 フレーム保存されます。 |
| `dumpfreq` | `ntwx` | 拘束の記録（`<segment>_dist.dat`）を出力するステップ間隔です。AMBER は `DUMPFREQ` の重み変更設定がある場合に**限り** `DUMPAVE` ファイルを出力するため、この設定によって拘束の記録が作られます。 |

## デフォルト値

MD と MM/PBSA の数値のデフォルト値は `src/mdflow/defaults.py` に集約されています。デフォルト値は `system.yaml` で上書きし、生成された `.in` ファイルは直接編集しないでください。一方、解析区間、ブロックサイズ、PCA の成分数、スナップショットの採取方法・数・乱数シードは明示的に指定する必要があります。主要な文献、正確な設定、検証根拠の限界は[方法とデフォルト値の根拠](../skills/mdflow/methods_and_defaults.md)を参照してください。報告書では実際に使用した方法を引用し、デフォルト値を変更した場合はその値、単位、出典または実用上の理由を明記してください。
