# 別のツールで構築した系

[English](imported_systems.md) | 日本語

mdflow は別のツールで構築した系の計算も実行できます。その AMBER トポロジーと座標を、`input.pdb` の代わりに `input.parm7` と `input.rst7` で指定します。

```yaml
input:
  parm7: built/system.parm7
  rst7: built/system.rst7     # or one file per replica: [a.rst7, b.rst7, c.rst7]
```

AMBER 力場を使用し、溶媒和と中和が済んでいる系が必要です。たとえば、自作の tleap スクリプトで構築した系や、`prepare` では構築できないジスルフィド結合以外の残基間結合を含む系が当てはまります（[既知の制限](scope_and_limits.ja.md#既知の制限)）。`prepare` はファイルを検査し、内容を変更せずに `a_top/complex.parm7` と `a_top/complex.rst7`（レプリカごとのファイルをリストで指定した場合は `a_top/complex.repNN.rst7`）へコピーします。以降のステージは mdflow が構築した系と同じように実行されます。検査では CHARMM 形式（chamber）または AMOEBA 形式のトポロジー、原子数がトポロジーと異なる座標ファイル、周期境界のボックス情報を含まない座標ファイル、絶対値が 0.001 e 以上の正味電荷のいずれかがあると停止します。`forcefield` と `solvent` は完成済みのトポロジーには作用しないため、どちらか一方でも `input.parm7` と併せて設定するとエラーになります。脂質二重層を含むトポロジーには `membrane: {}` が必要です（[膜タンパク質](membrane.ja.md#別のツールで構築した二重層)）。

`input.start` には渡した座標から開始するステージを指定します。mdflow は `prepare` の次にそのステージを実行し、途中のステージは実行されず `mdflow status` では skipped と表示されます。

| `input.start` | 座標 | `prepare` の後に実行されるステージ |
|---|---|---|
| `minimize`（デフォルト） | 構築したままの系 | すべて |
| `equilibrate` | エネルギー最小化後の構造 | 平衡化以降。gate はこの座標を基準に溶質 RMSD を計算します |
| `rest_pr`、`pre_pr` | 平衡化済みの系のリスタートファイル（速度の有無は不問。`restraints.distance` の設定と対象段の `enabled: true` が必須） | そのステージ以降。平衡化の判定（gate）は行いません |
| `production` | 平衡化済みの系のリスタートファイル（速度の有無は不問） | `production`（水中系では `mmpbsa` も）。平衡化の判定（gate）は行いません |
| `mmpbsa` | `input.rst7` の代わりに `input.trajectory`（NetCDF） | そのトラジェクトリに対する MM/PBSA |

<img src="figures/start.ja.svg" alt="input.start の値ごとに 1 行で、どの行でも input.parm7 を渡す。prepare は常に実行され、ファイルを検査して a_top にコピーする。start: minimize（デフォルト）では input.rst7 に構築したままの系を渡し、すべてのステージが実行される。start: equilibrate ではエネルギー最小化後の構造を渡し、minimize は実行されない。start: rest_pr、pre_pr、production では平衡化済みの系のリスタートファイル（速度の有無は不問）を渡し、そのステージから開始する。それより前のステージは実行されず、平衡化の判定（gate）も行われない。start: mmpbsa では input.rst7 の代わりに input.trajectory（NetCDF）を渡し、mmpbsa だけが実行される。gate が行われるのは最初の 2 行だけ。">

位置拘束マスクが `:1-{n_solute_residues} & !@H=` であるため（[`input.pdb` には溶質の構造を指定](configuration.ja.md#inputpdb-には溶質の構造を指定)）、`minimize` と `equilibrate` ではトポロジー内で溶質残基が先頭に並んでいる必要があります。`n_solute_residues` は水、1 価の塩イオン（`Na+`、`Cl-`、`K+` など）、および認識された二重層の脂質を除いたトポロジーの全残基数です。溶質残基より前に水や塩イオンがあると `prepare` は停止します。

`rest_pr`、`pre_pr`、`production` では、リスタートファイルに速度が含まれていればその速度から計算を継続し、速度を含まない場合は開始するステージの温度でレプリカごとに新しい速度を割り当てます。`input.coordinates_only: true` を設定すると、速度を含むリスタートファイルからも座標とボックスだけを読み込みます（AMBER の `ntx=1`、`irest=0` に相当）。

新しい速度で開始すると時刻は 0 ps になり、計算を継続する場合はリスタートに記録された時刻を引き継ぎます。

`input.rst7` と `input.trajectory` のリストにはレプリカの順にファイルを 1 つずつ指定します。リストの長さが最上位キー `replicas` の値（デフォルトは 3）と一致しないと停止します。`input.rst7` にファイルを 1 つだけ指定すると、すべてのレプリカでそのファイルが使われます。速度付きリスタートから複数レプリカを継続する場合は、座標・速度・周期箱のいずれかが異なるファイルをレプリカごとに指定してください（新しい速度を割り当てる場合は `input.coordinates_only: true` を設定）。トラジェクトリが 1 つの場合、`replicas` は未設定なら 1 になり、同じトラジェクトリを複数レプリカに指定すると停止します。MM/PBSA はフレーム番号で選ぶためトラジェクトリの時刻は使いません。

parm7 には鎖 ID がありません。持ち込んだ複合体で MM/PBSA を行う場合は、`receptor_chains` と `ligand_chains` の代わりに `mmpbsa.ligand_mask`（例：`mmpbsa: { ligand_mask: ":311" }`）を指定します。拘束の原子も鎖の接頭辞を付けず（`":311@C1"`）、トポロジーの残基番号で指定します。`input.rst7` を指定した場合は `prepare` が `a_top/complex.pdb` も書き出すため、残基番号はこのファイルで確認できます。
