# パイプラインの実行

[English](running.md) | 日本語

`mdflow run` は系を 1 回構築し（`prepare`）、レプリカごとに以下のステージを順に実行します。出力はステージごとのディレクトリに分かれます。

## ステージと出力ディレクトリ

パイプラインは最大 7 つのステージを順に実行します。`prepare`（`a_top/`）、`minimize`（`b_min/`）、`equilibrate`（`c_eq/`、昇温 NVT 1 セグメント `md1` と NPT 8 セグメント `md2`–`md9`）、`rest_pr`（`d_rest_pr/`）、`pre_pr`（`e_pre_pr/`）、`production`（`f_pr/`）、`mmpbsa`（`g_mmpbsa/`）の順です。`rest_pr` と `pre_pr` は `restraints.distance` が空でなく各段の `enabled`（`md.rest_pr.enabled`、`md.pre_pr.enabled`）が `true` のときだけ実行され、膜系では `mmpbsa` がスキップされます。

<img src="figures/stages.ja.svg" alt="ステージは prepare（a_top）、minimize（b_min）、equilibrate（c_eq、既定 10 ns・大きな複合体や膜系は約 50 ns 推奨）、rest_pr（d_rest_pr、既定 50 ns）、pre_pr（e_pre_pr、既定 約 10 ns）、production（f_pr、既定 200 ns）、mmpbsa（g_mmpbsa、膜系ではスキップ）の順に実行される。溶質の重原子への位置拘束は equilibrate でのみかかり、その強さは 10 から 0.1 kcal/mol/Å² まで段階的に下がる。100 K から 300 K へ昇温する NVT（md1）で 10、続く 8 セグメントの NPT（md2〜md9）で 10、10、5、2、1、0.5、0.2、0.1。system.yaml で設定した距離と角度の拘束は、minimize、equilibrate、rest_pr では最大強度でかかり、pre_pr では 1、0.5、0.2、0.1、0.05、0.02、0.01 の係数が掛かり、production では既定でかからない。平衡化の判定（gate）は次の MD ステージ（rest_pr、pre_pr、production）に進む前に行われる。rest_pr と pre_pr は拘束を設定し有効にした場合のみ実行される。">

既定の出力先は `system.yaml` の親ディレクトリです。`-w`（`--workdir`）で出力先を変えられますが、`status`・`gate`・`membrane` にも同じ `-w` を渡してください。入力構造と独自パラメータの相対パスは、`-w` を指定した場合でも常に `system.yaml` の親ディレクトリを基準に解決されます。

```
mysys/
├── system.yaml              # config (input, force field, MD, MMPBSA, HPC)
├── complex.cif              # your structure
├── a_top/                   # tleap solvate + ions (shared by all replicas)
├── rep01/ … rep03/          # one directory per replica
│   ├── b_min/               # 2-stage minimization
│   ├── c_eq/                # NVT heat (md1) + 8 descending positional-restraint NPT segments (md2..md9)
│   ├── d_rest_pr/           # restraints at full strength, no positional restraints
│   ├── e_pre_pr/            # gradual restraint release (force constants scaled down)
│   ├── f_pr/                # production MD, segments md1..mdN joined into md.nc
│   ├── g_mmpbsa/            # ante-MMPBSA + per-residue + pairwise decomp (water only)
│   └── membrane.tsv         # bilayer area, P–P distance, leaflet counts, core water (mdflow membrane)
└── submit_mdflow_r01.sh …   # one submit script per replica (mdflow submit)
```

<img src="figures/layout.ja.svg" alt="作業ディレクトリには、ユーザーが用意した system.yaml と構造ファイル、a_top（1 回だけ構築され、全レプリカで共有。complex.parm7、complex.rst7、complex.pdb を含む）、レプリカごとのディレクトリ（rep01 から rep03。それぞれに run.log、status.json、mdflow membrane 実行時の membrane.tsv）、レプリカごとの投入スクリプトがある。レプリカのディレクトリには、ステージのディレクトリが b_min（エネルギー最小化）、c_eq（平衡化セグメント md1 から md9。gate.json を含む）、d_rest_pr（最大強度の拘束）、e_pre_pr（拘束の段階的な解除）、f_pr（production。セグメント md1 から mdN を md.nc に連結）、g_mmpbsa（RESULTS_MMPBSA.dat）の順に並ぶ。MD の各ステージのディレクトリには run_record.jsonl がある。">

MD の各ステージのディレクトリには `run_record.jsonl` が出力され、エンジンとその引数、pmemd が使用した乱数シード、および入力・トポロジー・初期座標・拘束の各ファイルの SHA-256 ハッシュがセグメントごとに記録されます。`md.seed` を設定するとセグメントごとのシードを固定できます（レプリカ・ステージ・セグメントごとに異なるシードが割り当てられます）。未設定の場合は pmemd がシードを選択します。

## 平衡化の長さ

デフォルトの平衡化は合計 10.0 ns です。200 ps の NVT 昇温（`md1`）に続き、10 ps（`md2`）、190 ps（`md3`）、および 1.6 ns × 6 区間の NPT（`md4`〜`md9`、2 fs 刻みで各 `800000` ステップ）を実行し、`ntwx: 25000`（50 ps ごとに 1 フレーム、`ntwx` よりステップ数が少ないセグメントではそのステップ数を間隔に使用）でトラジェクトリを保存します。大きな複合体や膜タンパク質では、箱の寸法が最も速く変化する最初の NPT セグメントを短いまま保ち、後半 6 つの NPT セグメントを各 8.3 ns へ延ばして 50 ns 程度（合計 50.2 ns）にしてください。

```yaml
md:
  equilibrate:
    # 50.2 ns: heating 200 ps, then 10 ps, 190 ps and 6 x 8.3 ns
    npt_steps: [5000, 95000, 4150000, 4150000, 4150000, 4150000, 4150000, 4150000]
```

## 平衡化の判定（gate）

自動の判定は平衡化の次に行う MD ステージ（`rest_pr`、`pre_pr`、`production` のうち最初に実行する段）の直前で実行されます。`--to equilibrate` で止めただけでは自動判定は走らないため、平衡化直後に確認したい場合は `mdflow gate -c system.yaml` を実行してください（`mdflow gate` は `md.gate.enabled: false` でも判定します）。持ち込み系で `input.start` が平衡化より後の場合、自動判定はスキップされます。

判定は完了した平衡化の出力ファイルから行います。検証項目は `c_eq/md1.in` に記録された位置拘束マスクと期待値（`md.equilibrate.restraint_mask_template` で変更可）の一致、最終温度（`|T − temp_final| < 15 K`）、最小化後の構造からの溶質 RMSD（`< 2 Å`、`input.start: equilibrate` では渡した座標を基準。詳細は[別のツールで構築した系](imported_systems.ja.md)）、正味電荷（`|q| < 0.001 e`）、`&rst` ブロックの総数と各拘束トレースの先頭行の列数の一致、そして `keep_trajectories: true` の場合に NPT セグメント全体で 50 フレーム以上が保存されていることです。`keep_trajectories: false` のときはフレーム数判定だけが `SKIP` となり、ほかの項目は引き続き判定されます。1 つでも不合格になると実行は停止し、全項目の結果が `c_eq/gate.json` に書き出されます。基準は `md.gate`（キーは `defaults.py` を参照）で変更して `mdflow gate -c system.yaml` で再判定するか、`md.gate.enabled: false` で無効化できます。

RMSD を求める際の構造の重ね合わせには溶質の Cα 原子を使います。3 原子に満たない場合は溶質の主鎖重原子を使い、それでも足りなければ溶質の全重原子を選びます。使用したマスクは `c_eq/gate.json` に記録されます。原子を明示する場合は、3 原子以上を選ぶ AMBER マスクを `md.gate.rmsd_mask` に設定してください。

## 再開

セグメントを再利用するには `md.engine` を記録された実行エンジンにそろえてください。エンジンを変更する場合は新しい出力ディレクトリを使います。本計算のトラジェクトリ連結はパスに空白を含んでいても動作します。

MD の各ステージの完了判定には完結した native 出力とリスタートファイルが必要です。production ではさらに、最終ステップ、トラジェクトリの原子数・フレーム数、座標が有限値であること、native の時刻順も検証します。同じコマンドを再実行すると最初の未完了セグメントから再開します。既存の結果を再利用するには、生成される入力・拘束の一致に加え、記録済みのトポロジーと前ステージのリスタートファイルのハッシュが、現在のファイルのハッシュと一致していなければなりません。来歴情報の欠落や不一致がある場合は、ステージに応じた再実行手順を表示して停止します。`--from` より前のステージは完了済みで、同様のハッシュ照合を通過している必要があり、入力の比較はそのステージを実行するときにのみ行われます。特定のステージだけをやり直すには `mdflow run -c system.yaml --from STAGE --to STAGE --force` を使います。`--force` だけを指定すると、全レプリカで `prepare` 以降の全ステージをやり直します。`prepare` と MD の各ステージでは、強制再実行の前に古い出力を退避して正常完了まで未完了マーカーを残すため、途中で中断しても古い後続セグメントが暗黙に再利用されることはありません。一方、`mmpbsa` への `--force` は以前の結果を退避せずに直接上書きします。

`mdflow status` の `mmpbsa: true` は、`RESULTS_MMPBSA.dat` から結合エネルギーを読み取れた状態を表します。`mdflow run` が `mmpbsa` を再利用する際は、これに加えて設定で要求されたエネルギー分解の出力ファイル、溶媒モデル、来歴記録も検証します。

## 実行の監視

各実行ディレクトリ（`repNN/`、`prepare` では作業ディレクトリ）には、pmemd の出力を解析せずに監視ツールから参照できる 2 つのファイルが出力されます。`run.log` には 1 行に 1 つの JSON オブジェクトが追記され、`ts`、`event`、`stage`、`segment` と、イベント（`pipeline_start`、`stage_start`、`segment_start`、`segment_done`、`stage_done`、`stage_skipped`、`gate`、`failed`、`interrupted`、`pipeline_done`）ごとのフィールドが記録されます。`status.json` は状態変化のたびに更新され、`state`（`running`、`failed`、`done` のいずれか）、`stage`、`segment`、`updated`、`host`、`pid` のほか、失敗時には `error`（種別とメッセージ）を含みます。レプリカの失敗はそのレプリカのディレクトリ内にのみ記録されるため、全レプリカの状態をまとめて確認するには `jq -r '[input_filename, .state, .stage, .segment] | @tsv' rep*/status.json` を使います。gate で不合格になった場合は `stage: gate` となり、検査項目と理由は `run.log` に記録されます。外部から強制終了された実行（walltime 超過、ノード喪失など）では `failed` を書き込めないため、`status.json` は `state: running` と古い `updated` のまま残り、`host` 上で該当 `pid` のプロセスが停止した状態になります。mdflow はこれらのファイルを実行制御の判断には使わず、書き込みに失敗しても警告を出すだけです。
