# HPC への投入

[English](hpc.md) | 日本語

同梱のサイトプロファイル（`local`、`pbs`、`torque`、`slurm`、`uge`）は `src/mdflow/sites/` にあり、汎用的なプレースホルダのみを含みます（クラスタ用プロファイルでは、少なくとも `conda_init`、AMBER の読み込み先、CPU/GPU 資源の指定を環境に合わせて書き換えてください）。クラスタ固有の値（キュー名、AMBER のパス、conda 環境、ノード指定）は、必ずパッケージ外に置いたプロファイルに記述して `system.yaml` から参照してください。

```yaml
hpc:
  site_file: ~/site_profiles/our_cluster.yaml
```

```bash
mdflow submit -c system.yaml --jobname myrun --dry-run
mdflow submit -c system.yaml --jobname myrun
```

`submit` はレプリカごとに 1 つのスクリプト `submit_<jobname>_rNN.sh`（内部で `mdflow run ... --replica N` を実行）を生成して投入します。最初に開始されたレプリカのジョブが `a_top/` を作成し、他のジョブは作成が終わるまで待機します。既定の実行範囲は `prepare` から `mmpbsa` まで、ジョブ名は `mdflow`、作業ディレクトリは `system.yaml` の親ディレクトリです。`-w/--workdir`、`--site {local,pbs,torque,slurm,uge,<path>}`、`--jobname`、`--from <stage>`、`--to <stage>`、`--replica N`、`--dry-run`（スクリプトの書き出しだけを行い、投入もローカル実行もしない）に対応します。`--dry-run` で投入前にスクリプトを確認できます。`system.yaml` に `hpc.site_file` が設定されている状態で `--site` を付けると、その実行では `--site` のプロファイルが優先され警告が出ます。`system.yaml` のプロファイルを使う場合は `--site` を省いてください。

設定は「組み込みの既定値 → サイトプロファイル → `system.yaml` 内の `hpc` に明記した非 `null` 値」の順で上書きされます（`null` の項目は統合時にスキップされ、`--site` 指定時はそのプロファイルの `scheduler` が使われます）。MPI プロセス数の既定値は統合後の `ncpus` です。少ないプロセス数で実行するには、`mpi_np_minimize` に 1 から `ncpus` までの整数を指定します。

UGE では `queue` が `-q` に反映されます。`ngpus` が 1 以上の場合は `uge_gpu_resource` にサイトの GPU 資源名を指定します（`uge_resources` に `ngpus` と同数の GPU 資源がすでに指定されていれば省略可）。`ncpus` が 2 以上の場合は `uge_parallel_env` にサイトの並列環境名を指定します。mdflow はこれらの設定から GPU 台数と CPU スロット数を書き出します。既存のプロファイルを移行する場合は、対応する生指定を `uge_resources` と `extra_pbs_directives` から削除してください。

制限時間に達したジョブは同じスクリプトで再開できます。`prepare` が強制終了した場合、ロックを所有するプロセスが同じホスト上にあり、すでに終了していることを確認できれば、mdflow は `a_top/.prepare.lock` を引き継ぎます。所有者が別のホストのプロセスの場合は待機メッセージに所有者とロックのパスを表示します。プロセスとジョブの停止を確認してから、メッセージ内のロック削除コマンドを実行して再投入してください。

投入後はスケジューラのキューコマンドでジョブの状態を確認してください（`<jobid>` は投入時に表示されたジョブ ID に置き換えます。`site: local` はキューを介さず `mdflow submit` 内でそのまま実行されます）。

```bash
# PBS / TORQUE / UGE
qstat -u "$USER"          # 自分のジョブ一覧を表示
qstat '<jobid>'           # PBS / TORQUE で 1 件を確認（UGE では `qstat -j '<jobid>'`）

# Slurm
squeue -u "$USER"         # 自分のジョブ一覧を表示
squeue -j '<jobid>'       # 1 件を確認
```
