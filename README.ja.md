# mdflow

[![License](https://img.shields.io/github/license/BILAB/mdflow)](https://github.com/BILAB/mdflow/blob/main/LICENSE) [![Release](https://img.shields.io/github/v/release/BILAB/mdflow)](https://github.com/BILAB/mdflow/releases/latest) [![CI](https://github.com/BILAB/mdflow/actions/workflows/ci.yml/badge.svg)](https://github.com/BILAB/mdflow/actions/workflows/ci.yml)

[English](README.md) | 日本語

**mdflow** は水溶性および膜埋め込み型の酵素–基質複合体を対象に、1 つの構造ファイルと 1 つの `system.yaml` から **AMBER 力場による分子動力学（MD）** を実行するパッケージです。トポロジー構築、`pmemd`・`sander`・OpenMM（NVIDIA cuPotential 対応）による段階的 MD、**MM/PBSA**（Molecular Mechanics/Poisson–Boltzmann Surface Area）および **MM/GBSA**（Generalized Born）による結合エネルギー推定、トラジェクトリ解析、保存フレームからのスナップショット抽出、再現可能な HTML/Markdown 報告書の作成までを一貫して行います。Python パッケージ、CLI、agent skill の名前はいずれも `mdflow` です。

<img src="docs/figures/overview.ja.svg" alt="1. 入力：system.yaml に加えて、酵素–基質複合体の構造（CIF または PDB）または外部構築済みの parm7 と rst7。2. prepare が CIF/PDB の複合体を溶媒和・中和し（ff19SB・OPC・GAFF2）、あるいは外部構築済みの parm7・rst7 を取り込んで、全レプリカ共通のトポロジーを a_top/ に 1 回書き出す。3. 独立した各レプリカ（rep01〜rep03、ローカル実行または mdflow submit で HPC 投入）で minimize（b_min/、2 段階）、equilibrate（c_eq/、NVT + 8 段 NPT、既定 10 ns・大きな複合体は約 50 ns 推奨）、次の MD 段の直前の平衡化 gate、拘束設定時のみ rest_pr（d_rest_pr/、既定 50 ns）と pre_pr（e_pre_pr/、拘束の段階的解除、既定 約 10 ns）、production（f_pr/、既定で拘束なし、既定 200 ns）、mmpbsa（g_mmpbsa/、GB / PB 結合エネルギー）を実行。4. 軌跡 md.nc と analysis.yaml から mdflow analyze・mdflow sample・mdflow report で analysis/・snapshots/・report.html を生成する。" width="840">

## クイックスタート

### 1. インストール

```bash
git clone https://github.com/BILAB/mdflow
cd mdflow
conda env create -n mdflow -f conda-env.yml   # conda-forge から AmberTools を導入
conda activate mdflow
pip install -e '.[report]'                    # 図と HTML/Markdown 報告書を追加（.[mcp] は任意）
```

`conda-env.yml` は AmberTools（`tleap`、`antechamber`、`cpptraj`、`sander`、`MMPBSA.py`、`packmol-memgen`）を導入します。配布 wheel から導入する場合（`pip install 'mdflow[report]'`）も AmberTools を別途用意してください。サンプルとドキュメントは `<env>/share/mdflow/` に同梱されます。本計算の既定エンジンである `pmemd` は <https://ambermd.org/GetAmber.php> から別途導入します。`pmemd`、`sander`、OpenMM の詳細は [エンジンと AMBER のビルド](docs/engines.ja.md) を参照してください。

### 2. 動作確認（1UBQ）

リポジトリのルートで `mdflow` 環境を有効化した状態で、同梱の 1 レプリカ CPU `sander` の確認用サンプルを実行します（短時間確認のため平衡化 gate は無効、約 25 秒）。

```bash
cd examples/1ubq_protein && mdflow run -c system.yaml --to production
```

### 3. 自分の系での実行

水中の新規複合体を `pmemd` で計算する場合の基本手順です。

```bash
mdflow init mysys                      # 雛形 mysys/system.yaml を生成
cp my_complex.cif mysys/complex.cif    # 入力構造を配置
# mysys/system.yaml を編集（input.pdb、エンジン、独自リガンド設定、必要なら MM/PBSA の受容体・リガンドを指定）
mdflow run -c mysys/system.yaml --to production   # MM/PBSA まで実行する場合は --to production を外す
mdflow status -c mysys/system.yaml
```

`system.yaml` を編集する前に、対象に合うガイドを確認してください。

| 対象 | 参照ページ |
|---|---|
| 水中の新規複合体（CIF または PDB） | [設定](docs/configuration.ja.md)、[`examples/trypsin_benzamidine/`](examples/trypsin_benzamidine/README.ja.md) |
| Lipid21 脂質二重層中の膜タンパク質 | [膜タンパク質](docs/membrane.ja.md)（`mdflow init` の雛形に足さず新規 YAML を作成） |
| 外部ツールで構築済みの `parm7` と `rst7` | [別のツールで構築した系](docs/imported_systems.ja.md) |
| 反応用の距離・角度拘束 | [設定（拘束）](docs/configuration.ja.md#拘束2-原子なら距離3-原子なら角度) |
| クラスタ投入（PBS・TORQUE・Slurm・UGE） | [HPC への投入](docs/hpc.ja.md) |

## ワークフローのステージ

`mdflow run` はトポロジーを `a_top/` に 1 回構築し、独立した 3 つのレプリカ（`rep01/`〜`rep03/`）ごとに各ステージを前の最終リスタートから順に実行します。

**prepare → minimize → equilibrate → rest_pr → pre_pr → production → mmpbsa**

| ステージ | ディレクトリ | 内容 | 既定の長さ |
|---|---|---|---|
| `prepare` | `a_top/` | 水中での溶媒和・中和（`tleap`）または Lipid21 二重層の構築（`packmol-memgen`）を全レプリカ共通で 1 回実行 | |
| `minimize` | `b_min/` | 2 段階のエネルギー最小化 | |
| `equilibrate` | `c_eq/` | 300 K への定積（NVT）昇温と位置拘束を段階的に弱める 8 区間の定圧（NPT）平衡化。次の MD ステージへ進む前に平衡化 gate で検査 | 10 ns（大きな複合体・膜系は約 50 ns 推奨） |
| `rest_pr` | `d_rest_pr/` | 設定した距離・角度拘束を最大強度で保った MD | 50 ns |
| `pre_pr` | `e_pre_pr/` | 拘束の段階的解除（力の定数に 1 から 0.01 までの係数を掛ける） | 約 10 ns |
| `production` | `f_pr/` | 既定では拘束なしの MD | 200 ns |
| `mmpbsa` | `g_mmpbsa/` | Generalized Born（GB）または Poisson–Boltzmann（PB）による結合エネルギー推定と残基・ペア分解（膜系ではスキップ） | |

`rest_pr` と `pre_pr` は拘束を設定し、かつ該当ステージを有効にしている場合のみ実行されます。出力構成、推奨する平衡化長、gate の基準、再開手順は [パイプラインの実行](docs/running.ja.md) を参照してください。

## 主な機能

- CIF または PDB の構造に加え、別ツールで構築した `parm7` と `rst7` からも開始できます（[別のツールで構築した系](docs/imported_systems.ja.md)）。
- 指定組成の Lipid21 平面二重層に膜タンパク質を埋め込み、環貫通検査と脂質立体配置検査を行います（[膜タンパク質](docs/membrane.ja.md)）。
- 距離・角度拘束を `rest_pr` まで最大強度で維持し、無拘束の production の前に段階的に解除します（[設定](docs/configuration.ja.md)）。
- 平衡化の受け入れ基準（gate）と入出力ハッシュの照合により、中断した計算を安全に再開できます（[パイプラインの実行](docs/running.ja.md)）。
- MD エンジンに `pmemd`、`sander`、OpenMM（水系では NVIDIA cuPotential 対応）を選べます（[エンジンと AMBER のビルド](docs/engines.ja.md)）。
- レプリカごとに 1 本のジョブをローカルで実行するか、PBS・TORQUE・Slurm・UGE へ投入できます（[HPC への投入](docs/hpc.ja.md)）。
- 原子マスク・解析区間・化学種固有の基準を明示した `analysis.yaml` から、トラジェクトリ解析・スナップショット抽出・HTML/Markdown 報告書の作成を行います（[トラジェクトリ解析と報告書](docs/analysis.ja.md)）。
- 同梱の skill と MCP サーバにより、AI エージェントからワークフローを実行できます（[agent skill と MCP](docs/agents.ja.md)）。

ドキュメント全ページの一覧は [docs/index.ja.md](docs/index.ja.md) にあります。

## CLI サブコマンド

| サブコマンド | 役割 |
|---|---|
| `init NAME` | 雛形 `NAME/system.yaml` を作成（`--with-cofactor` で補因子欄を付与） |
| `run` | 全ステージ、または `--from` と `--to` で指定した範囲を実行。再実行で再開 |
| `prepare`、`minimize`、`equilibrate`、`rest_pr`、`pre_pr`、`production`、`mmpbsa` | 1 ステージのみ実行（`prepare` より後のステージでは先行ステージの完了出力が必要） |
| `status` | レプリカごとに完了・スキップしたステージを表示 |
| `gate` | 完了した平衡化を受け入れ基準で検査 |
| `membrane` | 保存フレームごとの断面積・厚さ・上下リン脂質数・中央部の水分子数を `repNN/membrane.tsv` へ出力 |
| `submit` | レプリカごとのジョブスクリプトを作成して投入（`--dry-run` は作成のみ） |
| `analyze`、`sample`、`report` | トラジェクトリ解析、元フレームのスナップショット抽出、報告書作成 |
| `help` | トップレベルのヘルプを表示（`mdflow --version` でバージョンを表示） |

MD 系サブコマンドは `-c system.yaml`（出力先を変える場合は `-w/--workdir`）を取ります。`analyze` は `-a analysis.yaml -o DIR` を取り、`sample` と `report` はそのディレクトリを `-a` で読み込みます。詳細オプションは `mdflow SUBCOMMAND --help` で確認できます。

## agent skill

`skills/` には `mdflow` skill と、非標準リガンド・補因子・修飾残基を扱う `mdflow-parameters` を同梱しています。両方を Claude Code（`~/.claude/skills/`）や Codex（`~/.agents/skills/`）へコピーするか、Claude Code・Codex・Antigravity の同梱プラグインマニフェストから読み込みます。構造予測とドッキングは別 skill の `pairzyme` が担当します。MCP サーバと各ファイルの一覧は [agent skill と MCP](docs/agents.ja.md) を参照してください。

## ライセンス

MIT ライセンス（`LICENSE` を参照）の下で配布しています。AMBER 本体には AMBER consortium による別のライセンスが適用されます。本パッケージは利用者が正規に利用できる AMBER 実行ファイルを呼び出すのみです。

## 引用

このパイプラインで得た結果を公表する場合は、少なくとも以下を引用してください。

- Miller III, B. R.; McGee, T. D.; Swails, J. M.; Homeyer, N.; Gohlke, H.;
  Roitberg, A. E. *J. Chem. Theory Comput.* **2012**, *8*, 3314–3321.
  doi: 10.1021/ct300418h
- AMBER Reference Manual: <https://ambermd.org/Manuals.php>
