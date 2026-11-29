# ASURA から MWPotLib を使う

MWPotLib で評価した銀河の外部重力を、ASURA の粒子の加速度と単位質量あたりのポテンシャルに加えます。ASURA が時刻と粒子の積分を管理し、MWPotLib には各粒子の評価時刻と直交座標を渡します。

## 対応する ASURA とビルド設定

次の手順は、`MWPOTLIB_DIR` を受け取る Makefile と、`ASURA_USE_MWPOTLIB` で MWPotLib による外部重力の評価を有効にする実装を備えた ASURA を対象とします。対応する ASURA と設定ファイルの入手方法は、利用している ASURA の配布元の案内を参照してください。

先に ASURA と同じ MPI 実装および GSL を使って MWPotLib をビルドし、`make check` を実行します。`MWPOTLIB_DIR` には MWPotLib のリポジトリルートを指定します。ASURA はその下の `src/` の公開ヘッダーと `libMWPot.a` を使います。`GSL_DIR` は、MWPotLib のビルドに使った GSL のインストール先です。[MWPotLib のビルド](../README.md#ビルドとテスト)

`ASURA_MAKEFLAGS` には、物理座標を使う非宇宙論の設定ファイルを指定します。そのファイルで `GRAVITY_RUN` を有効にし、MWPotLib の外部重力に対応するタスクを選びます。

```sh
make -C /path/to/ASURA/src \
    ASURA_MAKEFLAGS=/path/to/mwpotlib.makeflags \
    MWPOTLIB_DIR=/path/to/MWPotLib-public \
    GSL_DIR=/path/to/gsl
```

汎用接続の既定モデルは Bovy2015（MWPotential2014）です。`InitializeMilkyWayPotential()` に対応する別のモデルは、`MWPOTLIB_MODEL=MWModelBatsleer1994` のように `make` に指定します。[銀河モデル一覧](models.md)

バー・渦状腕タスクには、現行の MWPotLib に接続した `TASK_MWPOTENTIAL_BAR_SPIRAL` の実装が必要です。この構成では、実行時に作業ディレクトリの `InputBarSpiralParameters.dat` から銀河・バー・渦状腕の設定を読み込みます。入力形式と初期条件は、対応する ASURA の接続ガイドを参照してください。

ライブ粒子と外部重力を併用する場合は、各銀河成分の重力をどちらで表すかを決めてモデルを選びます。

## ASURA 側の組み込み箇所

以下のパスは ASURA リポジトリのルートからの相対パスです。接続済みの版では、ビルド設定と実行用の入力ファイルを用意すれば使えます。手元の ASURA に移植する場合は、表の箇所に処理を入れます。

| 追加する処理 | ASURA 側のファイルと関数 |
| --- | --- |
| ライブラリの選択 | `src/machines/Makefile.xc` で、`MWPOTLIB_DIR` が指定されたときに `$(MWPOTLIB_DIR)/src` のヘッダーと `$(MWPOTLIB_DIR)/libMWPot.a` を選び、`ASURA_USE_MWPOTLIB` を定義します。`src/Makefile` のソース一覧には選択したタスクの接続用ファイルを入れます。 |
| 銀河モデル・バー・渦状腕の初期化 | バー・渦状腕タスクでは `src/ExternalMilkyWayPotentialsMWPotLib.c` の `InitializeMilkyWayBarSpiralPotential()` が設定を読み、各 MPI ランクでモデルと摂動を初期化します。汎用接続で組み込みモデルだけを使う場合は、`src/ForceFromExternalPotentials.c` の初回評価時にモデルを初期化します。 |
| 新規計算での初期化の呼び出し | `src/ExternalMilkyWayPotentialsSgr.c` の `SetUpInitialConditionsMilkyWayBarSpiralPotential()` で、ASURA のコード単位が決まった後、初期粒子の速度を決めるための重力評価の前に呼びます。 |
| 再開計算での初期化の呼び出し | `src/main.c` の `main_MWPotentialBarSpiral()` で、チェックポイントの読み込み後、`RestartRun()` の前に呼びます。再開時はチェックポイント作成時と同じ外部重力の設定を使います。 |
| 粒子ごとの加速度・ポテンシャルの更新 | `src/ForceFromExternalPotentials.c` の `ForceFromExternalPotentialsAtTime()` に入れ、`src/ForceFromExternalPotentials.h` に宣言を置きます。各ランクのアクティブ粒子の予測位置 `PosP` を使い、加速度 `Acc` の3成分とポテンシャル `Pot` を更新します。 |
| 力を評価する時刻の受け渡し | `src/Run.c` の時間発展ループでは、`BuildPredictors()` の後に `ForceFromExternalPotentialsAtTime(Pall.EraStart + Pall.EraLocal)` を呼びます。引数は `PosP` に対応する ASURA のコード時刻です。初期重力の評価では `ForceFromExternalPotentials()` が `Pall.TCurrent` を渡します。 |

バー・渦状腕タスクの新規計算と再開計算では、`InitializeMilkyWayBarSpiralPotential("./", Pall.TEnd * Pall.UnitTime)` を呼びます。第2引数には、シミュレーションの終了時刻を秒単位で渡します。

下の `add_mwpot_gravity()` を使う場合は、`src/ForceFromExternalPotentials.c` のファイル内関数として置き、外部重力の粒子ループから呼びます。自己重力を使う場合はツリー重力の計算後に加算し、外部重力だけの場合は各評価の前に加算先をゼロにします。回転速度に応じてバー長を変える設定では、粒子ループの前に `PrepareMWPotLibBarSpiral(time * units.time_myr)` を呼び、評価時刻を Myr 単位で渡します。

下の `configure_rigid_spiral()` のような摂動設定を追加する場合は、銀河モデルを初期化した直後に各ランクで呼びます。バー・渦状腕タスクでは、`src/ExternalMilkyWayPotentialsMWPotLib.c` の `InitializeInputSpirals()` がこの役割を担い、設定した ID 配列を `MWPotLibBarSpiralField()` で一括評価に渡します。共通のソースをシンボリックリンクで使う `src_nsg` からもビルドする場合は、新規の接続用ソースへ対応するリンクを用意します。

## 公開 C API で接続する

1. ASURA の MPI 初期化とコード単位の確定後、使用する銀河モデルを各ランクで初期化します。通常は `InitializeMilkyWayPotential(model)` を使います。`MWModelBaba2018UserInput` を使う場合は、ASURA 側の初期化処理から `InitializeMilkyWayPotentialBaba2018UserInput(params)` を呼びます。`MWModelBinneyLogarithmic` では `InitializeMilkyWayPotentialBinneyLogarithmic(V0, Rc, qz)` を呼びます。モデルと摂動の設定は全ランクで揃えます。MPI の初期化と終了は ASURA が管理します。
2. ASURA のコード単位 1 がそれぞれ何 kpc、何 km/s、何 Myr、何 M☉ に相当するかを `MWPotUnits` に入れます。ASURA 側の単位係数を CGS で保持している場合は、次の換算を初期化時に行います。

| `MWPotUnits` のフィールド | ASURA のコード単位係数からの換算 |
| --- | --- |
| `length_kpc` | 1 コード長の cm 値 ÷ 1 kpc の cm 値 |
| `velocity_kms` | 1 コード速度の cm/s 値 ÷ 10⁵ |
| `time_myr` | 1 コード時刻単位の秒値 ÷ 1 Myr の秒値 |
| `mass_msun` | 1 コード質量の g 値 ÷ 1 M☉ の g 値 |

`MWPotEvaluateCartesianInUnits()` の出力単位は、加速度がコード速度 ÷ コード時間、ポテンシャルがコード速度の二乗です。ASURA がコード長 ÷ コード時間の二乗を加速度単位とする場合、コード速度をコード長 ÷ コード時間に合わせると、出力をそのまま加算できます。銀河中心を原点とする物理座標に対応するコード位置と、モデルの時間原点に合わせたコード時刻を使います。共動座標で保存した位置は、呼び出し側で物理位置に換算します。 [単位指定 API](../src/MWPotUnits.h)

次の例では、評価に成功したときに外部重力を粒子の既存の値へ加算します。非ゼロの戻り値は ASURA のエラー処理に渡します。`acc` と `pot` は ASURA 側の加算先です。自己重力も使う場合はその計算後に加算し、外部重力だけの場合は力を更新するたびに加算先をゼロにします。

```c
#include "MilkyWayPotentialLibrary.h"

static int add_mwpot_gravity(const MWPotUnits *units, int model,
                            int *spiral_ids, int *bar_ids,
                            double time, const double position[3],
                            double acc[3], double *pot)
{
    double external_acc[3], external_pot;
    int status = MWPotEvaluateCartesianInUnits(units, model, spiral_ids, bar_ids,
                                               time, position, external_acc, &external_pot);
    if (status != 0)
        return status;

    for (int i = 0; i < 3; ++i)
        acc[i] += external_acc[i];
    *pot += external_pot;
    return 0;
}
```

### バーや渦状腕を追加する

バーと渦状腕を追加しない場合は、両方の ID 引数に `NULL` を渡します。追加する場合は、対応する初期化 API を各ランクで呼び、`GetNumberOfBars()` または `GetNumberOfSpirals()` 個の ID を持つ配列に設定します。空きスロットには `NoBarModel` または `NoSpiralModel` を入れます。Wang2012 にはモデル自身にバーが含まれます。 [バーと渦状腕の初期化](models.md#バーと渦状腕)

次の例は、銀河モデルの初期化後に、剛体回転する Cox–Gómez 渦状腕をスロット 0 に設定します。設定値には kpc、km/s、M☉、Myr を使います。粒子を評価するときは、その粒子のコード単位を指定します。

```c
static int configure_rigid_spiral(int model, int spiral_ids[])
{
    const MWPotUnits galactic = MWPotUnitsGalactic();
    const StructCoxGomes2002 spiral = {
        .SpiralModelID = CoxGomezSpiral, .MWModelID = model, .mode = RigidSpiral,
        .m = 2, .p = 0.2617993877991494,  /* 15 degrees in radians */
        .Ws = 20., .Rs = 7., .R0 = 8., .hs = 0.3, .rho0 = 3.e7,
        .t0 = 0., .t1 = 200., .te = 1000.
    };
    int status = InitializeSpiralPotentialCoxGomez2002InUnits(&galactic, 0, spiral);
    if (status != 0)
        return status;

    for (int i = 0; i < GetNumberOfSpirals(); ++i)
        spiral_ids[i] = NoSpiralModel;
    spiral_ids[0] = CoxGomezSpiral;
    return 0;
}
```

`TransientSpiral` を選んだ `CoxGomezSpiral`（Cox–Gómez）と `CosineSpiral`（余弦型）は、評価中にスロットの局所ピッチ角を更新します。これらを含む粒子の重力評価は、同じ MPI ランク内で直列に行います。モデルや摂動の初期化と再設定は、粒子の評価に入る前に済ませます。

## 接続後に比較する

Bovy2015 でまず摂動を外し、銀河面上と面外の点について、ASURA が加算した加速度とポテンシャルを MWPotLib の単体評価と同じ単位で比較します。回転軸上も評価し、有限値を得られることを確認します。同じ初期条件を複数の MPI ランクで試す場合は、同じ座標と時刻に対する外部重力がランクによらず一致することを確認します。
