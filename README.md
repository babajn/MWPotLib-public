# Milky Way Potential Library (MWPotLib)

銀河の重力ポテンシャル、加速度、密度の評価と軌道積分を行う C ライブラリです。銀河モデルにバーや渦状腕を組み合わせられます。Stäckel fudge による軌道作用の計算、SCF（自己無撞着場）法と多重極展開にも対応しています。

## 引用

MWPotLib を研究に利用した場合は、以下の論文を引用してください。

Baba, J., Tsujimoto, T., & Saitoh, T. R. (2024). Solar System Migration Points to a Renewed Concept: Galactic Habitable Orbits. *The Astrophysical Journal Letters*, 976(2), L29. [DOI](https://doi.org/10.3847/2041-8213/ad9260)

## 対応モデル

銀河モデル 24 種類、バー 11 種類、渦状腕 3 種類に対応しています。モデルの構成、ID、初期化方法、適用上の制約、原論文へのリンクは一覧に掲載しています。[モデル一覧](docs/models.md)

## ビルドとテスト

C99 コンパイラ、MPI のコンパイララッパー `mpicc`、GNU Make、GSL が必要です。リポジトリのルートで実行してください。

```sh
make -j
make check
```

`make` は静的ライブラリ `libMWPot.a` を生成します。`make check` は軌道積分、作用計算、バーと渦状腕などの回帰テストを実行します。回帰テストは `mpirun` なしで実行できます。

GSL のビルドフラグは `pkg-config` または `$HOME/lib/gsl/bin/gsl-config` から取得します。環境に合わせて `CC`、`GSL_CONFIG`、`GSL_CFLAGS`、`GSL_LIBS` を指定できます。GSL の共有ライブラリが標準の検索パス外にある場合は、実行時のライブラリ検索パスも設定してください。

## ライブラリの単位

単位設定を引数に取らない API は、次の単位で入出力します。

| 量 | 単位 |
|---|---|
| 位置、長さ | kpc |
| 速度 | km/s |
| 時刻、時間刻み | kpc/(km/s)（約 977.814 Myr） |
| 質量 | 太陽質量 |
| ポテンシャル、単位質量あたりのエネルギー | (km/s)² |
| 加速度 | (km/s)²/kpc |
| パターン速度 | (km/s)/kpc |
| 体積密度 | 太陽質量/kpc³ |
| 面密度 | 太陽質量/kpc² |
| 単位質量あたりの角運動量、作用 | kpc·km/s |
| 角度 | rad |

この単位系での重力定数は約 4.30092×10⁻⁶ kpc (km/s)²/太陽質量です。軌道積分のコールバックで受け渡す時刻、位置、加速度、ポテンシャルにも表の単位を使います。

`InUnits` が付く API では入出力の単位を指定できます。`MWPotUnitsGalactic()` は kpc、km/s、Myr、太陽質量を使います。この設定での加速度の出力単位は (km/s)/Myr です。`MWPotUnitsNative()` は表の単位を選びます。`MWPotUnits` を使うと長さ・速度・時間・質量の単位を個別に指定できます。[単位指定 API](src/MWPotUnits.h)

## ASURA との接続

ASURA の外部重力として使う場合のビルド設定、コード単位の換算、粒子への加算方法をガイドにまとめています。[ASURA 接続ガイド](docs/asura.md)

## C プログラムで軌道を積分する

次の例は `MWPotential2014` で星の軌道を 0.02 Myr 刻みで 20 Myr 積分します。公開ヘッダーは `MilkyWayPotentialLibrary.h` です。[公開ヘッダー](src/MilkyWayPotentialLibrary.h)

```c
#include <stdio.h>
#include "MilkyWayPotentialLibrary.h"

int main(void)
{
    const int model = MWModelBovy2015;
    InitializeMilkyWayPotential(model);
    const MWPotUnits units = MWPotUnitsGalactic();
    MWPotOrbitState orbit = {
        .t = 0., .position = {8., 0., 0.3}, .velocity = {30., 220., 20.}
    };
    if (MWPotIntegrateOrbitInUnits(&units, model, NULL, NULL,
                                  0.02, 1000, &orbit) != 0) {
        fputs("Orbit integration failed\n", stderr);
        return 1;
    }
    printf("t = %.2f Myr, x = %.6f kpc\n", orbit.t, orbit.position[0]);
    return 0;
}
```

`orbit_demo.c` として保存し、`make` でライブラリをビルドしたディレクトリで実行します。

```sh
mpicc -std=c99 -Isrc $(gsl-config --cflags) orbit_demo.c libMWPot.a \
    $(gsl-config --libs) -lm -o orbit_demo
./orbit_demo
```

積分に成功すると、`orbit` に最終時刻、位置、速度、加速度、ポテンシャルが入ります。渦状腕とバーを加える場合は、各モデルを初期化し、例で `NULL` としている引数に対応する ID 配列を渡します。[バーと渦状腕の初期化](docs/models.md#バーと渦状腕)

## 計算例

```sh
make run-examples
```

既定の引数で全例を実行し、`examples/output/` に結果を書き出します。実行ファイルのビルドには `make examples` を使います。

| プログラム | 内容 |
|---|---|
| [`rotation_curve`](examples/rotation_curve.c) | 回転曲線と、バルジ・円盤・ハローの内訳 |
| [`orbit`](examples/orbit.c) | 円盤星の軌道を 2 Gyr 積分し、エネルギーと角運動量の保存を確認 |
| [`actions`](examples/actions.c) | 軌道に沿って Stäckel fudge で作用 (J_R, J_φ, J_z) を計算 |
| [`bar_spiral_orbit`](examples/bar_spiral_orbit.c) | 回転バーと渦状腕を含むポテンシャルで軌道を積分 |
| [`scf`](examples/scf.c) | Hernquist 球と Kuzmin 円盤で SCF による計算結果を解析解と比較 |
| [`benchmark`](examples/benchmark.c) | 銀河モデル、バー、渦状腕の評価速度を比較（`make benchmark` で実行） |

軌道の出力時刻は Myr、位置は kpc、速度は km/s、作用は kpc·km/s です。出力は空白区切りで、列名と単位は冒頭のコメント行にあります。

`make run-examples` の実行後に `jupyter lab examples/scf.ipynb` でノートブックを開くと、`scf` の結果を解析解と比較できます。ノートブックの実行には NumPy と Matplotlib が必要です。[SCF ノートブック](examples/scf.ipynb)

`make benchmark` は、銀河モデルの評価時間と、バー・渦状腕をそれぞれ単体で評価した時間を `examples/output/benchmark.dat` に書き出します。パラメータを利用者が指定する `MWModelBaba2018UserInput` は計測対象から外しています。実行には 30 秒ほどかかるため、`make run-examples` には含めていません。結果は `jupyter lab examples/benchmark.ipynb` で図と表にできます。時間は計算機とコンパイルの最適化に依存します。[速度比較ノートブック](examples/benchmark.ipynb)

## 参考文献

銀河モデル、バー、渦状腕、計算手法の文献と参照先を索引にまとめています。[文献索引](reference/index.tsv)

## ライセンス

MWPotLib 本体、同梱の計算例と回帰テストのうち、MWPotLib が独自に作成したコードは、GNU General Public License バージョン 3 またはそれ以降（`GPL-3.0-or-later`）で配布します。[ライセンス全文](LICENSE)

Ferrers バーの計算に使う `lambda.c` は Naoki Nakatsuno（2019 年）によるコードで、配布許諾を得て収録しています。[著作権表示](src/lambda.c)

Stäckel fudge の TACT 由来部分には GNU GPL バージョン 3 またはそれ以降が適用されます。同じファイルにある GSL の根探索サンプルを改変した部分は、本配布では GNU GPL バージョン 3 の条件で配布します。[該当ソースと出典](src/ActionAngleStackelFudge.c)

外部依存の GNU Scientific Library（GSL）は GNU GPL で配布されています。[GSL のライセンス](https://www.gnu.org/software/gsl/#license)
