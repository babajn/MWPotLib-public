# モデル一覧

MWPotLib の銀河モデルと、組み合わせて使えるバー・渦状腕を掲載しています。[ビルドと計算例](../README.md)・[文献索引](../reference/index.tsv)

## 利用できる銀河モデル

計算例では `ModelID` を数値で指定します。C プログラムでは列挙定数でモデルを選び、評価の前に `InitializeMilkyWayPotential(model)` を呼び出します。ID 12 と 21 は表の下に示す専用の関数で初期化します。[公開ヘッダー](../src/MilkyWayPotential.h)

| ModelID | C の列挙定数 | モデルと主な構成 | 参考文献 |
|---:|---|---|---|
| 0 | `MWModelFlynn1996` | Flynn et al. (1996) — 3 項の Miyamoto–Nagai 円盤、Plummer バルジと中心成分、対数ハロー | [Flynn et al. (1996)](https://scixplorer.org/abs/1996MNRAS.281.1027F/abstract) |
| 1 | `MWModelPouliasis2017ModelI` | Pouliasis et al. (2017) Model I — 薄円盤・厚円盤、Plummer バルジ、ハロー | [Pouliasis et al. (2017)](https://scixplorer.org/abs/2017A%26A...598A..66P/abstract) |
| 2 | `MWModelPouliasis2017ModelII` | Pouliasis et al. (2017) Model II — 薄円盤・厚円盤、ハロー | [Pouliasis et al. (2017)](https://scixplorer.org/abs/2017A%26A...598A..66P/abstract) |
| 3 | `MWModelIrrgang2013ModelIII` | Irrgang et al. (2013) Model III — 円盤、Plummer バルジ、NFW ハロー | [Irrgang et al. (2013)](https://scixplorer.org/abs/2013A%26A...549A.137I/abstract) |
| 4 | `MWModelBovy2015` | Bovy (2015) の galpy `MWPotential2014` — Miyamoto–Nagai 円盤、打ち切り付きべき乗則バルジ、NFW ハロー | [Bovy (2015)](https://scixplorer.org/abs/2015ApJS..216...29B/abstract) |
| 5 | `MWModelWatkins2018` | Watkins et al. (2019、プレプリント初版は 2018 年) — 円盤、Hernquist バルジと核、NFW ハロー | [Watkins et al. (2019)](https://scixplorer.org/abs/2019ApJ...873..118W/abstract) |
| 6 | `MWModelDierickxLoeb2017` | Dierickx & Loeb (2017) — 球対称近似の指数円盤、Hernquist バルジとハロー | [Dierickx & Loeb (2017)](https://scixplorer.org/abs/2017ApJ...836...92D/abstract) |
| 7 | `MWModelBaba2018` | Baba2018 — 固定の薄円盤・厚円盤、Hernquist バルジ、NFW ハロー | [Smith et al. (2015)](https://scixplorer.org/abs/2015MNRAS.448.2934S/abstract)・[Bland-Hawthorn & Gerhard (2016)](https://scixplorer.org/abs/2016ARA%26A..54..529B/abstract)・[Watkins et al. (2019)](https://scixplorer.org/abs/2019ApJ...873..118W/abstract) |
| 8 | `MWModelBaba2018LiveDisk` | Baba2018 — 薄円盤を粒子で表す場合の固定成分（厚円盤、バルジ、ハロー） | [Smith et al. (2015)](https://scixplorer.org/abs/2015MNRAS.448.2934S/abstract)・[Watkins et al. (2019)](https://scixplorer.org/abs/2019ApJ...873..118W/abstract) |
| 9 | `MWModelBaba2018PureDisk` | Baba2018 — 固定の薄円盤、バルジ、ハロー | [Smith et al. (2015)](https://scixplorer.org/abs/2015MNRAS.448.2934S/abstract)・[Watkins et al. (2019)](https://scixplorer.org/abs/2019ApJ...873..118W/abstract) |
| 10 | `MWModelBaba2018LiveThinThickDisks` | Baba2018 — 薄円盤・厚円盤を粒子で表す場合の固定成分（バルジ、ハロー） | [Watkins et al. (2019)](https://scixplorer.org/abs/2019ApJ...873..118W/abstract) |
| 11 | `MWModelBaba2018LiveThinThickDisksBulge` | Baba2018 — 薄円盤・厚円盤とバルジを粒子で表す場合の固定成分（ハロー） | [Watkins et al. (2019)](https://scixplorer.org/abs/2019ApJ...873..118W/abstract) |
| 12 | `MWModelBaba2018UserInput` | Baba2018 — 円盤、バルジ、ハローのパラメータを利用者が指定 | [Smith et al. (2015)](https://scixplorer.org/abs/2015MNRAS.448.2934S/abstract)・[Bigiel & Blitz (2012)](https://scixplorer.org/abs/2012ApJ...756..183B/abstract) |
| 13 | `MWModelBarros2016` | Barros et al. (2016) — 薄円盤・厚円盤と H I・H₂ ガス円盤、Hernquist バルジ、対数ハロー | [Barros et al. (2016)](https://scixplorer.org/abs/2016A%26A...593A.108B/abstract) |
| 14 | `MWModelWang2012` | Wang et al. (2012) — Miyamoto–Nagai 円盤、対数ハロー、Dwek 型のバー | [Wang et al. (2012)](https://scixplorer.org/abs/2012MNRAS.427.1429W/abstract)・[Barros et al. (2016)](https://scixplorer.org/abs/2016A%26A...593A.108B/abstract) |
| 15 | `MWModelJilkova2012` | Jílková et al. (2012) — 3 項の Miyamoto–Nagai 円盤、Plummer バルジと中心成分、対数ハロー | [Jílková et al. (2012)](https://scixplorer.org/abs/2012A%26A...541A..64J/abstract) |
| 16 | `MWModelJohnston1995` | Johnston et al. (1995) — Miyamoto–Nagai 円盤、Hernquist バルジ、対数ハロー | [Johnston et al. (1995)](https://scixplorer.org/abs/1995ApJ...451..598J/abstract)・[Law et al. (2005)](https://scixplorer.org/abs/2005ApJ...619..807L/abstract) |
| 17 | `MWModelBatsleer1994` | Batsleer & Dejonghe (1994) — 円盤とハローからなる 2 成分 Stäckel ポテンシャル | [Batsleer & Dejonghe (1994)](https://scixplorer.org/abs/1994A%26A...287...43B/abstract) |
| 18 | `MWModelFamaey2003` | Famaey & Dejonghe (2003) — 薄円盤・厚円盤とハローからなる 3 成分 Stäckel ポテンシャル | [Famaey & Dejonghe (2003)](https://scixplorer.org/abs/2003MNRAS.340..752F/abstract) |
| 19 | `MWModelAthanassoula1992` | Athanassoula (1992) — 厚さゼロの Kuzmin–Toomre 円盤、修正 Hubble バルジ | [Athanassoula (1992)](https://scixplorer.org/abs/1992MNRAS.259..328A/abstract)・[Maciejewski & Sparke (2000)](https://scixplorer.org/abs/2000MNRAS.313..745M/abstract) |
| 20 | `MWModelMaciejewski2000ModelII` | Maciejewski & Sparke (2000) Model II の軸対称成分 — 有限の厚さを持つ Kuzmin–Toomre 円盤、修正 Hubble バルジ | [Maciejewski & Sparke (2000)](https://scixplorer.org/abs/2000MNRAS.313..745M/abstract) |
| 21 | `MWModelBinneyLogarithmic` | Binney & Tremaine の軸対称対数ポテンシャル | [Binney & Tremaine (2008)](https://scixplorer.org/abs/2008gady.book.....B/abstract) |
| 23 | `MWModelIrrgang2013ModelI` | Irrgang et al. (2013) Model I — 円盤、Plummer バルジ、Allen & Martos 型ハロー | [Irrgang et al. (2013)](https://scixplorer.org/abs/2013A%26A...549A.137I/abstract) |
| 24 | `MWModelIrrgang2013ModelII` | Irrgang et al. (2013) Model II — 円盤、Plummer バルジ、Wilkinson & Evans 型ハロー | [Irrgang et al. (2013)](https://scixplorer.org/abs/2013A%26A...549A.137I/abstract) |

Baba2018 系の参考文献欄には、各構成成分の実装が参照する文献を示します。

ID 22 はモデルの列挙に使う `NumberOfMWModel` です。各モデルのパラメータは実装ファイルで確認できます。[モデルの実装](../src/models/)

- **ID 12** は `StructBaba2018` にパラメータを設定し、`InitializeMilkyWayPotentialBaba2018UserInput(params)` を呼び出します。質量は太陽質量、長さは kpc で指定します。
- **ID 21** は `InitializeMilkyWayPotentialBinneyLogarithmic(V0, Rc, qz)` で初期化します。`V0` は km/s、`Rc` は kpc で指定します。`qz` は等ポテンシャル面の軸比（無次元）です。密度の評価関数は 0 を返します。

## バーと渦状腕

バーと渦状腕を初期化すると、銀河モデルと組み合わせて加速度とポテンシャルを評価できます。`GravitationalForcePotentialTotalBarSpiral()` はライブラリの単位を使います。`MWPotEvaluateCartesianInUnits()` には入出力の単位を指定できます。Monari バーと Cox–Gómez 渦状腕を組み合わせた軌道積分例は、初期化と積分にライブラリの単位を使っています。[軌道積分例](../examples/bar_spiral_orbit.c)

### 単位を指定して初期化する

単位指定を引数に取らない初期化関数では、長さは kpc、速度は km/s、時間は kpc/(km/s)、質量は太陽質量で指定します。`InUnits` が付く初期化関数には `MWPotUnits` を渡します。[ライブラリの単位](../README.md#ライブラリの単位)

バーは `StructDehnen2000` の `BarModelID` を設定し、`InitializeBarPotentialInUnits()` に渡します。Dwek–Wang バーには `InitializeBarPotentialDwekWangInUnits()` と `StructWang2012` を使います。Cox–Gómez と余弦型の渦状腕には `InitializeSpiralPotentialCoxGomez2002InUnits()`、Junqueira–Lépine には `InitializeSpiralPotentialJunqueira2013InUnits()` を使います。いずれも戻り値 0 が成功を示します。

| 初期化パラメータ | `MWPotUnitsGalactic()` での入力単位 |
|---|---|
| 長さ、速度、質量 | kpc、km/s、太陽質量 |
| 時刻・時間のパラメータ `t0`, `t1`, `te`, `tdown`, `t_lf` など | Myr |
| ピッチ角、方位角 | rad |
| パターン速度 `Ws`, `Wb`, `Wbf` | (km/s)/kpc |
| 体積密度 `rho0` | 太陽質量/kpc³ |
| バーのポテンシャル係数 `Ab`, `A4` | (km/s)²。Sormani の `Ab` は無次元 |
| McGough の `sigma2` | kpc² |
| Junqueira の強度 `zeta0` | (km/s)²/kpc |

独自の単位設定では、時刻や時間幅には設定した時間単位を使います。パターン速度は速度単位/長さ単位、Junqueira の `zeta0` は速度単位の二乗/長さ単位で指定します。

### バーモデル

`StructDehnen2000` の `BarModelID` に列挙定数を設定し、`BarIndex` とともに表の関数に渡します。Dwek バーの初期化には `StructWang2012` を使います。評価に渡すバー ID 配列の未使用要素には `NoBarModel`（ID 0）を指定します。[バーの API](../src/BarPotential.h)

| BarModelID | C の列挙定数 | 初期化関数（ライブラリの単位） | 特徴・制約 | 参考文献 |
|---:|---|---|---|---|
| 1 | `DehnenBarModel` | `InitializeBarPotentialDehnen` | 銀河面内の四重極バー | [Dehnen (2000)](https://scixplorer.org/abs/2000AJ....119..800D/abstract) |
| 2 | `LongMuraliBarModel` | `InitializeBarPotentialLongMurali` | Long–Murali の 3 次元解析的バー | [Long & Murali (1992)](https://scixplorer.org/abs/1992ApJ...397...44L/abstract) |
| 3 | `MonariBarModel` | `InitializeBarPotentialMonari2016` | 3 次元の四重極バー | [Monari et al. (2016)](https://scixplorer.org/abs/2016MNRAS.461.3835M/abstract) |
| 4 | `HuntBovyBarModel` | `InitializeBarPotentialHuntBovy2018` | 銀河面内で方位角高調波 `m = 2, 4` を持つバー | [Hunt & Bovy (2018)](https://scixplorer.org/abs/2018MNRAS.477.3945H/abstract) |
| 5 | `FerrersBarModel` | `InitializeBarPotentialFerrers` | Ferrers 楕円体（密度指数 `n = 2`） | [Pfenniger (1984)](https://scixplorer.org/abs/1984A%26A...134..373P/abstract) |
| 6 | `SormaniBarModel` | `InitializeBarPotentialSormani2015` | 3 次元の四重極バー | [Sormani et al. (2015)](https://scixplorer.org/abs/2015MNRAS.454.1818S/abstract)・[Binney (2018)](https://scixplorer.org/abs/2018MNRAS.474.2706B/abstract) |
| 7 | `DwekBarModel` | `InitializeBarPotentialDwekWang` | Dwek 型の密度分布。Wang2012 の初期化時に `BarIndex = 0` に設定 | [Dwek et al. (1995)](https://scixplorer.org/abs/1995ApJ...445..716D/abstract)・[Wang et al. (2012)](https://scixplorer.org/abs/2012MNRAS.427.1429W/abstract) |
| 8 | `McGoughBarModel` | `InitializeBarPotentialMcGough` | 長軸方向にほぼ指数型の密度分布を持つバー | [McGough et al. (2020)](https://scixplorer.org/abs/2020MNRAS.493.2676M/abstract) |
| 9 | `WilliamsBarModel` | `InitializeBarPotentialWilliamsEvans` | 長軸方向に平坦な密度分布を持つバー | [Williams & Evans (2017)](https://scixplorer.org/abs/2017MNRAS.469.4414W/abstract) |
| 10 | `LogarithmicBarModel` | `InitializeBarPotentialBinneyLogarithmic` | 三軸対数ポテンシャル | [Binney & Tremaine (2008)](https://scixplorer.org/abs/2008gady.book.....B/abstract) |
| 11 | `WeggGerhardBarModel` | `InitializeBarPotentialWeggGerhard` | 指数型の密度分布から多重極展開で評価。スロット 0 を使い、再初期化前に `ResetMultipoleExpansion()` を呼ぶ | [Ridley et al. (2017)](https://scixplorer.org/abs/2017MNRAS.469.2251R/abstract) |

`DensityBar()` は Dehnen、Long–Murali、Monari、Hunt–Bovy、対数バーで `0` を返します。Wang2012 を銀河モデルに選んだ場合、合計の評価では内蔵の Dwek バーと指定した渦状腕が使われます。

Dwek–Wang バーは標準形状でも、総質量で規格化した密度から Hernquist–Ostriker 展開の20項を射影して係数を求めます。標準形状で表1の係数を用いた場合、原点ポテンシャルの絶対値はこの射影より約3.85%大きくなります。[Wang et al. (2012), §2.3・表1](https://scixplorer.org/abs/2012MNRAS.427.1429W/abstract)

基底のスケール `rs` は `0.5 L ≤ rs ≤ 1.5 L` の範囲で指定します。`L = max(x0, y0, z0, z0/sqrt(q2))` はバーと中心核の密度スケールの最大値です。標準形状での範囲は 0.745–2.235 kpc で、既定値は 1 kpc です。範囲外の値は初期化時に拒否されます。`InUnits` 付きの関数では、`rs` と各軸の長さを同じ単位で指定します。

この範囲は、標準形状と軸比や中心核の広がりを変えた4形状について、密度を直接積分した重力場と比較して設定しました。中心から `L`–`3 L` の比較点で、直接積分に対する最大相対差はポテンシャルで約16%、加速度ベクトルで約38%でした。中心部では20項での打ち切り誤差が大きく、標準形状の既定値では原点ポテンシャルの絶対値が直接積分より約49%小さくなります。

### 渦状腕モデル

初期化関数には `SpiralIndex` とパラメータ構造体を渡します。Cox–Gómez と余弦型は `StructCoxGomes2002` の `SpiralModelID` で選びます。未使用の要素には `NoSpiralModel`（ID 0）を指定します。[渦状腕の API](../src/SpiralPotential.h)

| SpiralModelID | C の列挙定数 | 初期化関数（ライブラリの単位） | 特徴 | 参考文献 |
|---:|---|---|---|---|
| 1 | `CoxGomezSpiral` | `InitializeSpiralPotentialCoxGomez2002` | 方位角方向の 3 高調波を使う Cox–Gómez モデル | [Cox & Gómez (2002)](https://scixplorer.org/abs/2002ApJS..142..261C/abstract) |
| 2 | `CosineSpiral` | `InitializeSpiralPotentialCoxGomez2002` | 第 1 高調波だけを使う余弦型 | [Cox & Gómez (2002)](https://scixplorer.org/abs/2002ApJS..142..261C/abstract) |
| 3 | `JunqueiraSpiral` | `InitializeSpiralPotentialJunqueira2013` | ガウス状の溝を持つ剛体回転の対数渦状腕 | [Junqueira et al. (2013)](https://scixplorer.org/abs/2013A%26A...550A..91J/abstract) |

`SpiralStrengthParameter()` による強度の評価は `CoxGomezSpiral` に対応します。

### Junqueira–Lépine の渦状腕

この例では `MWPotUnitsGalactic()` を使います。原論文の表1のパラメータを使い、時計回りのパターン速度を −23 (km/s)/kpc として渡します。基準半径 8 kpc での腕の方位は、基準時刻 0 Myr に 0 rad とします。[Junqueira et al. (2013) の式 (6) と表1](https://scixplorer.org/abs/2013A%26A...550A..91J/abstract)

```c
#include <math.h>
#include <stdio.h>
#include "MilkyWayPotentialLibrary.h"

int main(void)
{
    const int model = MWModelBovy2015;
    InitializeMilkyWayPotential(model);
    const MWPotUnits units = MWPotUnitsGalactic();
    const double pitch_rad = 14.0 * acos(-1.0) / 180.0;
    const StructJunqueira2013 spiral = {
        .m = 2, .p = pitch_rad, .Ws = -23.,
        .Rs = 2.5, .R0 = 8., .phi0 = 0.,
        .sigma = 4.7, .zeta0 = 600.,
        .t1 = -1., .te = 0.
    };
    if (InitializeSpiralPotentialJunqueira2013InUnits(&units, 0, spiral) != 0) {
        fputs("Spiral initialization failed\n", stderr);
        return 1;
    }

    const int spiral_count = GetNumberOfSpirals();
    int spiral_ids[spiral_count];
    for (int i = 0; i < spiral_count; ++i)
        spiral_ids[i] = NoSpiralModel;
    spiral_ids[0] = JunqueiraSpiral;

    const double position[3] = {8., 0., 0.1};
    double acceleration[3], potential;
    if (MWPotEvaluateCartesianInUnits(&units, model, spiral_ids, NULL,
                                      0., position, acceleration, &potential) != 0) {
        fputs("Field evaluation failed\n", stderr);
        return 1;
    }
    printf("a_x = %g (km/s)/Myr, Phi = %g (km/s)^2\n", acceleration[0], potential);
    return 0;
}
```

`.t1 < 0` では初めから全振幅で回転します。成長を指定する場合は、`.t0` とそれより後の `.t1` をこの例では Myr で設定します。

鉛直減衰が `exp(-|kz|)` のため、中心面を横切ると鉛直加速度が跳びます。`z = 0` での鉛直加速度は、上下の極限の平均である 0 です。`DensitySpiral()` は摂動密度の体積成分を太陽質量/kpc³ で返します。`SurfaceDensityJunqueiraSpiral()` は鉛直加速度の跳びから求めた薄層の面密度を太陽質量/kpc² で返します。回転軸 `R = 0` ではこの摂動の評価値を 0 とします。
