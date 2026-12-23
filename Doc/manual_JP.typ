//文章フォーマット設定
#set text(font: ("Times New Roman", "Liberation Serif"), size: 11pt)
#show regex("[　-龥＀-￯]"): set text(font: ("Yu Gothic", "Noto Sans CJK JP"), lang: "ja")
#set page(paper: "a4", margin: (x: 2cm, y: 2cm))
#set math.equation(numbering: numbering.with("(1)"), supplement: "式")
#set heading(numbering: "1.")
//外部パッケージ
#import "@preview/physica:0.9.3": *

// 読み飛ばしてよい補足（実装・精度検証・細かな注意）
#let detail(body) = block(fill: luma(246), stroke: (left: 2pt + luma(170)), inset: 8pt, width: 100%)[
  #text(size: 9.5pt)[#text(weight: "bold")[詳細] #h(0.4em) #body]
]
// 重要な注意
#let caution(body) = block(fill: luma(235), inset: 8pt, radius: 4pt, width: 100%)[#body]

#align(center)[
  #text(size: 18pt, weight: "bold")[pyrpa マニュアル]
  #v(0.5em)
  #text(size: 11pt)[2026年]
]

#v(1em)

#outline(title: "目次", depth: 2, indent: auto)

#pagebreak()

= pyrpa について

pyrpa は, タイトバインディング模型（Wannier90 や ecalj などの出力）を入力として, バンド構造から輸送係数, 磁気揺らぎ, 超伝導までを計算・可視化できる Python + Fortran のプログラムです。主に第一原理計算の結果をさらに詳しく解析（ポスト処理）する用途を想定しています。

主な機能は次の通りです。

- *電子構造*: バンド図, 状態密度（DOS）, フェルミ面（2D / 3D）, スペクトル関数 $A(bold(k), omega)$, 有効質量・サイクロトロン質量・dHvA 振動数, バンドフィリング
- *輸送・光学*: ボルツマン理論や久保公式による伝導係数（電気伝導率, 熱伝導率, ゼーベック係数など）, 弱磁場ホール係数（バンドごとの内訳つき）, 反射率と物質の色
- *揺らぎと超伝導*: RPA によるスピン・電荷・ペアリング感受率, FLEX 自己エネルギー, 線形・非線形 Eliashberg 方程式, 対称性を仮定しない Eliashberg（Zeeman 場, FFLO）, 超伝導状態の動的スピン感受率と NMR
- *準古典理論*: Eilenberger / Riccati ソルバによる $T_c$, 磁場侵入長, 表面 Andreev 束縛状態, 渦・渦格子
- *その他*: 不純物・CPA, 非直交 MLO 基底（ecalj）, IR 基底の周波数格子, AiiDA による来歴（計算履歴）付き実行

計算の設定は, すべて `main.py` の上部（ライブラリの `import` 行より上）にある変数を書き換えて行います。

== このマニュアルの読み方

初めて使う場合は, 次の順番で読むとスムーズです。

+ 「クイックスタート」で, ビルドから最初の計算までを試す
+ 「計算モード」の冒頭の一覧表から, やりたい計算に対応する `option` 番号を探す
+ その `option` の解説と, 「典型的な計算フローの例」を読む

灰色の帯がついた *詳細* の枠には, 計算の仕組みや特殊なケース向けの補足が書かれています。最初は読み飛ばしても問題ありません。すべてのパラメータの完全な一覧は「各種パラメータの詳細説明」にまとめています。

内部関数や `main.py` からは設定しないライブラリ引数, 実装の詳細, 精度の検証結果, 変更履歴については, 開発者向け資料の `Doc/internals_JP.typ` をご覧ください。

== クイックスタート

+ Fortran カーネルをビルドします（コンパイラ・数値ライブラリ・CPU の種類は自動で判定されます。詳しくは「Fortran カーネルのビルド」をご覧ください）。
  ```bash
  cd libs && make && cd ..
  ```
+ `main.py` の上部を開き, 模型・計算モード・計算条件を設定します。例えば, 同梱されている 1 軌道正方格子模型のバンド図を描く場合は次のように書きます。
  ```python
  fname, ftype, brav, sw_soc = 'inputs/square.hop', 1, 0, False
                      # 模型ファイル, 形式, 格子, SOC
  option = 0            # 計算モード: 0 = バンド図
  abc = [1., 1., 1.]    # 格子定数 [Å]
  fill = 0.45           # フィリング（SOC なしではスピンあたりの電子数）
  tempK = 200           # 温度 [K]
  ```
+ `main.py` を実行します。計算結果が画面に図として表示され, モードによっては `*.png` や `*.dat` などのファイルも出力されます。
  ```bash
  python main.py
  ```

動作確認ができたら, `option = 2`（フェルミ面）, `option = 7`（スピン感受率）, `option = 15`（線形 Eliashberg）などに書き換えて試してみてください。各モードで必要になるパラメータは, それぞれの `option` の節で説明しています。

== 用語

#table(
  columns: (auto, 1fr),
  [*用語*], [*意味*],
  [タイトバインディング模型], [電子の飛び移り（ホッピング $H(bold(R))$）で表した一電子ハミルトニアンです。Wannier90 などを使って第一原理計算から作成します。],
  [RPA], [乱雑位相近似のことです。相互作用なしの感受率 $chi_0$ に相互作用 $U$, $J$ を組み合わせて, スピンや電荷の感受率を求めます。],
  [FLEX], [揺らぎ交換近似のことです。RPA で求めた揺らぎが電子自身に与える効果（自己エネルギー $Sigma$）を, 結果が収束するまで繰り返し（自己無撞着に）求めます。],
  [Eliashberg 方程式], [揺らぎを媒介とした超伝導のギャップ方程式です。線形化した方程式の最大固有値 $lambda$ が 1 になる温度が超伝導転移温度 $T_c$ に対応します。],
  [Stoner 因子], [$chi_0 U$ の最大固有値です。この値が 1 に達すると, 磁気秩序への不安定性（RPA の発散）が起きることを意味します。],
  [松原周波数, `Nw`], [有限温度のグリーン関数で使う虚周波数 $omega_n = (2n+1) pi T$ と, その計算点数です。],
  [IR 基底], [松原周波数の計算を少数（20〜30 点程度）の代表的な点だけで効率よく行う方法です。FLEX と Eliashberg の既定値（`freq_grid='ir'`）になっています。],
  [MLO], [ecalj の muffin-tin 軌道に基づく非直交な局在基底です。軌道どうしの重なり行列 $S$ を伴います。],
)


= 動作環境

== 必要なもの

- Python 3.11 以降（`U`, `J` のパラメータセットの読み込みに標準の `tomllib` を使います）
- Fortran コンパイラ（ifx / ifort, aof / flang / amdflang, gfortran のいずれか）と BLAS/LAPACK（MKL, AOCL, OpenBLAS のいずれか）
- Python パッケージ:
  - `numpy`, `scipy`, `matplotlib`
  - `skimage`（フェルミ面 option=2,3, サイクロトロン質量 option=18, dHvA option=19 で使用）
  - `sparse-ir`（FLEX と Eliashberg の既定の IR 基底 `freq_grid='ir'` で使用。1.x, 2.x; 2.1.6 で確認。無い環境では `freq_grid='matsubara'` にしてください）
  - `aiida-core`（任意。AiiDA インターフェース `examples/aiida/` でのみ使用）

計算の重い部分（$chi$, FLEX, Eliashberg, Eilenberger, CPA など）は OpenMP 並列の Fortran カーネル `libs/libfmod.so` で行います。`libs/flibs`, `libs/plibs` はこれを呼び出す Python パッケージです。

== Fortran カーネルのビルド

=== 手元のマシンで使う場合

`libs` ディレクトリで `make` を実行するだけです。

```bash
cd libs
make                          # すべて自動判定
make FC=gfortran SL=OpenBLAS  # コンパイラと数値ライブラリを指定する場合
make ARCH=znver4              # CPU ターゲットを指定する場合
```

自動判定の内容は次の通りで, コマンドラインで指定した値が常に優先されます。

#table(
  columns: (auto, auto, 1fr),
  [*変数*], [*意味*], [*自動判定*],
  [`FC`], [コンパイラ], [`PATH` 上の `ifx`, `ifort`, `aof`, `flang`, `amdflang`, `flang-new`, `gfortran` の最初に見つかったもの（`aof` は AOCC 6.0 以降の LLVM ベースの Fortran コンパイラ）],
  [`SL`], [BLAS/LAPACK], [flang は `AOCL_ROOT` があれば AOCL を優先。それ以外は `MKLROOT`, `AOCL_ROOT` の順に確認し, どちらも無ければ OpenBLAS],
  [`ARCH`], [CPU ターゲット], [AMD では `znver3`, Intel では `x86-64-v3`（どちらも AVX2 を使う可搬な設定）。AVX-512 を持つ CPU 専用にするなら `znver4` / `x86-64-v4`],
)

=== クラスタで使う場合

ログインノードと計算ノードで CPU が違うことがあるため, ビルドしたマシンの CPU に合わせると計算ノードで動かない（SIGILL で落ちる）ことがあります。その場合は `make auto` を使ってください。

#table(
  columns: (auto, 1fr),
  [*コマンド*], [*内容*],
  [`make auto`], [*クラスタでの推奨.* 計算ノードの CPU を調べ, CPU の種類ごとに `libfmod_<target>.so` をビルドします。実行時には `libs/flibs/_loader.py` が, そのノードで動く最良のライブラリを自動で選びます],
  [`make dispatch`], [CPU を調べずに, AVX2 用と AVX-512 用の 2 つを作ります（AMD: `znver3` + `znver4`, Intel: `x86-64-v3` + `x86-64-v4`; `DISPATCH_ARCHS` で変更可）],
  [`make`], [ライブラリを 1 つだけ作ります（上の「手元のマシンで使う場合」）],
)

CPU の一覧は `libs/detect_arch.sh` で確認できます。

```
$ sh libs/detect_arch.sh --table
NODE         CPU                                      -march
node01       AMD EPYC 7763 64-Core Processor          znver3
node02       AMD EPYC 9654 96-Core Processor          znver4
node03       Intel(R) Xeon(R) Platinum 8480+          x86-64-v4
```

結果は `libs/.arch_cache` にキャッシュされます（`--refresh` で再取得, `--local` で自機のみ）。`make auto ARCH_LIST="znver3 znver4"` のように一覧を直接与えることもできます。

AMD 上で MKL を使う場合は `MKL_ENABLE_INSTRUCTIONS=AVX512`（Zen 4）または `AVX2`（Zen 3）を export してください（Intel CPU では MKL が自動で選びます）。`OMP_NUM_THREADS` は決め打ちせず, スケジューラの値（`$SLURM_CPUS_PER_TASK` など）から設定してください。

#detail[
  *CPU の調べ方.* `detect_arch.sh` はスケジューラの台帳（Slurm の `sinfo`, PBS の `pbsnodes`, どちらも無ければ自機のみ）にある各ノードで `gcc -march=native` がその CPU を何と呼ぶかを問い合わせ, 重複を除いたターゲットを出力します。応答しないノードは無視せず, 可搬な既定値（AMD では `znver3`, Intel では `x86-64-v3`）を加えて警告を出します。`slurm.conf` に `Features=znver3` / `znver4` を設定しておけば, ジョブを投げずに `sinfo` の参照だけで済みます。

  *Intel のノード* は世代名（`sapphirerapids` など）ではなく, CPU フラグから決まる x86-64 のレベル（AVX-512 F/BW/CD/DQ/VL があれば `x86-64-v4`, AVX2/FMA/BMI2 なら `x86-64-v3`）で報告します。世代ごとの細かな拡張命令（AVX-VNNI, AMX など）の違いで, 古いノードに新しい世代向けのライブラリが渡るのを避けるためです。`x86-64-v3` は Zen でも動くので, AMD と Intel が混ざったクラスタはこれ 1 つで済みます。

  *実行時の選択.* `_loader.py` は CPU フラグを読み, 各ターゲットに必要なフラグが全て揃っている中で最上位の `libfmod_*.so` を読み込みます（無ければ `libfmod.so`）。`make ARCH=sapphirerapids` のように世代名でビルドしたライブラリも, その世代の拡張命令（AMX, AVX512-BF16 など）があるノードでだけ選ばれます。Python 側が呼ぶ関数（`lin_eliash_v2`, `get_chi0_conv_mapped`, `bz_classify`, `bz_clip`）が欠けた古いビルドは読み込まずに次の候補へ進み, 候補が残らなければ欠けた関数名を示して止まります。]

=== gfortran でビルドする場合

特別な設定は要りません。MKL と組み合わせる場合（`SL=MKL`）は GNU のスレッド層（`-lmkl_gf_lp64 -lmkl_gnu_thread -lmkl_core`）にリンクします。`_loader.py` は gfortran 版のライブラリを読み込む前に, 次の 2 つの環境変数を自動で設定します（ユーザーが値を設定していればそちらを優先）。

- `OMP_WAIT_POLICY=PASSIVE`: gfortran 版は OpenMP に libgomp を, MKL 版の numpy は libiomp5 を使います。同じプロセスで 2 つの OpenMP ランタイムが待機中のスレッドを回し続けてコアを奪い合い, 何十倍も遅くなるのを防ぎます。ifx/ifort 版は numpy と同じ libiomp5 なので影響を受けません。
- `GFORTRAN_UNBUFFERED_PRECONNECTED=y`: libgfortran は標準出力が端末でないと出力を終了までため込むため, FLEX の反復のログが途中で見られるようにします（AiiDA インターフェースはこのログで収束を判定します）。

=== CMake を使う場合

`libs/CMakeLists.txt` でも同じ判定・同じ成果物が得られます（IDE 連携などで CMake を使いたい場合）。

```bash
cmake -S libs -B build && cmake --build build -j     # = make auto
cmake -S libs -B build -DARCH=znver4                 # = make ARCH=znver4（libfmod.so 単体）
cmake -S libs -B build/gnu -DFC_COMPILER=gfortran -DSL=MKL -DARCH_LIST="znver3;znver4"
FC=aof cmake -S libs -B build/aof -DSL=AOCL          # AOCC 6.0 以降。従来の flang なら FC=flang
cmake --build build/aof -j
```

#detail[
  各変数は空なら自動判定です（`FC_COMPILER` は `PATH` から, `SL` は `MKLROOT`/`AOCL_ROOT` から, ターゲット一覧は `detect_arch.sh` から）。コンパイラごとにビルドディレクトリを分けてください。`cmake --build` はそのディレクトリのライブラリを `_loader.py` が読む `libs/` にコピーします。
]


= 入力ファイルについて

== ファイル形式の選択（`ftype`）

読み込むハミルトニアンのファイル形式を `ftype` 変数で指定します。`fname` には, 形式に応じたファイル名またはディレクトリ名（拡張子なし）を文字列で設定してください。

#table(
  columns: (auto, 1fr),
  [*ftype*], [*ファイル形式*],
  [0], [`{fname}/` ディレクトリ内に `ham_r.txt`, `irvec.txt`, `ndegen.txt` が置かれている形式です。],
  [1], [`fname` で指定した独自形式のファイルです（`.input`, `.hop` などの拡張子も含めて指定します）。],
  [2], [`{fname}_hr.dat` ファイル（Wannier90 の標準ホッピングファイル）です。*第一原理計算との連携では通常これを使います。*],
  [3], [ecalj の MLO 基底（非直交）のテキスト形式です。$H(R)$ と重なり積分 $S(R)$ を含みます。],
  [4], [`{fname}/` ディレクトリ内の `HamRsMLO`, `HamiltonianPMTInfo`（ecalj `job_mlo` のバイナリ出力）です。`ftype=3` と同じく非直交 MLO 基底で, 重なり積分 $S(R)$ も同時に読み込みます。`ftype=3, 4` とも, 読み込み時に各軌道をノルム 1 に規格化します（バンド構造自体は変わりません）。],
  [その他], [`Hopping.dat` ファイル（ecalj のホッピングファイル）を読み込みます。],
)

`ftype=2` では, Wannier90 の各行にある軌道番号を $H_(m n)(R)$ の添字として読み込み, 縮退度で割ります。この模型のフーリエ変換の規約は $H(k) = sum_R H(R) exp(-2 pi i k dot R)$ です。

#detail[
  MLO の規格化: $D = "diag" S(R=0)$ として $H(R), S(R) -> D^(-1\/2) (dot) D^(-1\/2)$ とします。ecalj の MLO は規格化されておらず, Cu では $S_(a a)(0)$ が s で 0.016, d で 0.565 です。規格化しないと U は実効的に $U \/ S_(a a)(0)^2$ 程度で効いてしまうため, U, J はこの規格化した軌道の上の局所相互作用として扱います（FLEX, Eliashberg, AiiDA インターフェースでも同じ規約です）。
]

*Wannier90 を使用する場合の例：*

```python
fname = 'inputs/Sr2RuO4'   # _hr.dat を除いたパスを指定します
ftype = 2
```

== スピン軌道相互作用（`sw_soc`）

`sw_soc = True` にすると, スピン軌道相互作用（SOC）を考慮した計算を行います。このとき, ハミルトニアンはスピンの自由度を含む形式（軌道数が 2 倍）になっている必要があります。

- *対応している計算*: FLEX（`option=14`）と線形 Eliashberg（`option=15`）。IR 基底と MLO 基底にも対応しています。
- *非対応の計算*: 非線形 Eliashberg（`option=23`）と超伝導状態の $chi$（`option=12, 13`）。
- *スピンの並び順*: `slist` を指定しない場合は, 全軌道の up スピンが並んだ後に全軌道の down スピンが並んでいるものとして扱います。並び順が異なる場合は, 各軌道のスピンを `slist`（$plus.minus 1$）で指定してください。また, `invs` を省略すると up と down で同じ順番の軌道どうしが対になりますが, 対応が異なる場合は `invs` に相手の軌道番号（1 始まり）を指定してください。

= ブラベー格子の設定（`brav`）

`brav` 変数で結晶のブラベー格子の種類を指定します。これは逆格子ベクトルの計算や, バンド図を描く際の対称線（symmetry line）を自動生成するときに使われます。Quantum ESPRESSO（QE）や Wannier90 の出力に対応する設定が用意されています。

#table(
  columns: (auto, 1fr),
  [*brav*], [*格子の種類（対応するコード）*],
  [0], [単純格子（Simple cubic / tetragonal / orthorhombic）],
  [1], [面心立方格子（QE デフォルト, ibrav=2 相当）],
  [2], [体心立方格子（QE デフォルト, ibrav=3 相当）],
  [3], [六方晶格子（Hexagonal）],
  [4], [三方晶格子（Trigonal, QE の ibrav=5 相当）],
  [5], [底心格子（Base-centered）],
  [6], [面心立方格子（慣例的な向き）],
  [7], [体心立方格子（慣例的な向き）],
  [その他], [単斜晶格子（Monoclinic）],
)

= 計算モード（`option`）

計算内容は `option` 変数の整数値で指定します。`CalcMode` の名前で指定することもできます（例: `option = CalcMode.LIN_ELIASHBERG`）。

#table(
  columns: (auto, 1fr, auto),
  table.header([*option*], [*計算内容*], [*よく使う関連パラメータ*]),
  table.cell(colspan: 3)[_電子構造_],
  [0], [バンド図], [`k_sets`, `color_option`],
  [1], [状態密度（DOS）], [`Emin`, `Emax`, `delta`],
  [2, 3], [2 次元 / 3 次元フェルミ面], [`kz`, `kscale`, `color_option`],
  [4], [スペクトル関数 $A(bold(k), omega)$（FLEX の $Sigma$ 込みも可）], [`sw_self`],
  [17], [バンドフィリング（電子的 / ホール的の判定）], [`fill`],
  [18, 19, 20], [サイクロトロン質量, dHvA 振動数, 有効質量], [`RotMat`, `avec`],
  [21, 22], [不純物スーパーセル / CPA のスペクトル], [`imp_*`（21）, `x_cpa`, `VB_shift`（22）],
  table.cell(colspan: 3)[_輸送・光学_],
  [5], [ボルツマン理論の伝導係数とホール係数], [`tau_mode`, `tau_const`],
  [6], [久保公式の光学伝導度, 反射率, 物質の色], [`delta`, `Emax`],
  table.cell(colspan: 3)[_揺らぎ（RPA）_],
  [7, 8, 9], [スピン感受率（対称線 / 1 点 / $bold(q)$ マップ）], [`U`, `J`, `at_point`, `Ecut`],
  [10, 11], [ペアリング感受率（対称線 / $bold(q)$ マップ）], [`Ecut`],
  table.cell(colspan: 3)[_FLEX と超伝導_],
  [14], [FLEX 自己エネルギー], [`U`, `J`, `Nw` / `freq_grid`],
  [15], [線形 Eliashberg 方程式（$lambda$ とギャップ）], [`gap_sym`, `sw_self`],
  [16], [ギャップ関数の後処理], [],
  [23], [非線形 Eliashberg 方程式（$T_c$ 以下のギャップ）], [`sw_check_only`],
  [12, 13], [超伝導状態のスピン感受率], [`delta0`, `gap_sym`],
  [27], [超伝導状態の NMR（Knight shift, $1\/T_1 T$）], [`nmr_*`],
  [29], [不純物を含む超伝導状態（実空間 BdG）], [`imp_*`, `bdg_*`],
  table.cell(colspan: 3)[_準古典 Eilenberger_],
  [24, 25, 26], [一様系 / 表面 / 渦・渦格子], [`eil_*`],
)


== option=0: バンドプロット (`BAND`)

ブリルアンゾーンの対称線（symmetry line）に沿った電子のバンド分散 $E_n(bold(k))$ を計算し, グラフに描画します。

対称線は `k_sets` と `xlabel` で手動指定できます。指定しない場合は, `brav` の設定をもとに自動で選ばれます。

== option=1: 状態密度 (`DOS`)

各エネルギーにどれだけの電子状態があるかを表す状態密度（DOS）を計算し, 全軌道の合計と軌道ごとの内訳をプロットします。

$ "DOS"(omega) = - 1/pi sum_(bold(k), n) "Im" G^0_n (bold(k), omega + i delta) $

エネルギー範囲は `Emin`・`Emax`, グラフの滑らかさ（ブロードニング）は `delta` で調整します。軌道ごとの内訳は `olist` のグループごとに描き, `color_option=0` で塗りつぶしの積み上げ, `color_option=1` で線になります（2, 3 はエラーになります）。

== option=2: 2 次元フェルミ面 (`FERMI_2D`)

指定した $k_z$ 断面における $k_x$-$k_y$ 面のフェルミ面を描画します（既定値は $k_z = 0$ で, 変数 `kz` から変更できます）。

電子数 `fill`（または `mu0`）から化学ポテンシャル $mu$ を求め, $E_n(bold(k)) = mu$ となる等エネルギー線を `skimage` の `find_contours` で抽出します。`RotMat` に回転行列を指定すると, フェルミ面を回転させて表示できます。

== option=3: 3 次元フェルミ面 (`FERMI_3D`)

Marching cubes アルゴリズムを使って, 3 次元のフェルミ面を立体的なポリゴンとして描画します。`kscale` を変えると, 各軸方向の表示スケールを調整できます。

既定値（`kscale=1`）では, フェルミ面を第一ブリルアンゾーン（BZ）の枠内に収まるように折り畳んで描画します。

#detail[
等エネルギー面を切り出す領域は分数座標で $k_("frac") in [-1\/2, 1\/2]^3$ の平行六面体, すなわち逆格子の*primitive cell*です。単純格子ではこれが第一ブリルアンゾーン（BZ 枠として描かれる Wigner–Seitz 胞）と一致しますが, 体心・面心・底心など複合格子や斜交格子では一致せず, そのままではフェルミ面が BZ からはみ出します。そのため `kscale=1`（既定値）のときは, ゾーンの外に出た部分を逆格子ベクトルで平行移動し, ゾーン面で切断して第一 BZ 内に折り畳みます（平行六面体の並進コピーは $bold(k)$ 空間を隙間なく埋めるので, 面積の重複も欠落も生じません）。`kscale` を 1 以外にした場合は意図的に別の $bold(k)$ 領域を見ていることになるので折り畳みは行いません。三角形がゾーンの内側・面上・外側のどれにあるかの判定と面での切断は, OpenMP 並列の Fortran カーネル（`libs/src/fbz.f90`）で行います。
]

`color_option=ColorMode.GAP`（3）に設定すると, Eilenberger 計算で使われるペアリング形状因子 $"Re"[phi(bold(k))]$（`gap_sym`/`delta0`, または設定されていれば `eil_gap_orbital`/`eil_gap_file`）でフェルミ面の表面を色分けします。渦や表面の計算で使う固定 $k_z$ 断面ではなく, 実際の 3 次元 Wannier フェルミ面全体の上で, ギャップの符号反転やノード（ゼロになる線）, 異方性を手早く確認できます。

== option=4: スペクトル関数 (`SPECTRUM`)

ブリルアンゾーンの対称線に沿った電子のスペクトル関数 $A(bold(k), omega)$ を計算し, カラーマップとして描画します。

$ A(bold(k), omega) = -1/pi "Im" "Tr" [S(bold(k)) G(bold(k), omega + i delta)] $

（直交基底では $S = 1$ です。）相互作用なしのバンドをそのまま広げて描くほか, `sw_self=True` にすると, FLEX 計算（`option=14`）で保存した `self_en_wannier.npz` を読み込みます。このとき自己エネルギーを $bold(k)$ 経路上へ補間し, Padé 近似で実軸へ変換（解析接続）することで, 電子相関によるバンドのずれやぼやけを取り込んだスペクトルを計算できます。IR 基底で解いた $Sigma$ は, サンプリング点の値（`sigma_ir`）から変換します（詳しくは `option=14` の「周波数格子」の節をご覧ください）。

== option=5: ボルツマン伝導係数 (`CONDUCTIVITY_BT`)

緩和時間近似のもとでボルツマン輸送方程式を解き, 電気伝導率や熱電特性などの輸送係数を計算します。電子の散乱の強さを表す緩和時間 $tau$ のモデルは `tau_mode` で選びます（既定値は定数 $tau$ です）。

熱電関連では以下の量が出力されます。
- 電気伝導率テンソル $sigma_(i j)$ （単位: S/m）
- 熱伝導率テンソル $kappa_(i j)$ （単位: W/m/K）
- ゼーベック係数テンソル $S_(i j)$ （単位: V/K）
- パワーファクター $sigma S^2$ （単位: $upright(W \/ m \/K^2)$）
- ペルチェ係数, ローレンツ数

#detail[
$S = -sigma^(-1) dots$ などに現れる逆行列は, 伝導のある方向だけで取ります。厳密な2次元モデルや $N_z = 1$（$k_z = 0$ だけを取るので $v_z = 0$）では $sigma_(z z) = 0$ になりますが, 面内の $S$, ペルチェ係数, $kappa$, ローレンツ数はそのまま求まり, 伝導のない方向の成分は 0 として出力されます（その旨が表示されます）。
]

=== 弱磁場ホール応答

同じ `option=5` の中で, 弱い磁場 $B$ に比例するホール応答もあわせて計算・出力します。ホールカーネルは, *磁場の 3 方向（$x, y, z$）すべて* についてバンドごとに分解して評価します。

$ S_(a b)^((g)) = 1/2 sum_(bold(k),n) w_bold(k) tau^2 (-partial f \/ partial epsilon) epsilon_(g u v) [v_a (M^(-1))_(b u) v_v - (a <-> b)] $

#detail[
ホール係数はテンソルのまま構成します。

$ rho^((1)) = -sigma^(-1) sigma^((1)) sigma^(-1), quad R_H^((g)) = rho^((1))_(b a) \/ B quad (a\,b\,g " は巡回") $

$sigma_(x y)\/(sigma_(x x) sigma_(y y))$ で代用すると $sigma$ が $x y z$ で対角であることを仮定することになり, 軸が直交しない格子では成立しません（単斜晶では $B=0$ でも $sigma_(x y) eq.not 0$）。$sigma$ が特異になる場合（厳密な2次元バンドでは $sigma_(z z)=0$）は, その軸に垂直な面内 $2 times 2$ ブロックで評価し, 残り2方向は未定義として出力します。
]

出力される主な物理量は次の通りです。
- $bold(B) parallel x, y, z$ それぞれのホール係数 $R_H$ （単位: $upright(m^3 \/ C)$）
- ホールキャリア密度 $n_H = 1\/(e |R_H|)$ （単位: $upright(c m^(-3))$）と, $R_H$ の符号から判定したキャリアの種類（`electron` / `hole`）
- ホール移動度 $mu_H = R_H sigma_(a a)$ （単位: $upright(c m^2 \/ V s)$）と 1 テスラあたりの $omega_c tau$
- $sigma^((1))_(x y)\/B$ （単位: $upright(S \/ m T)$）
- このモードの前提である弱磁場近似（$omega_c tau < 0.1$）が成り立つ磁場の範囲

#block(fill: luma(240), inset: 8pt, radius: 4pt, width: 100%)[
  *注意:* $n_H = 1\/(e|R_H|)$ がそのまま真のキャリア密度と一致するのは, *閉じたフェルミ面が 1 つだけある場合のみ* です。複数のバンドが関わる金属では電子とホールの寄与が打ち消し合うため, 単純に密度として解釈する前に, 出力に併記される Luttinger 体積（バンドごとの真のキャリア数）と必ず見比べてください。
]

=== $bold(k)$ メッシュ収束

ホール伝導度 $sigma^((1))$ は通常の電気伝導率 $sigma$ よりも $bold(k)$ 微分の階数が 1 つ多く, さらに積分の中身がフェルミ面の周りで正負に符号を変えるため, $bold(k)$ メッシュによる収束がかなり遅くなります。メッシュが粗いと $R_H$ の *符号そのものが逆に出る* こともあります。`hall_mesh_list` を設定すると, 複数のメッシュで順番に計算して収束の表を出力し, 最も細かい 2 つのメッシュ間で符号反転や 5% を超える変化があれば警告を出します。$(N_x, N_y, N_z)$ のメッシュ（`hall_mesh_list` 未指定時はこのメッシュのみ）では伝導係数とホール係数がバンド・速度・緩和時間を共有するため, 固有値計算は 1 回で済みます。

#detail[
各メッシュについて2つの診断値を出力します。
- $N_"eff"$ — $-partial f\/partial epsilon$ 重みの参加率, すなわちフェルミ窓を担う実効的な状態数。全ての量が $N_"eff"$ 個の平均なので, これがノイズフロアを決めます（$10^3$ 未満で警告）。
- ホール被積分関数の相殺率 $|sum| \/ sum |dot|$。これが小さいときは大きな正負の寄与のわずかな残差になっており（補償近傍）, 符号がまだメッシュ依存の可能性があります（$10^(-2)$ 未満で警告）。
]

=== バンド分解

$sigma$ も $sigma^((1))$ も各バンドの寄与の単純な和になっているため, フェルミ面シートごとの内訳も出力されます（各閉ポケットの Luttinger 体積から求めたキャリア密度, $sigma_(x x)$, そのシート単独での $R_H$ と $n_H$, 移動度）。各シートの $n_H$ を Luttinger 体積と比べることで, そのシートが単純な閉じたポケットとして振る舞っているかを確認でき, 全体の $n_H$ と $n_e\/n_h$ の食い違いが実験で見える電子・ホール補償そのものに対応します。

== option=6: 線形応答理論による伝導係数 (`CONDUCTIVITY_PT`)

久保公式（Kubo formula）に基づく線形応答理論を使って, 電気伝導率や光学スペクトルを計算します。このモードでは, `delta` パラメータが実効的な緩和時間 $tau approx hbar / delta$ に対応します。

得られた光学伝導率 $sigma(omega)$ から, 次の光学量も計算します（対角成分 $x x, y y, z z$）。

- 誘電関数 $epsilon(omega) = 1 + i sigma(omega) \/ (epsilon_0 omega)$
- プラズマ振動数（$f$-sum rule による非遮蔽値, および $"Re" epsilon_(x x) = 0$ の遮蔽値）
- 垂直入射の反射率 $R(omega) = |(N - 1) \/ (N + 1)|^2$（$N = sqrt(epsilon)$ は複素屈折率です）
- *金属光沢の色*: 反射率 $R(omega)$ を標準的な色計算（CIE 1931 2° 標準観測者と標準光源 D65）で変換し, sRGB 値（16 進表記・RGB 8bit・色度座標 $x y$・輝度 $Y$）を出力します。`poly` 行は 3 方向の平均による多結晶相当の色です。

非金属は鏡面反射率が小さく（$n approx 1.5$ なら $R approx 0.04$）ほぼ無彩色に見えるため, 実際の色は物質を *通過した* 光で決まります。そこで吸収係数 $alpha = 2 omega kappa \/ (ℏ c)$ から次の 2 つの色も出力します。

- *透過色*: 厚さ $d$ の板を通り抜けた光の透過率 $T = (1-R)^2 e^(-alpha d) \/ (1 - R^2 e^(-2 alpha d))$ から計算した色です。*この色は厚さ $d$ に依存する量* であり, 金属光沢のような物質固有の定数ではありません。
- *体色（粉体・顔料）*: 粉体や顔料の拡散反射率（Kubelka--Munk 模型）から計算した色です。散乱の目安となる実効散乱長 $l$ で調整します。

さらに吸収率 $A = 1 - R - T$ からの色（試料から出ていく光に対応するネガ `hex_neg`）も出力します。厚さ $d$ と散乱長 $l$ は, それぞれ `color_thick` と `color_scatt` で指定します。金属は不透明なので $T$ と $R_infinity$ は黒く出ます（正しい挙動であり, 図の色見本からは自動的に除外されます）。

計算結果は `optical.dat`, `dielectric.pdf/png`, `reflectivity.pdf/png`（色見本付き）に保存されます。可視光域（380–780 nm, エネルギーにして 1.59–3.26 eV）をカバーするため, `Emax` は `3.3` eV 以上に設定してください（足りない場合は警告が出ます）。

#detail[
色の精度について: 金属の色は滑らかな Drude 応答が支配するので誤差が色相に効きにくい一方, 非金属の色相は*吸収端の位置そのもの*です。模型のバンドギャップの誤差はそのまま色相のずれになり, 励起子効果とフォノン介在の間接遷移は本計算（Kubo バブル）に含まれません。`delta` のブロードニングも吸収端を鈍らせるため, 収束と模型の妥当性を確認して使用してください。
]

== option=7: スピン感受率スペクトル (`CHIS_SPECTRUM`)

RPA（乱雑位相近似）による動的スピン感受率を計算し, ブリルアンゾーンの対称線に沿ったスペクトル（虚部, パラマグノンスペクトル）をプロットします。磁気揺らぎがどの波数 $bold(q)$ やエネルギー $omega$ で強くなるかを確認したいときに使います。

$ chi_s (bold(q), omega) = frac(chi^0 (bold(q), omega), 1 - S chi^0 (bold(q), omega)) $

相互作用行列 $S$ はオンサイト相互作用 `U`, `J` から自動で作られます。結果は `chis_spec.png` に保存されます。

== option=8: 特定 $bold(q)$ 点でのスピン感受率 (`CHIS_QPOINT`)

`at_point` で指定した特定の波数 $bold(q)$ 点におけるスピン感受率 $chi_s (bold(q), omega)$ の周波数（エネルギー）依存性を計算し, プロットします。

== option=9: $bold(q)$ 空間スピン感受率マップ (`CHIS_QMAP`)

`Ecut` で指定した固定エネルギー $omega_0$（フェルミ面上の揺らぎを見るなら `0.0` 付近）における $chi_s (bold(q), omega_0)$ の $k_x$-$k_y$ 空間分布をカラーマップで描画します。フェルミ面のネスティングベクトルを可視化したいときなどに便利です。出力ファイルは `chi0map.png` と `chismap.png` で, どちらも `sw_omega=False`（既定）なら実部, `True` なら虚部の絶対値を描きます。

== option=10: ペアリング感受率スペクトル (`PHI_SPECTRUM`)

ペアリング感受率 $phi(bold(q), omega)$ をブリルアンゾーンの対称線に沿って計算し, プロットします（出力: `phi_spec.png`）。

== option=11: $bold(q)$ 空間ペアリング感受率マップ (`PHI_QMAP`)

`Ecut` で指定したエネルギーにおけるペアリング感受率の $bold(q)$ 空間分布をプロットします（出力: `phimap.png`）。`sw_omega` で実周波数と松原周波数を切り替えられます。

== option=12: 超伝導状態のスピン感受率スペクトル (`CHIS_SPECTRUM_SC`)

超伝導ギャップ関数 $Delta(bold(k))$ が開いた状態を仮定し, 異常グリーン関数 $F(bold(k))$ を含めた超伝導状態の既約感受率

$ chi_0^"SC" = chi^"GG" plus.minus chi^"FF" $

を作ったうえで, RPA により動的スピン感受率 $chi_s^"SC" = chi_0^"SC" \/ (1 - S chi_0^"SC")$ を求め, 対称線に沿ってスペクトルを描画します。超伝導転移の前後でスピン励起（共鳴ピークなど）がどう変化するかを見るのに使います。

ギャップの対称性は `gap_sym` で選びます（負の値にするとスピン三重項 triplet になります）。初期ギャップの大きさ `delta0` は, 全バンド共通の実数, またはバンドごとの振幅・符号を並べたリストで指定します（「エネルギー範囲・収束パラメータ」の `delta0` を参照）。出力ファイルは `chis_sc_spec.png` です。

#detail[
MLO 入力の BdG 方程式では粒子・正孔の重なり $S(k)$ と正常ブロック $H(k)-mu S(k)$ を用います。直交基底の場合と同様に, スピン非依存で時間反転対称な正常状態を仮定します。モデルのバンドギャップは重なりを含めて軌道基底へ変換し, NMR のフェルミ面上のギャップ尺度には対称直交化したギャップを使います。バンド別振幅の変換には複素軌道の場合も一般化固有ベクトルを使います。
]

== option=13: 超伝導状態の特定 $bold(q)$ 点スピン感受率 (`CHIS_QPOINT_SC`)

`option=12` と同じ超伝導状態の枠組みで, `at_point` で指定した特定の $bold(q)$ 点における $chi_s^"SC"(bold(q), omega)$ の周波数依存性を計算・プロットします。`delta0` の指定方法は `option=12` と同じです。

実行すると, 以下のファイルもあわせて出力されます。

- $bold(k) = (0,0,0) arrow.r (0,0.5,0)$ 方向の BdG（Bogoliubov–de Gennes）バンド分散（`BdG_band.png`）
- $chi_s^"SC"(omega)$ の全軌道トレース（`chisq.png`, `chis_sc.dat`）
- 軌道ごとに分解した $chi_s^"SC"(omega)$（`chisq_orb.png`, `chis_scorb.dat`）

== option=14: FLEX 自己エネルギー計算 (`FLEX`)

電子どうしの相互作用による効果（FLEX 近似の自己エネルギー $Sigma(bold(k), i omega_n)$）を, 結果が矛盾なく収束するまで繰り返し（自己無撞着に）計算します。

ここで求めた $Sigma$ をファイルに保存しておくと, あとから線形・非線形 Eliashberg 方程式（`option=15, 23`）, スペクトル関数（`option=4`）, 輸送係数（`tau_mode='flex'`）の計算に組み込むことができます。

*まず確認・設定する主なパラメータ*

- `U`, `J`（または `orb_dep=True` のときは `Umat`, `Jmat`）: 電子間の相互作用の強さ
- `freq_grid`: 周波数の取り方です。既定値は効率のよい IR 基底（`'ir'`）で, 計算点数は自動で決まります。等間隔の松原周波数を使う場合は `'matsubara'` にし, `Nw` で点数を指定します（詳しくは下の「周波数格子」をご覧ください）。
- `sw_out_self=True`: 計算した $Sigma$ をファイルに保存します。
  - `self_en.npz`: $Sigma$ と周波数 `iw`, 温度を保存します。`option=15, 23` で `sw_from_file=True` にするとこのファイルを読み込みます。
  - `self_en_wannier.npz`: Wannier 実空間形式のファイルです。`option=4` や `tau_mode='flex'` で使います。
  - `sigma.bin`: 次の FLEX 計算の初期値として使うバイナリファイルです（一様格子 `freq_grid='matsubara'` のみ）。
- `sw_in_self=True`: 前回保存した `sigma.bin` を初期値として読み込みます（詳しくは下の「継続計算」をご覧ください）。
- `m_diis_num`: 収束を速める DIIS 加速で記憶する履歴の長さです（既定値は 5）。
- `sw_rescale_flex=True`: 繰り返しの序盤で Stoner 因子が 1 に達しても計算が発散しないように抑えます。
- `sw_chi0_tail`（既定値は `True`）: 一様格子での $chi_0$ の打ち切り誤差を減らします。

#caution[
  標準出力に `[FLEX] WARNING: Stoner factor >= 1 at the final iteration` と出た場合は, 設定した温度や相互作用では正常状態が磁気的に不安定になっており, 得られた $Sigma$ は物理的に正しい解ではありません。温度 `tempK` を上げるか, 相互作用 `U` を下げて計算し直してください。
]

*一様格子での `Nw` の選び方:* 一様な松原周波数を使う場合, 計算できるエネルギー窓の上限は $omega_c = (2 N_w - 1) pi T$ で決まり, 温度が下がるほど狭くなります。最も低い温度でも $omega_c$ がバンド幅と `U` を十分に上回るように `Nw` を大きく取ってください。低温ほど大きな `Nw` が必要になってメモリも増えるため, 通常は既定の IR 基底（`freq_grid='ir'`）を使うのがおすすめです。

*非直交 MLO 基底（`ftype=3, 4`）での扱い:* $G^(-1) = (i omega + mu) S - H - Sigma$ を使い, 粒子数は $"tr"(S G)$ で数えます（`U`, `J` の規格化については「入力ファイルについて」の節をご覧ください）。線形・非線形 Eliashberg とスペクトル関数でも同じ規約を使います。自己エネルギーのファイルには重なり行列 $S$ を保存しないため, 読み込むときは保存時と同じ模型を指定してください。なお, `tau_mode='flex'` の輸送計算は直交基底専用です。

#detail[
  化学ポテンシャル探索にはバンド端の外側の熱的な裾も含めます。有限温度で完全に空または満杯の場合, 厳密には有限の化学ポテンシャルは存在せず, 戻り値はフェルミ関数が数値的に飽和する有限値になります。
]

=== 継続計算（U・温度アニーリング）

`U` が大きい場合や低温で計算が収束しにくいときは, まず収束しやすい条件（小さい `U` や高い温度）で `sigma.bin` を作り, それを初期値にして少しずつ目的の条件へ近づけると安定します。`sw_in_self=True` にすると, 前回の `sigma.bin` を読み込んでから計算を始めます。

※ `sigma.bin` は一様な松原周波数専用のため, この機能を使うときは `freq_grid='matsubara'` にしてください。

- *U アニーリング（`U` を徐々に大きくする）*: `sigma_in_scale` に $(U_"new"\/U_"old")^2$ 程度の値を指定します（弱結合では $Sigma prop U^2$ のため）。
- *温度アニーリング（温度を徐々に下げる）*: 少しずつ冷やす場合（$T_"new"\/T_"old" gt.eq 0.8$ 程度）は, `sigma_in_scale = 1.0` のまま読み込めば十分です。
- *`Nw` を前回から変えた場合*: 読み込む前に, `sigma.bin` が今回の `Nw` の格子に合わせて自動で補間し直されます（実行時にその旨が表示されます）。

軌道数や $bold(k)$ 点数が前回と異なる `sigma.bin` は読み込めず, エラーで停止します。

#detail[
  温度だけが違う `sigma.bin` をそのまま読むと, 周波数軸を $T_"old"\/T_"new"$ 倍に圧縮した初期値に相当します。この圧縮は冷却に伴う $Sigma$ の増大を近似的に模倣するので, 温度アニーリングの初期値として働きます。`Nw` が違う場合の自動補間も同じ圧縮を再現するように行うため, `Nw` を変えても変えなくても同じように振る舞います。
]

=== 精度と実装上の近似

#detail[
  - *`sw_rescale_flex`* は $chi_0(bold(q), i nu_n)$ を全運動量・全周波数で一律に $(1 - 10^(-4))\/S$ 倍します（$S = max_bold(q) "eig"[chi_0(bold(q), 0) hat(S)]$）。反復の序盤を乗り切るための処置で, 通常は $Sigma$ のフィードバックにより収束時には Stoner 因子が 1 未満になってリスケールは働かず, 収束解はリスケール無しの FLEX の固定点そのものです。収束時にも働いていれば上の警告が出ます。
  - *静的成分の減算*: 各反復で $Sigma(bold(k), i omega_0)$ の Hermite 部分を差し引き, バンドの静的なシフトを化学ポテンシャル側に吸収させてフェルミ面を安定させます。厳密な Hartree--Fock 項だけの減算ではないので, 得られた $Sigma$ から絶対的なバンドシフトは議論できません。
  - *松原方向の畳み込み* は長さ $2 N_w$ の FFT による循環畳み込みで, 打ち切り誤差は $O(1\/N_w)$ です。`Nw` を固定した温度走査ではこの誤差が温度とともに変わります。
  - *`sw_chi0_tail`* は $chi_0 = "conv"[G] - "conv"[G_0] + chi_0^"ref"$ と分け, ゆっくり減衰する参照部分（$G_0$ のバブル）を虚時間の解析式で厳密に扱い, FFT には速く減衰する残差（$G - G_0 tilde 1\/omega^2$）だけを通します。$chi_0$ の打ち切り誤差が $O(1\/N_w)$ から $O(1\/N_w^2)$ に改善します。$chi_0$ の段のコストは約 3 倍で, $N_w gt.eq 64$ 程度で有効です（極端に小さい $N_w$ では逆に悪くなり得ます）。SOC なしの経路（option=14, 15, 23）と MLO 基底に対応し, 改善は $chi_s$, $chi_c$, $V_sigma$, $V_Delta$ に伝わります。IR 基底では打ち切り誤差がないので無視されます。
  - $Sigma$ 自身の畳み込みの tail 誤差は主に周波数によらない定数（静的シフト）で, 静的成分の減算と化学ポテンシャルに吸収されます。Eliashberg カーネルの tail 誤差はギャップの一様（$s$ 波）成分にだけ入り, 符号反転するギャップでは対称性で消えます。このため, これらには個別の補正を入れていません。
]

=== 周波数格子: 一様な松原周波数と IR 基底（`freq_grid`）

既定（`freq_grid='ir'`）では, 一様な `Nw` 点の松原周波数を使う代わりに, IR（intermediate representation）基底と呼ばれる少数の代表的な点だけで計算を行います。一様な松原周波数を使いたい場合は `freq_grid='matsubara'` に変更してください。IR 基底は `option=14, 15, 16, 23` のすべて（SOC あり・なし, `sw_nosym` も含む）に対応しており, `sparse-ir` パッケージが必要です。

```python
freq_grid = 'ir'
ir_wmax = None     # スペクトルの上限 [eV]。None で 2 x max|e_k - mu|
ir_eps = 1.0e-8    # 基底の精度。実軸へ Padé 接続するなら 1e-14 程度
```

- *点数の目安*: 基底が自動で決め, 通常は 20〜30 点程度になります（`Nw` と `sw_chi0_tail` は使われません）。
- *メモリと計算時間の大幅な削減*: 大きな配列（$G$, $Sigma$, $chi$ など）のサイズは周波数点数に比例するため, 一様格子に比べてメモリも時間も大きく減ります。例えば 2 軌道 FLEX（$64 times 64$, $T = 0.01$ eV）のピークメモリは, `Nw=2048` で 3.9 GB だったのが IR（22 点）では 0.18 GB に収まり, 計算時間も数十分の 1 程度になります。
- *精度*: 一様格子で $N_w -> infinity$ とした極限とよく一致します（$mu$ と Stoner 因子で $10^(-5)$ 以下, 線形 Eliashberg の $lambda$ で $10^(-7)$ 程度）。
- *制限*: `sigma.bin` を使った継続計算（`sw_in_self` など）は一様格子専用です。継続計算をするときは `freq_grid='matsubara'` にしてください。
- *実軸への変換*: `option=4` や `option=16` で Padé 近似による実軸への解析接続を行う場合は, `ir_eps=1e-14` 程度に設定してください（点数は数点増えるだけです）。

#detail[
  - *`ir_wmax` の既定値*: RPA の $chi_0$ はバンド幅程度で足りますが, FLEX では $Sigma$ がスペクトルの重みをバンドの外へ広げるため 2 倍程度が必要です。
  - *ファイル*: `self_en.npz` にはサンプリング点上の $Sigma$ と周波数（`iw`）を保存し, 格子が異なる場合は読み込みを拒否します（`sw_from_file`, option=16）。`self_en_wannier.npz` は一様な $omega_n = (2n+1) pi T$ の先頭 64 点の形式で, IR 基底から評価して書き出します。ギャップ（`gap.npy`, `gap_wannier.npz`）はサンプリング点のまま保存し, 周波数を `gap_iw.npy` と `gap_wannier.npz` の `iw` に記録します。$omega_n -> 0$ への外挿は記録された周波数で行います。
  - *Padé の入力*: Padé は悪条件なので, IR の値を一様な $omega_n$ で評価し直すと, 基底の滑らかな打ち切り誤差が実軸の偽の構造（負のスペクトル, ピークの消失）として現れます。そこで Padé はサンプリング点の値そのもの（全点）から取ります（option=16 の `Gpade.dat`; `self_en_wannier.npz` にはサンプリング点の値 `sigma_ir`, `iw_ir` も保存し, option=4 の `sw_self` と `tau_mode='flex'` はこちらを使います）。精度は `ir_eps` で決まります。松原軸の上の量（$mu$, $lambda$, ギャップ, $chi$）にはこの問題はありません。
]


== option=15: 線形 Eliashberg 方程式 (`LIN_ELIASHBERG`)

RPA または FLEX で求めた有効ペアリング相互作用を使って線形化 Eliashberg 方程式を解き, 超伝導転移のしやすさを表す最大固有値 $lambda$ と, 超伝導ギャップ関数 $Delta(bold(k), i omega_n)$ を求めます（Arnoldi 法）。$lambda = 1$ に達する温度が超伝導転移温度 $T_c$ になります。

*主な設定と出力*

- `sw_self=False`: 自己エネルギー補正なしの計算（RPA）を行います。
- `sw_self=True`: FLEX の自己エネルギーを取り込んだ計算を行います（その場で FLEX を解きます）。
- `sw_from_file=True`（`sw_self=True` と併用）: `option=14` で保存した `self_en.npz` を読み込み, FLEX 計算をスキップします（周波数格子や温度が一致しない場合はエラーで止まります）。
- `gap_sym`: 初期ギャップ関数の対称性を選びます（詳細は「ギャップ関数の対称性」をご覧ください）。
- *SOC あり*（`sw_soc=True`）のときは, `gap_sym` の符号でギャップの空間反転パリティ（正: 偶パリティ, 負: 奇パリティ）を指定します（詳しくは下の詳細をご覧ください）。
- 計算後, 軌道ペアごとのギャップを `gap_11.dat`, `gap_12.dat`, … に出力します。`sw_out_self=True` にすると `gap.npy`, `gap_iw.npy`, `gap_wannier.npz` も保存されます。この計算の中で FLEX を解いた場合は, その自己エネルギーも `self_en.npz` に保存されます。

#detail[
  SOC があると `gap_sym` はスピン構造を指定しません。SOC があるとパリティセクターの中でスピン singlet と triplet が混ざるためです。同じセクターには指定した状態の相手（異スピン・奇周波数）も同居するので, ソルバーはセクターの最大固有値ではなく `gap_sym` のスピン性格に一致するブランチを返します（SOC $arrow.r 0$ で $lambda$ が連続につながります）。SOC が無い場合は singlet/triplet が厳密なセクターなので, そのまま射影されます。
]

=== 対称性を仮定しない線形 Eliashberg（`sw_nosym`）

`sw_nosym=True` にすると, 時間反転対称性や空間反転対称性を仮定せずに, ブリルアンゾーン全体でギャップ方程式を解きます（裸の $G$ を使う RPA 計算）。Zeeman 磁場をかけた場合や, 有限の重心運動量を持つ超伝導対（FFLO 状態）のように, 対称性が破れている状況を調べたいときに使います。

スピンのない模型（`sw_soc=False`）は自動的にスピン 2 倍化されます。singlet/triplet への射影は行わず, 磁場による混成はそのまま残ります。`gap_sym` は初期値を決めるほか, 追跡する解も選びます。0 以上なら一重項, 負なら三重項で, その偶周波数成分が 1/4 を超える解のうち $lambda$ 最大のものを各 $bold(Q)$ で採用します（`gap_sym=-10` は性格を問わず最大の $lambda$）。なお, FLEX の自己エネルギーには対応していません（`sw_self` を指定しても裸の $G$ を使います）。

- `zeeman_h`（3 成分, eV）: Zeeman 場 $H_Z = bold(h) dot bold(sigma)$（$g mu_B B\/2$ を含めた値）を指定します。化学ポテンシャルは同じ `fill` で解き直されます。
- `fflo_q`（整数 3 成分のリスト）: クーパー対の重心運動量 $bold(Q) = (i_(Q x)\/N_x, i_(Q y)\/N_y, i_(Q z)\/N_z)$ のリストです。例えば `[[q, 0, 0] for q in range(5)]` とすると $k_x$ 方向に走査します。$chi_0$ と $V_Delta$ は一度だけ計算してすべての $bold(Q)$ で使い回し, 各 $bold(Q)$ に対する $lambda(bold(Q))$ を `lambda_Q.dat` に出力します。$lambda$ 最大の $bold(Q)$ のギャップは `gap_nosym.npz` と `gap_nosym.dat` に出力されます。体心格子（`brav=2`）では基本逆格子の単位なので, 正方晶の [100] 方向は `[n,n,-n]`, [110] 方向は `[0,n,-n]` です。
- `lambda_Q.dat` には $lambda$ の実部に続けて, 虚部, 残差 $|A Delta - lambda Delta|$, 最低周波数でのギャップの成分比（一重項・偶周波数, 一重項・奇周波数, 三重項・偶周波数, 三重項・奇周波数）が並びます。虚部が有限の場合は 2 つの解が合流しており, 実部を転移の判定に使うことも, ギャップを単一の状態と見ることもできません。残差が大きい場合は `nosym_arnoldi_m` を増やしてください。
- `gap_nosym_Q_<iQx>_<iQy>_<iQz>.npz`: 各 $bold(Q)$ のギャップを, 対の中心 $bold(k)+bold(Q)\/2$ を基準にした $Delta(bold(R))$ として保存します。拡張子を除いた名前を `eil_gap_file` に指定すると, Eilenberger 計算の形状因子として使えます（`delta0` はさらにバンドごとに掛かるので, `None` にします）。SOC なしでは一重項・偶周波数成分だけを含み, 磁場方向の三重項・偶周波数成分は `gap_triplet` に入ります。
- `gap_nosym_shape.dat`, `gap_nosym_fs.dat`, `gap_nosym_fs.npz`（SOC なし, 直交基底）: 零磁場のフェルミ面上の形状因子 $phi(bold(k)_F)$ を $bold(Q)=0$（なければ最初の $bold(Q)$）と比較します。`gap_nosym_shape.dat` は重なり, 三重項と一重項の比, バンドごとの平均と二乗平均平方根です。
- `nosym_arnoldi_m`（整数, 既定値 60）: Arnoldi 法の Krylov 空間の次元です。$lambda$ が小さい場合, $10^(-6)$ の精度を出すには 60 程度以上が必要になることがあります。

== option=16: ギャップ関数の後処理 (`GAP_FUNCTION`)

`option=15` で計算して保存したギャップ関数（`gap.npy`）を読み込み, 解析しやすい次の 2 つの量を計算・出力します。事前に `option=15` を `sw_out_self=True` で実行しておく必要があります。

- ギャップ関数の異常グリーン関数 $F(bold(k), i omega_n)$
- Padé 近似によって実周波数（横軸がエネルギーの通常のグラフ）へ解析接続したスペクトル
  ※ 既定の `freq_grid='ir'` を使って実軸変換する場合は, 精度を上げるために `ir_eps=1e-14` 程度に設定することをおすすめします（詳しくは `option=14` の「周波数格子」の節をご覧ください）。

読み込み時には保存した際の $bold(k)$ メッシュ, SOC の有無, 配列の形状, 松原周波数が現在の設定と一致するかを確認します。旧形式の `gap.npy` の場合は配列形状と周波数を検査し, 元の $bold(k)$ メッシュと SOC の有無を判別できない旨が表示されます。

== option=17: バンドフィリング (`BAND_FILLING`)

各バンドにどれくらい電子が詰まっているかを手早く確認するための診断用モードです。各バンドについて, $bold(k)$ メッシュのうち化学ポテンシャル $mu$ より上にある割合と下にある割合を出力します。

上側（非占有側）がそのバンドのホール的な性質, 下側（占有側）が電子的な性質に対応するため, そのフェルミ面がバンドの底寄りなのか天井寄りなのかが一目で分かります。また, 占有割合の合計は単位胞あたりの電子数になるため, `fill` の設定が意図通りかのチェックにも使えます。

#detail[
この 2 つの割合はどちらも Luttinger 体積であり, $upright(c m^3)$ あたりではなく単位胞・スピンあたりで規格化した値です。フェルミ面を持たないバンドは 1（単位胞に電子 1 個）または 0 になり, ポケットを持つバンドは対応する側にそのポケットの $V_"occ"\/V_"BZ"$ が出ます。`option=5` で使う `fs_carrier_density` は同じ体積に $g_s\/V_"uc"$ を掛けたものです。`fill` と突き合わせるにはこちらの規格化が, 実験のキャリア濃度と比べるには $upright(c m^(-3))$ の方が対応します。
]

== option=18: サイクロトロン質量 (`CYCLOTRON_MASS`)

量子振動実験などで測られるサイクロトロン質量 $m^*_c = (hbar^2 \/ 2 pi)(partial S \/ partial E)$ を計算します（$S$ はフェルミ面の断面積です）。

磁場の向きは回転行列 `RotMat` で指定します（実行時に対応する $hat(B)$ と $theta$, $phi$ が出力されます）。角度 `theta`/`phi` を直接走査する `option=19` とは指定方法が異なるのでご注意ください。

計算は次の 2 段階で行われます。
- Phase 1: $k_z in [0, 0.5]$（簡約座標）を `meshkz=20` 点で走査し, 断面積 $S(k_z)$ を調べます。
- Phase 2: 断面積が極値（最大・最小）になる $k_z$ でエネルギー微分 $partial S \/ partial E$ を計算し, $m^*_c$ を電子質量 $m_e$ 単位で出力します。

内部では `skimage` の `find_contours` と `marching_cubes` を使用します。

== option=19: dHvA 振動数 vs 角度 (`DHVA`)

ドハース・ファンアルフェン（dHvA）効果の振動数を磁場の角度ごとに計算します。閉じたフェルミ面断面の極値面積 $A_"ext"$ から, オンサーガーの関係式 $F = (hbar \/ (2 pi e)) A_"ext"$ を使って振動数を求めます。

`theta` は `avec` を与えた座標系の $z$ 軸から測る極角, `phi` は $x y$ 面内の方位角です。通常の設定のように $c parallel z$ であれば, $theta=0$ が $B parallel c$ に対応します。通常の `main.py` では `phi=0` として, $theta=0$–$90$ 度を等間隔の 40 点で走査します。

このモードでは物理的な単位で断面積（$angstrom^(-2)$）と振動数（テスラ）を計算するため, `avec` に物理的な原始格子ベクトルを Å 単位で与えておく必要があります。

計算結果は `dhva_band.png` に保存されます（横軸が `theta`, 縦軸がテスラ単位の振動数）。端末にはフェルミ面を持つバンドや見つかった極値軌道の数も出力されます。なお, このモードが計算するのは振動数のみで, サイクロトロン質量などを求めたい場合は `option=18` を使ってください。

#detail[
このルーチンはフェルミ面を Cartesian な逆空間で扱い, 指定した物理的な磁場方向に垂直な平面を掃引します。各平面上の閉曲線を検出して面の変位とともに追跡し, 連続する各軌道枝について最小・最大断面を抽出します。逆格子ベクトルだけ異なるゾーンコピーは統合します。このため非立方格子や傾いた磁場にも使えます。
]

開いた曲線や断面の掃引窓を広げたときに面積が変わる曲線は, 閉じた dHvA 軌道を定義しないため自動的に除外されます。除外された曲線に関する警告が出ても直ちにエラーを意味するわけではありませんが, 結果を論文などに使う前には面内メッシュ `Nx`, 変位平面数 `meshkz`, 補間格子 `grid_mesh`（既定値 120）を増やして値が収束することを確認してください（特に $B parallel a b$ の近傍, Lifshitz 転移の近傍, 小さなポケットでは重要です）。

また, DFT（第一原理計算）のバンドには電子相関が含まれないため, 計算した振動数は実験値とそのまま一致しないのが一般的です。実験を再現したい場合は, QSGW や LDA+DMFT などで相関を取り込んだバンドや, 経験的なバンドシフトを施した Wannier 模型を使ってください。

== option=20: 電子質量 (`ELECTRON_MASS`)

対称線（symmetry line）上での電子の有効質量 $m^* = hbar^2 (partial^2 E \/ partial bold(k)^2)^(-1)$ を計算します（電子質量 $m_e$ 単位）。

== option=21: 不純物入りスペクトル (`SPECTRUM_IMPURITY`)

結晶の中に不純物を混ぜたときの電子スペクトル関数 $A(bold(k), omega)$ を計算します。元の単位胞を広げた周期的なスーパーセル上に不純物ポテンシャルを置いて計算し, 元の単位胞の $bold(k)$ 空間へ展開（unfold）して描画します。

*主な設定パラメータ*

- `imp_cell`（3 成分）: 各軸方向にスーパーセルを何倍に広げるか。ホッピングの到達距離の 2 倍より大きくしてください（$N_"cell" times N_"orb"$ 次元の行列を対角化します）。
- `imp_sites`（`None` または整数のリスト）: 不純物を置くサイト番号（0 始まり, `gen_rlist` の順）。`None` にすると `imp_conc` で指定した濃度でランダムに配置します（少なくとも 1 個）。
- `imp_conc`, `imp_seed`: ランダム配置するときの不純物濃度と乱数の種（`None` にすると実行ごとに配置が変わります）。
- `imp_V`（実数 または $N_"orb" times N_"orb"$ 行列, eV）: 不純物サイトに加えるオンサイトポテンシャル（実数を指定した場合は単位行列の定数倍になります）。

#detail[
MLO 入力では $H(R)$ と $S(R)$ の両方をスーパーセルへ折りたたみ, 一般化固有値問題を解きます。unfolding にはスーパーセル重なりの対称 Löwdin 直交化を用い, 軌道分解重みは直交化後の軌道に対応します。`imp_V` は $S$ ではなく $H$ に加える局所行列摂動です。
]

== option=22: CPA スペクトル (`SIGMA_CPA`)

CPA（Coherent Potential Approximation：コヒーレントポテンシャル近似）を使って, 混晶（乱れた合金）の自己エネルギーを繰り返し計算し, 実周波数のスペクトル関数（`cpa_spectrum.png`）を出力します。

`sw_out_self=True` にすると松原周波数の自己エネルギーも求め, FLEX の初期値として `sigma.bin` と `self_en.npz` に書き出します（作業ディレクトリの既存の FLEX 出力を上書きするため, 必要なときだけ指定してください）。不純物の濃度や準位のずれは, `main.py` の `calc_cpa` 呼び出し箇所に直接書かれている値（`x_cpa=0.5`, `VB_shift=1.0` eV）を書き換えて調整します。

#detail[
`x_cpa` は準位がずれた成分の濃度です。MLO 入力の CPA 媒質は $(z+mu) S(k)-H(k)-Sigma(z)$ を用い, スペクトルは $-"Im" "tr"(S G) \/ pi$ で評価します。非直交基底の CPA 反復も, 直交基底と同じく Fortran で実行します。
]

== option=23: 非線形 Eliashberg 方程式 (`NONLIN_ELIASHBERG`)

$T_c$ 以下の超伝導状態で, ギャップ $Delta$ が有限の大きさまで成長する様子を自己無撞着に解く「非線形 Eliashberg 方程式」のソルバです。線形版（`option=15`）と違い, 異常グリーン関数 $F$ を含めた超伝導 Dyson 方程式と FLEX 自己エネルギーを交互に繰り返して解きます。

初期ギャップは内部で自動生成されるため, 事前に `option=15` を実行して `gap.npy` を用意しておく必要はありません。

計算は次の 2 ステップで進みます。

1. まず内部で線形化 Eliashberg 方程式を解き, Stoner 因子 $S$ と最大固有値 $lambda_"eliash"$ を確認します。
   - $S >= 1$（磁気不安定）の場合や, $lambda_"eliash" < 1$（$T >= T_c$ で超伝導にならない）場合は, 非線形ループに入らず終了します。
   - `sw_check_only=True` にするとこの時点で終了して $S$ と $lambda_"eliash"$ だけを報告します（温度を変えながら $T_c$ を素早く探すときに便利です）。
2. $lambda_"eliash" >= 1$ であれば, 得られた固有ベクトルから正しい対称性の初期 $Delta$ を作り, BCS 弱結合の目安 $Delta_0 = 1.764 k_upright(B) T_c$ にスケールして非線形ループを開始します。

#detail[
  各反復: $Delta_"new" = T \/ N_k sum V_Delta dot F$ → 振幅方向 Newton（secant）加速 + DIIS 形状混合（バイパス時は線形混合 pp=0.3）→ $Sigma$ 更新（`sw_self=True`; 静的部分を差し引き, `pp` で混合）→ Nambu の Dyson 方程式 $G = [G_0^(-1) + Delta G_0^dagger Delta^dagger]^(-1)$, $F = -G_0 Delta G^dagger$ で $G, F$ 更新 → $chi^"GG", chi^"FF"$ から $V_sigma, V_Delta$ 再構築（$V$ を固定する設定ではこの段を省略）。]

*主な設定と注意*

- `sw_self=True`: FLEX 自己エネルギー込みのグリーン関数を使います。
- `sw_from_file=True`: `option=14` で保存した `self_en.npz` から自己エネルギーを読み込みます。
- `sw_out_self=True`: 求まったギャップを `gap.npy`, `gap_wannier.npz` に出力します（`sw_self=True` の場合は超伝導状態の自己エネルギーも `self_en_sc.npz`, `self_en_sc_wannier.npz` に保存します）。
- 計算が発散した場合（$Delta$ が NaN/Inf になった場合）はエラーで停止し, ギャップを書き出しません。また, `itemax` 回で収束しなかった場合は警告が表示されます。
- IR 基底（`freq_grid='ir'`）に対応しています。

== 準古典 Eilenberger モード（option=24, 25, 26）

`option=24〜26` では, 超伝導の *準古典 Eilenberger 方程式* を解きます。ギャップや不純物の空間変化がフェルミ波長より十分ゆっくりな状況（$Delta, T_c, hbar\/tau << E_F$）で有効な手法で, $T_c$・状態密度・表面束縛状態・磁束渦などを計算できます。ペアリングの結合定数は `eil_coupling`（無次元量 $lambda$）, ギャップの形は `gap_sym` で指定します。

#detail[
  未知数は準古典伝播関数 $g(bold(k)_F, bold(r), omega_n)$（normal）と $f$（anomalous）で, 単一の *Riccati 振幅* $a$（$f = 2a\/(1+a a^*)$, $g = (1-a a^*)\/(1+a a^*)$）で表し, フェルミ速度に沿った直線軌道上を数値的に安定な Fortran カーネルで積分します（スカラー版は `riccati_chords` / `riccati_chords_bc`, 表面では `surface_chords`。d-vector 用の $2 times 2$ スピン版は `matrix_riccati_chords` および周波数和・スピン射影まで行う `spin_project`）。一様系（option=24）の $g, f$ とギャップ方程式も Fortran（`uniform_gf`, `uniform_gap`）で解きます。ペアリングは可分離形 $Delta(bold(k)_F, bold(r)) = Delta(bold(r)) phi(bold(k)_F)$ で, 形状因子 $phi$ は `gap_sym` で決まり $⟨ |phi|^2 ⟩_"FS" = 1$ に規格化されます。
]

3 つのモード共通で, フェルミ面の種類は `eil_fs_kind` で選びます。`None` は等方シリンダー, `'iso'` / `'ellipse'` / `'tb'` は `eil_fs_params` から作るモデルフェルミ面, `'wannier'` は読み込んだ Wannier バンドの実際のフェルミ面を使います（温度は `tempK`/`temp`, ギャップの対称性は `gap_sym` を使用します）。

=== option=24: 一様 Eilenberger (`EILENBERGER`)

空間的に一様な超伝導状態（バルク）を計算するモードです。`eil_*` のサブモードフラグがすべてオフのときは, ギャップ $Delta(T)$ を自己無撞着に解いて $T_c$ を報告します。`eil_find_tc=True` にすると, 二分法を使って $T_c$ を直接求めます。

主なサブモード（いずれか 1 つを選んで `True` にします）は次の通りです。

- `eil_imp_sweep=True`: 非磁性不純物散乱率 $Gamma$（`eil_imp_list`）を変えながら $T_c(Gamma)$ を計算し, `eilenberger_tc.dat` に出力します（等方 $s$ 波は不純物に強く, 符号反転するギャップは大きく抑えられます）。`eil_imp_c` で散乱の強さ（Born 極限〜ユニタリ極限）を調整できます。
- `eil_pauli=True`: Zeeman 磁場による対破壊（Pauli 限界）を調べます。シングレットギャップ $Delta(h)$ や Zeeman 分裂した状態密度（DOS）を計算します。
- `eil_fflo=True`: 与えたギャップ構造（`eil_gap_file`, `eil_gap_orbital`, または `gap_sym`/`delta0`）に対して, 一様な重心運動量 $bold(Q)$ を持つ Fulde–Ferrell（FF）状態を調べます。$omega_n arrow.r omega_n + i(h + planck.reduce bold(v)_F dot bold(Q)\/2)$ と置き換えた Eilenberger 方程式を使い, 各温度で一様状態の上限磁場（1 次転移を含む）と, FF 状態が一様状態より安定な磁場範囲, $bold(Q)$ を `eil_fflo.dat` に出力します（磁場は $g=2$ の換算）。
  - `eil_fflo_tc`: 零磁場の $T_c$ [K]。対形成のスケールはこれだけで決まるので, 実験値を使えます。`None` なら `eil_coupling` と `eil_wc` から求めます。
  - `eil_fflo_dirs`: 比較する $bold(Q)$ の向き（直交座標）のリスト。`eil_fflo_trange`, `eil_fflo_nt`: $T\/T_c$ の範囲と点数。
  - `eil_fflo_vscale`: フェルミ速度の繰り込み $m_"band"\/m^*$（数値またはバンドごとのリスト）。状態密度も同時に変わります。
  - フェルミ面は既定で Wannier 模型を使います。3 次元性がある場合, また体心格子では常に `eil_fs_nkz` を 2 以上（12 程度〜）にしてください。
  - `eil_fflo_orbital=True`: 軌道対破壊も含めた線形化方程式から $B_"c2"(T)$ を求め, `eil_fflo_orbital.dat` に出力します。このとき `eil_fflo_dirs` は磁場の向きで, 変調は $bold(Q) parallel bold(B)$ です。軌道極限 $B_"orb"$, $bold(Q)=0$ と最適な $bold(Q)$ での $B_"c2"$, Landau 準位の重みが並びます。フェルミ速度の絶対値が効くので, `abc` には実際の格子定数 [Å] を入れてください。
    - Maki パラメータ $alpha_M = sqrt(2) B_"orb"(0)\/B_P$（$B_P = Delta_0\/(sqrt(2) g mu_B\/2)$, $Delta_0 = 1.764 k_B T_c$）はフェルミ速度から決まります。`eil_fflo_maki` に値（またはリスト）を与えると, 全バンド共通の係数で速度を変えてその値に合わせます。`eil_fflo_g` は $g$ 因子, `eil_fflo_nll` は Landau 準位の数です。
    - 2 次転移だけを扱います。$alpha_M$ が大きいときに起こり得る 1 次転移は含まれないので, `eil_fflo_orbital=False` の結果と比べてください。$B_"c2"$ 上では FF と LO は縮退しています。
  - 不純物は含みません。`eil_fflo_orbital=False` では軌道対破壊も含みません。$phi(bold(k)_F)$ は $h$, $bold(Q)$, $T$ によらず固定です。単一の $bold(Q)$ だけを扱い, LO などの状態はさらにエネルギーを下げ得るので, 得られる FF 領域は（常磁性効果だけの範囲で）FFLO 領域の下限です。
- `eil_spin=True`: スピン分解（$2 times 2$）の Zeeman 応答を計算します。シングレットや $bold(d) parallel bold(h)$ と, Zeeman 場の影響を受けない $bold(d) perp bold(h)$ の違いを比較できます。
- `eil_lambda=True`: 超流動密度 $rho_s(T)$ と磁場侵入長 $lambda(T)$ の温度変化を計算し, `penetration_depth.dat` に出力します（フルギャップは低温で指数的に平坦, ノードがあると $T$ に比例します）。
- `eil_fs=True`: フェルミ速度付きのフェルミ面（`eil_fs_kind` のモデル FS, `'wannier'` なら Wannier バンドのフェルミ面, `None` なら `'ellipse'`）で侵入長を計算し, 異方的な $lambda_(x x), lambda_(y y)$ を `fs_penetration.dat` に出力します。
- `eil_free_energy=True`: 凝縮自由エネルギー $(Omega_s - Omega_n)\/N_0$ の温度依存性を計算し, `free_energy.dat` に出力します。

=== option=25: 表面 Andreev 束縛状態 (`EILENBERGER_SURFACE`)

結晶の表面付近で超伝導ギャップがどのように変化するか（$Delta(x)$）を自己無撞着に計算します。`eil_ldos=True` にすると, 表面の局所状態密度（LDOS）も計算します。

表面の向きは `eil_surf_beta` で指定します（$d$ 波の場合, $0 = [100]$ 面では束縛状態が出ず, $pi\/4 = [110]$ 面では符号反転によってゼロエネルギー Andreev 束縛状態 ZEBS が現れます）。Zeeman 場 `eil_zeeman` をかけると ZEBS が $plus.minus h$ に分裂します。`eil_surf_dvector=True` にすると, 表面でのトリプレット d-vector の空間変化を計算します。

※ `eil_fs_kind='wannier'` を使う場合, `mu0` を指定するとその値でフェルミ面を作ります（未指定なら `fill` から自動計算します）。

=== option=26: 渦・渦格子 (`EILENBERGER_VORTEX`)

第 II 種超伝導体に磁場をかけたときにできる磁束渦（ボルテックス）の周りのギャップや状態密度を計算します。`eil_field` $= B\/H_(c 2)$ が `0` のときは孤立した 1 本の渦（半径 `eil_vort_lxi`, グリッド `eil_vort_ngrid`）, `> 0` のときは渦格子を計算します。

計算すると, ギャップの空間分布 $Delta(rho)$ や（`eil_ldos=True` で）渦芯のゼロエネルギー状態（LDOS）が出力されます。Zeeman 場 `eil_zeeman` をかけるとコア状態がスピン分裂します。主なサブモードは次の通りです。

- `eil_vort_current=True`: 渦の周りを流れる超流動電流 $j_phi(rho)$ を `vortex_current.dat` に出力します。
- `eil_vort_field=True` / `eil_vort_maxwell=True`: 自己無撞着な磁場 $B(rho)$ とベクトルポテンシャル $bold(A)(bold(r))$ を計算します（Ginzburg–Landau パラメータ `eil_kappa` を使用）。
- `eil_vort_lattice_sc=True` ＋ `eil_field_list`: 周期的な渦格子を解いて磁場依存の $N(0)(B)$ を調べます。格子の形は `eil_lattice`（`'square'` / `'triangular'`）, セルあたりの磁束量子数は `eil_nvortex` で指定します（有限の `eil_kappa` で遮蔽効果を入れられ, `eil_vort_scA=True` で $bold(A)$ も自己無撞着に求めます）。
- `eil_vort_dvector=True`: トリプレット超伝導の d-vector 渦・渦格子を計算します。
- `eil_gap_orbital` / `eil_gap_file`: 軌道基底のギャップをフェルミ面バンドへ射影して, 渦計算の形状因子として使います（詳しくは「Eilenberger パラメータ」の節をご覧ください）。


== option=27: 超伝導状態の NMR (`NMR_SC`)

`option=12, 13` と同じ超伝導スピン感受率から, NMR（核磁気共鳴）実験で測られる代表的な 2 つの量, Knight shift $K$ とスピン格子緩和率 $1\/(T_1 T)$ を計算します。

$ K(T) prop chi'_s (bold(q)=0, omega -> 0), quad 1\/(T_1 T) prop ⟨ |A(bold(q))|^2 chi''_s (bold(q), omega_0) ⟩_bold(q) \/ omega_0 . $

同じ温度・$bold(k)$ メッシュ・$bold(q)$ メッシュ・`delta` で *正常状態* の値も同時に計算されます。実験と比較するときは, 生の値そのものではなく, 正常状態に対する *比*（$K_s\/K_n$ や $(1\/T_1T)_s\/(1\/T_1T)_n$）を使ってください（`nmr_sc.dat` の生の列は確認用です）。

#detail[
  比を取ると物質固有の係数（$gamma_n$, 超微細結合のスケール, $g$）が消え, メッシュ誤差の大部分も相殺するため, 比は各々の生の値よりはるかに速く収束します。正常状態の参照値は正常状態のバブルで計算します（SC バブルの厳密な $Delta -> 0$ 極限であり, 4 倍高速です）。
]

ギャップの形状には, `gap_sym`/`delta0` の形状因子か, `nmr_gap_file` で指定した RPA/FLEX/Eliashberg の計算結果を使います。各温度でのギャップの大きさは BCS の内挿式でスケールされます。温度は `nmr_trange`（$T_c$ で割った換算温度の範囲）を `nmr_nt` 点で走査し, 結果を `nmr_sc.dat` と `nmr_sc.png` に出力します。

#detail[
  ギャップの読み込み時は $Delta(0)$ として扱われ, 各温度では BCS 内挿 $Delta(T) = Delta(0) tanh(1.74 sqrt(T_c\/T - 1))$ によって *振幅だけ* がスケールされ, 形状は固定されます。$T_c$ の既定値は *フェルミ面上* の $|Delta|$ の最大値から得る弱結合の見積り $max |Delta|_"FS" \/ 1.764$ です（`nmr_tc` で上書きできます）。また開始前に, 使用するスピンチャンネル, $Delta(0)$ と $T_c$, $bold(k)$ メッシュとスメアリングのチェック（$delta gt.tilde v_F d k$ が必要）, コスト見積り, および `nmr_qconv=True` のときは $bold(q)$ 和の収束チェックが出力されます。
]

== option=29: 不純物を含む超伝導状態 (`BDG_IMPURITY`)

`option=21` と同じ不純物スーパーセルの上で, 実空間の BdG 方程式（BCS 平均場）を解きます。不純物まわりのギャップの抑制, 局所状態密度, 不純物準位, 不純物による $T_c$ の低下を調べるためのモードです。

$ Delta_(i j) = -V_(i j) angle.l c_(j arrow.b) c_(i arrow.t) angle.r, quad H_"BdG" = mat(H - mu, Delta; Delta^dagger, -(H - mu)^*) $

$i, j$ はサイトと軌道の番号です。引力を入れたすべての対の $Delta_(i j)$ を独立に決めるので, 不純物のまわりで別の対称性の成分が混ざることも許されます。$mu$ は電子数が `fill` になるように同時に決めます（`mu0` を設定すると固定）。

*設定*

- `imp_cell`, `imp_sites`, `imp_conc`, `imp_seed`, `imp_V`: スーパーセルと不純物（`option=21` と共通）。
- `bdg_V`: オンサイト引力 [eV]（正が引力）。数値なら軌道内, $N_"orb" times N_"orb"$ 行列なら軌道間も指定できます。`None` にするとギャップを `gap_sym` / `delta0` の形に固定し, 自己無撞着計算をしません。
- `bdg_Vbond`, `bdg_bonds`: ボンド上の引力 [eV] とそのボンド（格子ベクトル, 逆向きは自動で追加）。$d$ 波や $p$ 波には最近接, $s plus.minus$（`gap_sym=2`）には `[[1,1,0],[1,-1,0]]` が必要です。
- `gap_sym`, `delta0`: ギャップの初期値（固定する場合はその値）。
- `bdg_temps`: 温度 [K] のリスト。低温から順に解き, 正常状態になった時点で止まります。`None` なら `tempK`。
- `bdg_gap_file`, `bdg_gap_max`: `gap_sym` の代わりに使う Eliashberg のギャップ（拡張子なし）と, フェルミ面上での最大値 [eV]。
- `bdg_eps`, `bdg_itemax`: 収束条件（全ボンドのギャップと電子数）と反復の上限。
- `bdg_ewin`, `bdg_eta`: スペクトルのエネルギー範囲 $plus.minus$`bdg_ewin` と幅 [eV]。`None` ならギャップの 6 倍と 0.1 倍。

*出力*（空間分布とスペクトルは最低温度のもの）

- `bdg_temp.dat`: 温度ごとの平均・最小ギャップ, $mu$, 電子数。
- `bdg_gap.dat`: サイトごとのギャップ, 電子数, $E=0$ の局所状態密度, 各ボンドのギャップ。「ギャップ」は初期値と同じ対称性の成分で, 最も強い対の $|Delta_(i j)|$ に規格化しています（最近接 $d$ 波なら $Delta(bold(k)) = 2 Delta (cos k_x - cos k_y)$ の $Delta$）。
- `bdg_dos.dat`, `bdg_levels.dat`: 状態密度と, 低エネルギー準位（広がっているサイト数と不純物サイト上の重み）。
- `bdg_impurity.npz`, `bdg_impurity.png`, `bdg_spectrum.png`: 全データ, 図, 展開したスペクトル関数。

#detail[
行列の次元は $2 N_"cell" N_"orb"$ で, 計算時間はその 3 乗に比例します。スーパーセルの準位間隔（およそ $2 pi planck.reduce v_F$ をセルの長さで割った値）がギャップより十分小さくないと結果はサイズに依存します。`imp_cell` を変えて確認してください。スピンに依存しない $H$（SOC, 磁場, 磁性不純物なし）と直交基底（`ftype` 0〜2）に限ります。乱数配置の平均は取らないので, `imp_seed` を変えて実行してください。
]

= カラープロット設定（`color_option`）

`option=0, 2, 3` では, バンド図やフェルミ面の各点に色をつけることができます。そのモードで使えない値（例: `option=2` で `color_option=3`）を指定するとエラーで止まります。

#table(
  columns: (auto, 1fr),
  [*color_option*], [*意味*],
  [0], [色なし（黒単色）],
  [1], [`olist` で指定した軌道成分を RGB（赤・緑・青）の混色で表示します。],
  [2], [電子の群速度 $|bold(v)(bold(k))|$ の大きさを色で表示します。],
  [3], [（`option=3` 限定）Eilenberger ペアリングギャップ $"Re"[phi(bold(k))]$ の符号・大きさを表示します（`gap_sym`/`delta0`, または `eil_gap_orbital`/`eil_gap_file` を使用）。],
)

`color_option=1` を使う場合は, `olist` で軌道番号を `[R成分, G成分, B成分]` のように指定します。複数の軌道を同じ色にまとめたいときは, 入れ子のリストにします。

```python
olist = [[0, 3], [1, 4], [2, 5]]
# 軌道 0 と 3 を赤 (R), 軌道 1 と 4 を緑 (G), 軌道 2 と 5 を青 (B) に対応させます
```

= 各種パラメータの詳細説明

以下では, `main.py` の上部に書かれているすべてのパラメータについて, 役割や設定の目安を説明します。

== 基本設定

- `fname` （文字列）: 入力ファイルまたはディレクトリのパスを指定します（`ftype` によって指定方法が異なります。`ftype=1` は拡張子込みのファイル名, `ftype=2` は `_hr.dat` を除いた名前, `ftype=0, 4` はディレクトリ名）。

- `ftype` （整数）: 入力ハミルトニアンのファイル形式を選びます（詳しくは「入力ファイルについて」をご覧ください）。

- `brav` （整数）: ブラベー格子の種類を選びます（詳しくは「ブラベー格子の設定」をご覧ください）。

- `sw_soc` （bool）: スピン軌道相互作用を考慮するかどうかを切り替えます（`True` で有効）。

- `inv_tol` （実数, 既定値 $3 times 10^(-2)$）: 空間反転対称性を判定するときの許容誤差です（`option=15, 16, 23` で使います）。第一原理計算から作った模型には数 % 程度の数値誤差が含まれるため, 既定値は少し緩めに設定されています。対称性の判定で弾かれる場合はこの値を大きくしてください（大きな値にした場合は, 出力される残差を確認したうえで結果を使ってください）。

== メッシュ設定

- `Nx, Ny, Nz` （整数）: 第一ブリルアンゾーン内の $bold(k)$ 点メッシュ数です。フェルミ面積分や FFT（FLEX, Eliashberg, `chi`）の計算で使います。2 次元系では `Nz=1` にしてください。FLEX や Eliashberg では FFT を高速にするため 2 のべき乗（32, 64 など）にするのがおすすめです。メモリ消費量は $N_x N_y N_z dot N_w dot N_"orb"^2$ に比例して増えます。

- `Nw` （整数）: 松原周波数の点数（`option=12, 13, 14, 15, 16, 23` で `freq_grid='matsubara'` のとき）または実周波数の点数（`option=1, 4` など）です。既定の `freq_grid='ir'` では使われません。低温ほど大きな値が必要になります（目安: 256〜1024。選び方は `option=14` の節をご覧ください）。

- `kmesh` （整数）: バンド図やスペクトルを対称線に沿って描くときの $bold(k)$ 点の数です。大きいほど曲線が滑らかになります（目安: 200〜500 程度）。

== 格子定数

- `abc` （リスト, 単位: Å）: 単位胞の格子定数 $a, b, c$ です。電子の速度 $v$ や対称線の長さの計算に使います。Wannier90 を使う場合は, `.win` / `.wout` ファイルの値に合わせて設定してください。

- `alpha_beta_gamma` （リスト, 単位: 度）: 格子の角度 $alpha, beta, gamma$ です。直方晶・立方晶では `[90., 90., 90.]` になります。

== 温度・化学ポテンシャル

- `tempK` （実数, 単位: K）: 計算温度をケルビン（K）で指定します。プログラム内部では $T = k_B$ `tempK`（eV 単位）に変換されます。

- `temp` （実数, 単位: eV）: 温度をエネルギー単位（$k_B T$, eV）で直接指定したいときに使います。`tempK` と両方書いた場合は `temp` が優先されます。

- `fill` （実数）: 単位胞あたりの電子の入り具合（バンドフィリング）です。設定した `fill` になるように化学ポテンシャル $mu$ が自動計算されます。0 から軌道数 `no` までの値を取ります（`fill = no` で満杯）。電子数との対応は `sw_soc` の有無で変わるのでご注意ください。
  - *SOC なし (`sw_soc=False`)*: スピンが別々に数えられていないため, `fill` は *スピン 1 種類あたりの電子数* になります。例えば 3 軌道モデルなら `fill=3` で満杯（全電子数は 6 個）, `fill=1.5` で半分埋まった状態（half-filled）です。
  - *SOC あり (`sw_soc=True`)*: ハミルトニアンがすでに両方のスピンを含んでいる（`no = 2 N_"orb"`）ため, `fill` は *1 単位胞あたりの全電子数* そのものになります。3 軌道モデル（`no=6`）なら `fill=6` で満杯, `fill=3` で half-filled です。

- `mu0` （実数, 単位: eV）: 化学ポテンシャル $mu$ を自動計算せず, 決まった値を直接使いたい場合に指定します。

== エネルギー範囲・収束パラメータ

- `Emin, Emax` （実数, 単位: eV）: 状態密度（DOS）やスペクトルを計算するときのエネルギー範囲の下限と上限です。

- `delta` （実数, 単位: eV）: スペクトルや状態密度のグラフを滑らかにするための幅（ブロードニング）です。大きすぎると細かいピークがつぶれ, 小さすぎるとグラフがギザギザ（数値ノイズ）になります。まずは `0.01〜0.05` eV 程度から試すのがおすすめです。
  #detail[数学的にはグリーン関数の虚部に加える微小量 $delta$ で, デルタ関数を有限幅のローレンツ型に広げる役割があります。]

- `Ecut` （実数, 単位: eV）: `option=9, 11` で $bold(q)$ 空間の感受率マップを描くときのエネルギー $omega_0$ です。フェルミ面上の揺らぎを見るときは `0.0` 付近に設定します。

- `delta0` （実数 または 長さ `Norb` のリスト, 単位: eV）: `option=12, 13, 27` の超伝導計算で使う初期ギャップの大きさです（物理的には超伝導ギャップサイズに対応し, 目安は $10^(-3) - 10^(-2)$ eV ≒ 1〜10 meV です）。
  - *実数を指定した場合*: 全バンド共通のギャップとして使われます。`0` にすると正常状態と同じになります。
  - *リストを指定した場合*（例: `delta0=[0., 0.2, 0.3, -0.1, 0.]`）: バンドごとに大きさと符号を個別に指定できます。正と負を混ぜることで $s^plus.minus$ 波のような符号反転ギャップも表現できます。

== 伝導計算パラメータ

ボルツマン輸送計算（`option=5`）や光学伝導計算（`option=6`）で使う緩和時間・メッシュ収束のパラメータです。

- *`tau_mode`* （文字列, 既定値 `'const'`）: `option=5` で使う緩和時間 $tau$ のモデルを選びます。
  #table(
    columns: (auto, 1fr),
    [*値*], [*モデルの内容*],
    [`'const'`], [定数 `tau_const` を使います（$bold(k)$ やバンドに依存しません）。],
    [`'epa'`], [電子フォノン平均結合（Samsonidze–Kozinsky の EPA）から $tau(bold(k))$ を求めます（`epa_file` が必要）。$R_H(T)$ やシートごとの移動度の違いを議論したいときに使います。],
    [`'e2'`], [フェルミ液体型の散乱率 $1\/tau prop (epsilon-mu)^2 + (pi k_B T)^2$ を使います（フェルミ準位で `tau_const` に規格化）。],
    [`'dos'`], [終状態の状態密度に比例する散乱率 $tau(epsilon) = tau_"const" D(mu)\/D(epsilon)$ を使います。],
    [`'flex'`], [同じ温度で事前に計算した FLEX 自己エネルギー（`self_en_wannier.npz`）から準粒子寿命を求めます（`fill` や `tau_const` は使わず, FLEX 側の $mu$ を使います）。],
  )
  ※ 実行時にはフェルミ面平均 $⟨ tau ⟩$, フェルミ窓での範囲, および $⟨ tau^2 ⟩ \/ ⟨ tau ⟩^2$（定数 $tau$ からのずれの目安）が出力されます。
  #detail[
    `'flex'` モードでは, 軌道表示の行列 $Sigma(bold(k), i omega_n)$ を FLEX を解いた $bold(k)$ メッシュ上で Padé 接続し, 実エネルギー格子上の $Sigma^R(bold(k), epsilon)$ を輸送の $bold(k)$ メッシュへ多重線形補間してバンドに射影します。そこから $Z = [1 - partial "Re" Sigma^R \/ partial epsilon]^(-1)$, $epsilon^* = Z(xi + "Re" Sigma^R(0))$, $Gamma = -"Im" Sigma^R(epsilon^*)$ を求め, 準粒子エネルギー $epsilon^*$, 速度 $Z v$, 寿命 $tau^* = hbar \/ (2 Z Gamma)$ を使います（電流バーテックス補正は含みません）。
  ]

- *`tau_const`* （実数, 単位: fs）: `tau_mode='const'` で使う一定の緩和時間 $tau$ です（`'e2'`, `'dos'` ではフェルミ準位での値）。金属では 1〜100 fs 程度が目安です。`'epa'`, `'flex'` では使われません。なお, ホール係数 $R_H$ は $tau^2 \/ tau^2$ で相殺するため, `tau_mode='const'` のときは $tau$ の値に依存せず純粋なバンド構造由来の量になります。

- *`epa_file`* （文字列 または `None`）: `tau_mode='epa'` のときに読み込む `epa.x`（`job='egrid'`）の出力ファイルパスです。ハミルトニアンのエネルギー基準は QE 計算と同じ（フェルミ準位を 0 にずらしていないもの）にしておく必要があります。
  #detail[散乱率は EPA の原著者による BoltzTraP 実装（`epa_calc`）と同じ形で評価します: $|g|^2$ はエネルギー区間ごとに一定, 終状態の状態密度 $rho(epsilon plus.minus omega)$ は輸送の k メッシュから作った細かい DOS を補間, ギャップ中央より下を価電子帯・上を伝導帯の格子に割り当て, 格子の外の状態は端の区間を使い, $tau lt.eq 1$ ns。区間の端 `edge` は QE 計算の絶対エネルギー（VBM/CBM）なので, Wannier ハミルトニアンのエネルギーも同じ基準である必要があります。]

- *`epa_pair_file`* （文字列 または `None`, 既定値 `None`）: 線形 Eliashberg 方程式（`option=15`, SOC なし）に `epa.x` 出力から作ったフォノン媒介の引力を追加します（スピン・電荷揺らぎに上乗せされ, 等方的な $s$ 波成分にのみ効きます）。倍率は `epa_pair_scale`（既定値 `1.0`）で調整できます。
  #detail[相互作用は遅延のある密度--密度型 $W(i nu) = -(1\/eta) sum_nu ⟨ g_nu^2 ⟩_"FS" 2 omega_nu \/(nu^2 + omega_nu^2)$ で, 各サイト内の全軌道に等しく働く局所的なもの（$U = U' = W, J = 0$）です。フェルミ面平均した等方的な結合が EPA の $lambda = 2 N_F sum_nu ⟨ g_nu^2 ⟩ \/ omega_nu$ に一致するよう規格化しています。フォノンの自己エネルギー（質量繰り込み $1+lambda$）は含まないため, フォノンの寄与はやや大きめに出ます。フェルミ面が EPA の 2 つの格子にまたがる場合は警告が出ます。]

- *`flex_gamma_imp`* （実数, 単位: eV, 既定値 `0`）: `tau_mode='flex'` で $-"Im" Sigma^R$ に加える不純物散乱 $Gamma_"imp"$ です。低温で FLEX の散乱が小さくなりすぎるときの残留抵抗として使います。

- *`flex_npade`* （整数, 既定値 `40`）: `tau_mode='flex'` の Padé 接続に使う松原周波数の最大点数です。既定の IR 基底で解いた $Sigma$ を使う場合は `ir_eps=1e-14` 程度をおすすめします（詳しくは `option=14` の「周波数格子」をご覧ください）。

- *`hall_mesh_list`* （リスト または `None`, 既定値 `None`）: `option=5` でホール係数の $bold(k)$ メッシュ収束を確認するためのリストです（例: `[20, 30, 40]` や `[(20,20,10), (30,30,15)]`）。ホール伝導度 $sigma^((1))$ は粗いメッシュで符号ごと誤りやすいため, 新しい物質では一度このスイープで確認することをおすすめします。

- *`sw_tdf`* （bool）: `True` にすると, 先に輸送分布関数（TDF）を計算してからエネルギー積分を行います（エネルギーに依存する緩和時間を扱う場合に有効です）。

※ 伝導モード（`option=5, 6`）のスピン縮退因子 $g_s$ は `sw_soc` に従って自動設定されます（`sw_soc=False` なら $g_s=2$, `sw_soc=True` なら $g_s=1$）。

== 軌道・相互作用パラメータ

- *`olist`* （リスト）: カラープロット（`color_option=1`）で RGB に割り当てる軌道番号のリストです（詳しくは「カラープロット設定」をご覧ください）。

- *`U`* （実数, 単位: eV）: オンサイトクーロン斥力（ハバード $U$）です。RPA や FLEX の計算で使う基本パラメータです。

- *`J`* （実数, 単位: eV）: オンサイトフント結合定数です。軌道間クーロン相互作用は金森の関係式 $U' = U - 2J$ から自動で設定されます。

- *`orb_dep`* （bool, 既定値 `False`）: 軌道ごとに異なる相互作用行列 `Umat`, `Jmat` を使う場合に `True` にします（`False` のときは全軌道で一定の `U`, `J` を使います）。
  - `Umat` の対角成分が軌道内 $U_(i i)$, 非対角成分が軌道間 $U'_(i j)$ です（$U' = U - 2J$ は自動適用されません）。
  - 同じ軌道数のサイトが複数ある模型では, 1 サイト分の行列を与えると各サイトに自動で複製されます（例: Fe-5 軌道の行列を 2-Fe・10 軌道模型へ適用）。

- *`UJ_material`* （文字列 または `None`, 既定値 `None`）: `orb_dep=True` のとき, `Umat`/`Jmat` を手書きする代わりに保存済みの cRPA パラメータセットを `UJ_dir`（既定 `'UJ'`）から読み込みます。
  - 同梱セット: `'FeSe'`, `'FeTe'`, `'LiFeAs'`, `'BaFe2As2'`, `'LaFeAsO'`, `'LaFeAsOnakamura'`（Fe-$d$ 5 軌道用。ハミルトニアンの軌道順と一致している必要があります。論文等で使う際は各ファイルの `source`/`doi` を引用してください）。

- *`chiolist`, `site`* （整数配列, 既定は未定義）: 感受率 $chi$ を計算する軌道対（1 始まり）とサイト番号のリストです。未定義のときは `site_prof` から全軌道の組が自動生成されます。自分で与える場合は, 対 $(a, b)$ を入れたら逆順の $(b, a)$ も入れ, 同じ対を 2 度並べないでください。
  #detail[
    松原周波数の $chi_0$ は対称性 $chi_(a b, c d) = chi^*_(d c, b a)$ を使って独立な成分だけを計算するため, 逆順の対が必要です。この条件を満たさないと, SOC なしの RPA・FLEX・Eliashberg は `get_chi_map: missing reversed orbital pair`（逆順の対が無い）または `get_chi_map: duplicate orbital pair`（重複）の `FortranError` で止まります。

    $d$-$p$ 模型や周期アンダーソン模型のように相互作用が一部の軌道（$d$, $f$ など）にだけある場合は, 相関軌道の組だけを並べると計算を大幅に小さくできます（$Sigma$ と $Delta$ は相関軌道にのみ現れます）。SOC ありの場合は全スピンの組（相関軌道 $n$ 個なら $4 n^2$ 組）を含めてください。また, FLEX の $Sigma$ の静的部分が $epsilon_d - epsilon_p$ を実質的に動かすため, 二重計上の扱いにご注意ください。
  ]

- *`m_diis_num`* （整数, 既定値 `5`）: FLEX（`option=14`）や非線形 Eliashberg（`option=23`）で収束を速める DIIS 混合の履歴数です（$1$ で線形混合）。大きくすると収束が速くなる一方, メモリ消費が増えます。

== ギャップ関数の対称性（`gap_sym`）

Eliashberg 方程式（`option=15, 23`）の初期ギャップや, 超伝導状態計算（`option=12, 13, 24〜27`）で使うギャップ形状を指定します。

#table(
  columns: (auto, 1fr),
  [*gap_sym*], [*対称性*],
  [0], [$s$ 波（すべての $bold(k)$ で正）],
  [1], [$d_(x^2-y^2)$ 波（$cos k_x - cos k_y$ 型）],
  [2], [$s^plus.minus$ 波（ネスティングベクトルを挟んで符号反転）],
  [3], [$d_(x y)$ 波（$sin k_x sin k_y$ 型）],
  [4], [$d_(x z)$ 波（$sin k_x sin k_z$ 型）],
  [5], [$d_(y z)$ 波（$sin k_y sin k_z$ 型）],
  [6], [$d + i d$（カイラル複素: index 1 $+ i dot$ index 3）],
  [7], [$d_(x z) + i d_(y z)$（カイラル複素: index 4 $+ i dot$ index 5。$k_z=0$ 面全体に水平ライン節を持ちます）],
  [-1], [$p_x$ 波],
  [-2], [$p_y$ 波],
  [-3], [$p + i p$（カイラル複素: $p_x + i p_y$）],
)

※ `6, 7, -3` のカイラル（複素）対称性は Eilenberger モード（`option=24〜26`）専用です。実数のカーネルを使う線形 Eliashberg（`option=15`）の初期値には直接使えないため, 対応する実数の相方（例: $p_x$ と $p_y$）を別々に解いてから組み合わせてください。

形状因子は模型の格子ベクトルから自動で作られるため, fcc・bcc・六方晶などでも正しい結晶対称性を保ちます。鉄系の $s^plus.minus$（`gap_sym=2`）では, 符号を反転させるボンド長を `gap_rcut` [Å] で指定できます（例: 結晶軸 $a$）。2-Fe セルのように反転操作でサイトが入れ替わる多サイト模型では, 軌道基底のギャップ（`eil_gap_orbital` / `eil_gap_file`）を使ってください。

#detail[
$cos(2 pi k_x)$ などの簡約座標で書いた形では, これらの調和関数がラベル通りの対称性を持つのは正方晶・直交系の 1 サイト格子だけです。fcc・bcc・六方晶のセルでは $cos(2 pi k_x) - cos(2 pi k_y)$ は周期的ではあっても $B_(1g)$ *ではなく*, 結晶のデカルト $C_(4z)$ で符号が反転しません。そこで形状因子は, 模型の R シェル上の*デカルト格子調和関数*として構成しています。

$ phi_Gamma (bold(k)) = sum_(bold(R) in "shell") K_Gamma (hat(bold(R))) e^(i bold(k) dot bold(R)), quad bold(R)_"cart" = bold(n) dot "avec" $

ここで $K_Gamma$ は各隣接方向について評価したデカルトの調和関数（$hat(n)_x^2 - hat(n)_y^2$, $hat(n)_x hat(n)_y$, $hat(n)_x$ など）です。*軸の分解は一切不要*である点に注意してください。位相 $bold(k) dot bold(R) = 2 pi bold(k)_"frac" dot bold(n)$ は基底に依らないため, デカルト幾何が必要なのはシェルの*係数*だけです。したがってギャップのために `sw_dec_axis` を使う必要はなく, BZ 和や FFT が前提とする $bold(k)$ メッシュの周期性もそのまま保たれます（$bold(R)$ は真の格子ベクトルなので $phi(bold(k)+bold(G)) = phi(bold(k))$ が構成上成立します）。

模型の $bold(R)$ 集合が指定した対称性を担えない場合は, 警告を出して簡約座標の形状因子にフォールバックします。

$s^plus.minus$（`gap_sym=2`）だけは例外で, シェルを対称性からは決められません。$A_(1g)$ はどのシェルも担うため $K_Gamma$ で選別できず, 既定では*簡約座標*で書いたシードパターン $(1, plus.minus 1, 0)$ の長さを代用しています。この代用は基底に依存し, 中心格子では $(1,1,0)$ がデカルトの $[110]$ ではないためカットオフが膨らんで遠方のシェルが選ばれます（$"KFe"_2"As"_2$: 2-Fe セルで $4a$, 1-Fe セルで $2 sqrt(2) a_"Fe"$。どちらも $Gamma$ とゾーンコーナーのポケットの間で符号が変わりません）。どのボンドに符号反転を置くかは対称性ではなく物理の選択なので, シェルの $|bold(R)|$ は `gap_rcut`（`main.py`）で [Å] 単位で明示できます。鉄系では結晶軸 $a$（$"KFe"_2"As"_2$ なら 3.825 Å）が $s^plus.minus$ のシェルで, この 1 つの値で 2-Fe セル（面内第 1 シェル）と 1-Fe セル（第 2 = 対角シェル）の両方が同じ $2 cos(k'_x a_"Fe") cos(k'_y a_"Fe")$ になります。実際に使われたシェルの $|bold(R)|$ はログに出力されます。

注意点が 2 つあります。カイラルな組は 2 つの相方で同じシェルを共有する必要があります（そうしないと, 両者を混ぜる回転に対して $|phi|$ が不変になりません。六方晶の $E_(2g)$ は相方ごとに別シェルを使うと 77% ずれます）。これはコード側で自動的に処理します。もう一つは*多サイト*セルで, ペアリングのボンドは $bold(R)$ ではなく $bold(R) + bold(tau)_j - bold(tau)_i$ なので, サブ格子の位相が依然として欠けます。鉄系の 2-Fe セルのように反転がサイトを入れ替える模型では, 軌道基底のルート（`eil_gap_orbital` / `eil_gap_file` と Nagai–Nakamura のバンド射影）を使ってください。
]

== $bold(k)$ 空間の設定

#table(
  columns: (auto, auto, 1fr),
  [*変数*], [*型 / 既定値*], [*説明*],
  [`kz`], [実数 / `0.0`], [`option=2`（2D フェルミ面）で切り出す $k_z$ 断面の位置です（$0$ が $Gamma$ 点面, $0.5$ がゾーン境界面）。],
  [`kscale`], [リスト / `[1,1,1]`], [`option=3`（3D フェルミ面）の各軸の表示倍率です（例: `[1.0, 1.0, 0.5]` で $k_z$ を半分に圧縮）。既定値 `[1,1,1]` のときのみ第一 BZ 内に折り畳まれます。],
  [`k_sets`], [リスト / 自動], [バンド図などの対称線の端点座標（規格化単位 $0〜1$）です。例: `[[0,0,0],[0.5,0,0],[0.5,0.5,0]]`。],
  [`xlabel`], [リスト / 自動], [`k_sets` に対応する各点のラベルです。例: `[r'$\Gamma$', 'X', 'M']`。],
  [`at_point`], [リスト], [`option=8, 13` で感受率を計算する特定の $bold(q)$ 点（規格化単位）です。],
)

== スイッチ類

#table(
  columns: (auto, auto, 1fr),
  [*変数*], [*既定値*], [*説明*],
  [`sw_unit`], [`True`], [`True` で国際単位系（SI / eV）の物理単位を出力します。`False` にすると $hbar = k_upright(B) = e = 1$ の無次元単位系になります。],
  [`sw_omega`], [`False`], [`option=11` の周波数軸（`True`: 実周波数, `False`: 松原周波数）, および `option=9, 11` の描画成分（`True`: 虚部, `False`: 実部の絶対値）を切り替えます。],
  [`sw_self`], [`False`], [`option=4, 15, 23` で FLEX 自己エネルギーを取り込む場合に `True` にします。],
  [`sw_out_self`], [`False`], [`True` にすると計算した自己エネルギー（`self_en.npz`, `self_en_wannier.npz`）やギャップ（`gap.npy`, `gap_wannier.npz`）をファイルに保存します。],
  [`sw_in_self`], [`False`], [`True` にすると前回の `sigma.bin` を初期値として読み込みます（継続計算用）。],
  [`sigma_in_scale`], [`1.0`], [`sw_in_self=True` で読み込んだ $Sigma$ に掛ける倍率です。$U$ アニーリングでは $(U_"new"\/U_"old")^2$ を目安にします。],
  [`sw_from_file`], [`False`], [`sw_self=True` と併用すると, `self_en.npz` を読み込んで FLEX 計算をスキップし, 直接 Eliashberg 計算を行います。],
  [`sw_check_only`], [`False`], [`option=23`（非線形 Eliashberg）専用です。`True` にすると線形段階（Stoner 因子と $lambda_"eliash"$）の判定だけで終了します。],
  [`sw_rescale_flex`], [`True`], [`option=14` で反復中に Stoner 因子が 1 に達したとき, $chi_0$ を抑えて発散を防ぐ安全スイッチです（収束解にはバイアスを残しません）。],
  [`freq_grid`], [`'ir'`], [FLEX / Eliashberg（`option=14, 15, 16, 23`）の周波数格子です。既定は高速な `'ir'`, 等間隔格子を使う場合は `'matsubara'` にします。],
  [`ir_wmax` / `ir_eps`], [`None` / `1e-8`], [IR 基底のエネルギー上限（`None` で $2 max|epsilon_bold(k)-mu|$）と精度です。Padé 接続を使う場合は `ir_eps=1e-14` 程度を推奨します。],
  [`sw_chi0_tail`], [`True`], [`matsubara` 格子で $chi_0$ の打ち切り誤差を $O(1\/N_w^2)$ に改善します（SOC なし経路のみ, IR 基底では無視されます）。],
  [`sw_dec_axis`], [`False`], [バンド図（`option=0`）とフェルミ面（`option=2, 3`）専用の描画機能です。体心格子（122 セルなど）を慣用直交軸へ展開（unfold）して比較しやすくします。],
)

※ 対称性なし Eliashberg（`sw_nosym`, `zeeman_h`, `fflo_q`, `nosym_arnoldi_m`）は `option=15` の節を, 不純物スーパーセル（`imp_cell`, `imp_sites`, `imp_conc`, `imp_seed`, `imp_V`）は `option=21` の節をご覧ください。

#detail[
  *`sw_dec_axis=True` の制約*: `brav=1,2,6,7` では変換後の $bold(R)$ が半整数成分を持つため, $H(bold(k))$ が分解後の簡約座標 $bold(k)$ について周期的でなくなります。そのため BZ 和・FFT 畳み込み・既約 wedge の折り畳み・セル体積（$det("avec")$）はすべて無効になり, 描画系の `option=0, 2, 3` 以外ではエラーで停止します（`option=0` の自動対称線は単純直交軸で作り直されますが, `k_sets` を手動指定した場合は分解後の軸で与える必要があります）。六方晶・三方晶は整数の直交格子に載せられません。
]

=== Eilenberger パラメータ（option=24, 25, 26）

準古典 Eilenberger ソルバで使うパラメータです。

*3 モード共通:*

#table(
  columns: (auto, auto, 1fr),
  [*変数*], [*型 / 既定値*], [*説明*],
  [`eil_coupling`], [float / `0.3`], [無次元のペアリング結合定数 $lambda$（$⟨ |phi|^2 ⟩_"FS" = 1$）です。大きいほど $T_c$ が高くなります。],
  [`eil_wc`], [float / `0.5`], [松原周波数のカットオフエネルギー [eV] です。$T_c$ のエネルギースケールを決めます。],
  [`eil_fs_kind`], [str / `None`], [フェルミ面の種類です。`None`（等方シリンダー）, モデル FS（`'iso'`, `'ellipse'`, `'tb'`, 3D は `'cyl'`, `'sphere'`, `'spheroid'`）, 実バンド（`'wannier'`）から選びます。],
  [`eil_fs_params`], [tuple], [モデル FS のパラメータです（楕円の質量 $(m_x, m_y)$, `'tb'` のホッピング, `'cyl'` の $(t, t_z)$, `'spheroid'` の $(m_x, m_y, m_z)$）。],
  [`eil_fs_nkz`], [int / `1`], [`'wannier'` や 3D モデル FS で積む $k_z$ スライス数です。$1$ は擬 2D（$k_z=0$ のみ）, 3D や $k_z$ 依存ギャップ（水平ライン節）では $16$ 以上を指定してください。],
  [`eil_fs_traj`], [`None`/int/tuple], [渦・格子計算で軌道を間引いて高速化します。`None` で全点, `(48, 4, 8)` などで計算量を 1/10 以下に抑えられます。`eil_fs_kind` を指定したとき（モデル FS, Wannier FS）に効き, d-vector 渦にも使えます（表面計算では使いません）。],
  [`eil_pair_gauge`], [`'trs'`], [バンドギャップ射影のゲージです。`'trs'`（スピンなし）, `'soc'`（スピン込み）, `'diag'`（比較用・旧実装）から選びます。],
  [`eil_spin_order`], [`'block'`], [`eil_pair_gauge='soc'` のときの軌道配列順です（`'block'`: 全 up の後に全 down, `'interleave'`: 軌道ごとに up/down 交互）。],
  [`eil_imp_gamma`], [float / `0.0`], [非磁性不純物の散乱率 $Gamma$ [eV] です（`0` でクリーン極限）。],
  [`eil_imp_c`], [float / `1e8`], [T 行列の散乱パラメータ $cot delta_0$ です（大きい値で Born 極限, `0` でユニタリ極限）。],
  [`eil_fs_width`], [float / `5e-3`], [フェルミ面のガウス幅 [eV] です。],
  [`eil_zeeman`], [float / `0.0`], [Zeeman（Maki）磁場 [eV] です（表面 ZEBS や渦コア状態のスピン分裂, 周期格子の Pauli 対破壊に使います）。],
)

*一様（option=24）・表面（option=25）:*

#table(
  columns: (auto, auto, 1fr),
  [*変数*], [*型 / 既定値*], [*説明*],
  [`eil_method`], [`'normalization'`], [（option=24）$(g, f)$ の計算ルートです。高速な `'normalization'` と, 非一様版と揃えた `'riccati'` があります。],
  [`eil_find_tc` 等], [`False`], [（option=24）`eil_find_tc`, `eil_imp_sweep`（＋ `eil_imp_list`）, `eil_pauli`, `eil_fflo`, `eil_spin`, `eil_lambda`, `eil_fs`, `eil_free_energy` の各サブモードフラグです。],
  [`eil_surf_beta`], [float / `0.7854`], [（option=25）表面の方位角 [rad] です（$0 = [100]$, $pi\/4 approx 0.785 = [110]$）。],
  [`eil_surf_dvector`], [bool / `False`], [（option=25）自己無撞着なトリプレット d-vector の表面テクスチャを計算します。],
  [`eil_dvec_subratio`], [float / `0.9`], [d-vector テクスチャにおける副成分と主成分の結合比です（$tilde 0.85$ がバルクの閾値）。],
  [`eil_ldos`], [bool / `True`], [（option=25, 26）実周波数での表面または渦コアの局所状態密度（LDOS）も計算します。],
)

*渦・渦格子（option=26）:*

#table(
  columns: (auto, auto, 1fr),
  [*変数*], [*型 / 既定値*], [*説明*],
  [`eil_field`], [float / `0.0`], [磁場 $B\/H_(c 2)$ です。`0` で孤立渦, `> 0` で Doppler シフト付きの円形セル渦格子になります。],
  [`eil_field_list`], [list / `None`], [周期格子（`eil_vort_lattice_sc=True`）で走査する $B\/H_(c 2)$ のリストです（例: `[0.04, 0.08, 0.16, 0.32]`）。],
  [`eil_lattice`], [`'square'`], [周期格子の形状を `'square'`（正方）または `'triangular'`（三角）から選びます。],
  [`eil_kappa`], [float / `100.0`], [Ginzburg–Landau パラメータ $kappa = lambda\/xi$ です（$gt.eq 10^3$ で遮蔽なしの極端第 II 種, 有限値で遮蔽効果を含めます）。],
  [`eil_nvortex`], [int / `1`], [周期格子の計算セルあたりの磁束量子数です。],
  [`eil_vort_lxi` / `ngrid`], [`8.0` / `81`], [孤立渦セルの半幅（$xi$ 単位）と 2D グリッド点数です。],
  [`eil_vort_current` 等], [`False`], [サブモードフラグ: `eil_vort_current`（超流動電流）, `eil_vort_field` / `eil_vort_maxwell`（有限 $kappa$ の磁場・ベクトルポテンシャル）, `eil_vort_dvector`（d-vector 渦）。],
  [`eil_vort_lattice_sc`], [bool / `False`], [真の周期的磁気 Bloch 渦格子を自己無撞着に解きます（`eil_vort_scA=True` でベクトルポテンシャル $bold(A)$ も自己無撞着化）。],
  [`eil_vort_chiral`], [bool / `False`], [孤立カイラル渦（`eil_chiral_ell=1` で $p+i p$, `2` で $d+i d$）を複素スピン行列ソルバで計算します（巻き数は `eil_chiral_m`, スピン方向は `eil_chiral_dvec`）。],
  [`eil_field_dir`], [`None`], [磁場・渦糸の向き（例: `(0,0,1)` で $c$ 軸, `(1,0,0)` で面内）です。$c$ 軸以外では 3D フェルミ面が必要です。],
  [`eil_vort_tilt`], [float / `0.0`], [$c$ 軸からの磁場の傾き角 [deg] です（擬 2D 模型用）。],
  [`eil_gap_orbital` / `file`], [`None`], [軌道基底のギャップ行列, または `option=15/23` で保存したギャップファイル（例: `'gap_wannier'`）を読み込んで FS 上の形状因子にします。`eil_gap_iw`（開始インデックス）と `eil_gap_navg`（平均スライス数）で調整できます。],
)

#detail[
  - *`eil_pair_gauge` の注意点*: 正常状態の $H(bold(k))$ に時間反転対称性が必要であり（強磁性超伝導や Haldane 型ホッピングなどは不可）, 破れている場合は警告が出ます。カイラル秩序変数は問題なく扱えます。
  - *`eil_gap_file` の注意点*: ギャップを出力した RPA/FLEX 計算と Eilenberger 計算では, 必ず *同一の Wannier ハミルトニアン*（同じ軌道基底と $bold(R)$/$bold(a)$ 規約）を使ってください。
]

== NMR パラメータ（option=27）

超伝導状態の NMR（Knight shift と $1\/T_1 T$）を計算するためのパラメータです。

#table(
  columns: (auto, auto, 1fr),
  [*変数*], [*型 / 既定値*], [*説明*],
  [`nmr_tc`], [float / `None`], [超伝導転移温度 $T_c$ [eV] です。`None` のときはフェルミ面上の最大ギャップから弱結合見積り $max |Delta|_"FS" \/ 1.764$ を使います。],
  [`nmr_trange`], [list / `[0.05, 1.2]`], [計算する換算温度の範囲 $[T\/T_c "最小", T\/T_c "最大"]$ です。],
  [`nmr_nt`], [int / `24`], [温度スイープの計算点数です。],
  [`nmr_qsize`], [list / `[8, 8, 1]`], [$1\/T_1$ の $bold(q)$ 和に使うメッシュです（`Nx, Ny, Nz` から間引き）。通常は各軸 8〜16 点で十分ですが, 磁気不安定点の近くでは `nmr_qconv=True` で収束を確認してください。],
  [`nmr_qfold`], [bool / `True`], [$bold(q)$ と $-bold(q)$ を折り畳んで計算コストを半分にします。],
  [`nmr_qconv`], [bool / `True`], [スイープ前に `nmr_qsize` とその半分のメッシュで $bold(q)$ 和を比較し, 収束度を表示します。],
  [`nmr_w0`], [float / `None`], [NMR プローブ周波数 $omega_0$ [eV] です。`None` で $0.5 delta$ が使われます（$omega_0 lt.tilde delta << Delta$ が必要です）。],
  [`nmr_hf_A`, `nmr_hf_B`], [float / `1.0`, `0.0`], [Mila–Rice 型の超微細結合形状因子 $A(bold(q)) = A + 2B(cos q_x + cos q_y)$ の係数です。],
  [`nmr_gap_file`], [str / `None`], [`option=15/23` で保存した自己無撞着ギャップ（例: `'gap_wannier'`）を読み込むときに指定します。指定時は `nmr_spsym` も設定してください。],
  [`nmr_gap_extrapolate`], [bool / `True`], [`True` で $Delta(i omega_n) -> Delta(0)$ へ外挿します。`False` の場合は `nmr_gap_iw` から `nmr_gap_navg` 個のスライスを平均します。],
  [`nmr_gap_max`], [float / `None`], [読み込んだギャップを規格化する最大ギャップ値 $Delta(0)$ [eV] です（線形 Eliashberg ギャップでは必須, 非線形ギャップでは `None` でそのまま使用）。],
  [`nmr_spsym`], [bool / `None`], [`None` で `gap_sym` の符号からシングレット/トリプレットを自動判定します。`nmr_gap_file` 使用時は `True`（シングレット）または `False`（トリプレット）を明示してください。],
)

= 典型的な計算フローの例

== フェルミ面とバンドの確認

まずバンド構造とフェルミ面を確認します。

```python
fname, ftype, brav, sw_soc = 'inputs/SomeMaterial', 2, 0, False
option = 0          # バンドプロット
fill = 2.0          # 電子数
abc = [4.0, 4.0, 4.0]
alpha_beta_gamma = [90., 90., 90.]
tempK = 300
```

次にフェルミ面を確認します。

```python
option = 2          # 2次元フェルミ面
color_option = 1    # 軌道成分を色で表示
olist = [0, 1, 2]   # 各軌道をR/G/Bに対応
```

== 超伝導ギャップ関数の計算（RPA 法）

```python
option = 15         # 線形 Eliashberg 方程式
Nx, Ny, Nz, Nw = 32, 32, 1, 512
tempK = 50          # やや低温で計算
fill = 2.0
U, J = 1.0, 0.1
gap_sym = 1         # d_{x^2-y^2} 波で初期化
sw_self = False     # RPA で計算（FLEX 自己エネルギーなし）
sw_out_self = True  # ギャップ関数を出力
```

計算が終わると標準出力に固有値 $lambda$ が表示され, `gap_{ij}.dat` および `gap.npy` にギャップ関数が出力されます。

== FLEX + 線形 Eliashberg

自己エネルギーを繰り込んだより精密な計算の場合は, まず option=14 で FLEX 計算を行い, 次に option=15 を `sw_self=True`, `sw_from_file=True` で実行します。

```python
# ステップ 1: FLEX 自己エネルギー計算
option = 14
sw_out_self = True
m_diis_num = 5

# ステップ 2: 線形 Eliashberg 方程式（FLEX 自己エネルギー込み）
option = 15
sw_self = True
sw_from_file = True
```

== 非線形 Eliashberg 方程式（自己無撞着 SC ループ）

線形 Eliashberg で $lambda approx 1$ となる温度より低温に降ろし, $Delta$ を有限振幅まで成長させる場合は option=23 を使用します。初期 Δ（対称性形状と BCS スケールの振幅）は内部で自動生成されるため, 事前に option=15 を実行して `gap.npy` を用意する必要はありません。

```python
# まず sw_check_only=True で Tc 近傍を確認（非線形ループはスキップ）
option = 23
gap_sym = 1
sw_self = True            # FLEX 自己エネルギー込み
sw_from_file = True
sw_check_only = True
```

$lambda_"eliash" > 1$ となる温度まで降温したら, `sw_check_only=False` にして非線形ループを実行します。

```python
option = 23
sw_self = True            # FLEX 自己エネルギー込み
sw_from_file = True
sw_check_only = False
m_diis_num = 5            # DIIS Pulay 加速 + 振幅方向 Newton 加速
```

低温（$T tilde.equiv T_c \/ 5$）では DIIS 履歴を 5–10 程度にすると収束が速くなります。

== 一様な松原周波数での計算

FLEX と Eliashberg の既定は IR 基底で, 上の例はどれもそのまま IR 基底で計算します（`Nw` は使われません）。`sigma.bin` による継続計算（`sw_in_self`）など一様な松原周波数が必要な場合は, `freq_grid = 'matsubara'` として `Nw` を設定します（選び方は option=14 の節）。

== 超伝導状態の動的スピン感受率

ギャップが開いた状態で $chi_s^"SC"(bold(q), omega)$ を計算し, スピン励起の SC ギャップ依存性を見る場合：

```python
option = 12               # symmetry line 沿いの SC chi スペクトル
delta0 = 1.e-2            # 初期ギャップ振幅 (eV) ≒ 10 meV
gap_sym = 1               # d_{x^2-y^2} 波
U, J = 0.8, 0.1
tempK = 50
```

`option = 13` にすると `at_point` で指定した単一 $bold(q)$ 点での $chi_s^"SC"(omega)$ が得られます。

= AiiDA インターフェース

`examples/aiida/pyrpa_aiida.py` は, pyrpa の計算を AiiDA の `calcfunction` / `workfunction` として実行するサンプルです。各段階の入力・出力とそのつながり（来歴, provenance）が AiiDA のデータベースに記録されます。計算そのものは同じプロセスの中で `libs.plibs` / `libs.flibs` を直接呼んで行うため, computer・code・デーモンの設定は要りません。`main.py` をクラスタに投入する `CalcJob` は未実装です。

== 導入

```bash
pip install aiida-core            # 2.9.4 で動作確認
```

普段の計算環境を変えたくない場合は, MKL 版の numpy/scipy をそのまま使える仮想環境に入れてください。

```bash
python -m venv ~/venvs/pyrpa-aiida --system-site-packages
source ~/venvs/pyrpa-aiida/bin/activate
pip install aiida-core
```

テストと `run_example.py` は既定で一時プロファイル（`SqliteTempBackend`）を使うので, PostgreSQL・RabbitMQ・`verdi presto` は不要です（終了時に何も残りません）。結果を残す場合は `verdi presto` などでプロファイルを作り, `run_example.py --profile NAME` で指定します。

== 提供するステップ

#table(
  columns: (32%, 1fr, 26%),
  align: (left, left, left),
  table.header([*ステップ*], [*内容*], [*主な出力*]),
  [`load_hoppings`], [模型の読み込み（`ftype` は `main.py` と同じ。ディレクトリ形式は `FolderData`, ftype=2 は `_hr.dat` ファイルを `SinglefileData` で渡す）], [`rvec`, `ham_r` (, `S_r`, `avec`, `s_rcut`)],
  [`chemical_potential`], [裸のバンドの化学ポテンシャル（全 $bold(k)$ メッシュ）], [`mu`],
  [`flex_self_energy`], [FLEX 自己エネルギー（`mkself` / SOC では `mkself_soc`）], [`sigma`, `mu_self`, `flex_info`],
  [`rpa_susceptibility`], [$nu = 0$ の $chi_s$, $chi_c$（`sigma` を渡すと FLEX）], [`chi`, `stoner`],
  [`linearized_eliashberg`], [線形 Eliashberg 方程式（RPA / FLEX）], [`lambda_eliash`, `gap`, `gap_wannier`],
  [`flex_eliashberg`], [FLEX → $chi$ → $lambda$ を 1 ステップで実行し, $Sigma$ を保存しない], [上 3 つの結果],
  [`eilenberger_bulk`], [均一系の Eilenberger 方程式（`gap_wannier` を形状因子にできる）], [`result`, `f_avg`],
  [`eilenberger_surface`, \ `eilenberger_vortex`], [表面・渦糸（モデルフェルミ面）], [`profile`, `files`],
)

これらをつないだ workflow として `flex_workflow`（模型 → $mu$ → FLEX）, `eliashberg_workflow`（模型 → $mu$ → [FLEX] → $chi$, $lambda$）, `eliashberg_eilenberger_workflow`（その後 `eilenberger_bulk`）があります。RPA/FLEX のステップには全て `calcfunction` の出力として `runtime`（OpenMP のスレッド数と待ち方, `libfmod` のビルド, numpy の版, git のコミット）が付きます。

配列は pyrpa の配置のまま保存します（$Sigma$, $Delta$ は既約 $bold(k)$ メッシュ上の `[Norb, Norb, Nw, Nk]`）。MLO 基底（ftype=3,4）の扱いは `main.py` と同じです。

格子調和関数を使う場合, `load_hoppings` または workflow に `lattice=orm.Dict({"avec": [[...], [...], [...]], "s_rcut": 4.0})` を渡します。`avec` は原始並進ベクトルを行に並べたもの（angstrom）, `s_rcut` は省略可能な $s_+$-$s_-$ の殻の距離（angstrom）です。格子はホッピングと共に記録され, Eliashberg の初期ギャップと `eilenberger_bulk` の解析的形状因子に使われます。未指定の場合は警告の上で分数座標の式を使います。この式は非直交格子や複数サイトの格子では対称性が正しくない場合があります。他の計算が登録した格子は引き継ぎません。`gap_wannier` を指定した場合はそれが Eilenberger の形状因子になります。

== オプション（`options`）

RPA/FLEX のステップと workflow は省略可能な `options`（`orm.Dict`）を取ります。`main.py` の冒頭で設定する項目に対応し, 既定値は `OPTION_DEFAULTS` にあります。知らないキーはエラーになります。

各ステップはプロセス内ですでに有効な格子に依存せず指定された周波数格子を使い,
終了時や失敗時には以前の格子を復元します。格子はプロセス全体で共有されるため,
同じプロセスの複数スレッドで同時に切り替えてはいけません。

#table(
  columns: (24%, 14%, 1fr),
  align: (left, left, left),
  table.header([*キー*], [*既定値*], [*内容（`main.py` の対応項目）*]),
  [`soc`], [`False`], [スピン軌道相互作用（`sw_soc`）。模型はスピン込みで, U, J・`Umat`・`site_prof` はスピン軌道について解釈します],
  [`slist`, `invs`], [`None`], [スピンのラベル（$plus.minus 1$）と 1 始まりの逆スピン相手。`None` で `main.py` と同じ「全 up の後に全 down」],
  [`site_prof`], [`None`], [サイトごとの軌道数（例: `[5, 5]`）。`None` は全軌道を 1 サイト],
  [`chiolist`, `site`], [`None`], [$chi$ の軌道対（1 始まり）とそのサイト。例えば d 軌道だけに U を置くとき d--d の対だけにすると速くなります],
  [`Umat`, `Jmat`], [`None`], [軌道依存の U, J（`orb_dep`）。1 サイト分を与えると全サイトに複製します（`plibs.expand_UJ_sites`）],
  [`freq_grid`], [`'matsubara'`], [`'ir'` で IR 基底（`freq_grid`）。周波数点の数は基底が決めます],
  [`ir_wmax`, `ir_eps`], [`None`, `1e-8`], [IR 基底の打ち切り（`None` で $2 max|epsilon_bold(k) - mu|$）と精度],
  [`sw_tail`], [`False`], [テイル補正 $chi_0$（`sw_chi0_tail`）。SOC なし・一様格子のみ],
  [`eps`, `pp`, `m_diis`, \ `scf_loop`, `sub_sigma`, \ `sw_rescale`], [`1e-4`, `0.3`, `5`, \ `300`, `1`, \ `False`], [FLEX ループの設定（`flibs.mkself`）],
  [`require_converged`], [`True`], [FLEX が収束しない, または Stoner 因子 $>= 1$ で終わった場合にステップを失敗させる],
  [`store_gap`], [`True`], [`False` で全周波数の $Delta$ を保存せず `gap_wannier` のみ],
  [`store_sigma`], [`True`], [`False` で FLEX 付き `eliashberg_workflow` を `flex_eliashberg` の 1 ステップで実行し $Sigma$ を保存しない],
)

- *FLEX の収束（`flex_info`）.* Fortran の FLEX ループは収束したかどうかを返さないため, その出力ログ（`iter=`, `esterr=`）から反復回数・最後の esterr・収束の可否を記録します。Stoner 因子 $>= 1$ で終わった解は磁気的に不安定な非物理的な不動点で, 不安定性の近くでは反復の初期の振れでそこに落ちることがあるため, 収束とはみなしません。
- *IR 基底の引き継ぎ.* FLEX の $Sigma$ には解いた IR 基底（`ir_wmax`, `ir_eps`）が記録され, それを使う後段のステップは同じ基底を使います（$mu_"self"$ に合わせて打ち切りを選び直すことはしません）。
- *SOC.* $chi$ はスピンのチャンネル `chiszz`, `chispm`, `chisxx`, `chisyy` と `chic` を持ちます（`chis_q` は zz の先頭固有値）。Stoner 因子は出力しません（SOC の $chi_0$ には無く, `main.py` も出しません）。Eliashberg は対角パリティの模型のみで, `sw_tail` とは併用できません。SOC のギャップを `eilenberger_bulk` の形状因子にすることは未対応です。
- *MLO と周波数の打ち切り.* 一様格子では `sw_tail=True` か十分大きな `Nw`, あるいは `freq_grid='ir'` を使ってください（トラブルシューティングの MLO の項）。

== 実行例

`examples/aiida/run_example.py` で主なステップを試せます。

```bash
python examples/aiida/run_example.py --calc flex                      # square.hop: 模型 -> mu -> FLEX
python examples/aiida/run_example.py --calc eliashberg --flex         # FLEX + 線形 Eliashberg
python examples/aiida/run_example.py --calc eliashberg --flex --soc   # SOC（square_2orb_soc.hop, fill = 2）
python examples/aiida/run_example.py --calc eliashberg --flex --mlo-demo   # 2 軌道 MLO 模型, IR 基底
python examples/aiida/run_example.py --calc eliashberg --hop model_hr.dat --ftype 2 \
    --lattice '{"avec": [[4,0,0],[0,4,0],[0,0,6]], "s_rcut": 4.0}'
python examples/aiida/run_example.py --calc eliashberg --hop inputs/Cu --ftype 4 --fill 5.5 \
    --options '{"freq_grid": "ir", "require_converged": true}'   # ecalj job_mlo のディレクトリ
```

`--options` には上の表のキーを JSON で渡します。Python から直接使う場合は次のようになります。

```python
import aiida
from aiida import orm
from aiida.storage.sqlite_temp import SqliteTempBackend
aiida.load_profile(SqliteTempBackend.create_profile('pyrpa'), allow_switch=True)
import pyrpa_aiida as pa          # examples/aiida を sys.path に入れておく

res = pa.eliashberg_workflow(
    hop_file=orm.SinglefileData('inputs/square.hop'), ftype=orm.Int(1), fill=orm.Float(0.45),
    temp=orm.Float(0.02), U=orm.Float(0.3), J=orm.Float(0.0), mesh=orm.List([16, 16, 1]),
    Nw=orm.Int(128), gap_sym=orm.Int(1), use_flex=orm.Bool(True),
    options=orm.Dict({'freq_grid': 'ir', 'store_sigma': False}))
print(res['lambda_eliash'].value, res['flex_info'].get_dict())
```

= トラブルシューティング

計算がうまくいかないときは, まず以下の項目を確認してみてください。

- *化学ポテンシャルが収束しない*: `Nx, Ny, Nz` を大きくするか, `tempK` を少し上げてみてください。

- *スペクトルや DOS にギザギザ（ノイズ）が多い*: ブロードニング幅 `delta` を少し大きくするか, メッシュ `Nx, Ny, Nz`・`Nw` を増やしてみてください。

- *バンド図がおかしい*: `brav`（格子の種類）の設定が模型と合っているか確認してください。特に Quantum ESPRESSO との連携では `brav=1`（FCC）や `brav=2`（BCC）の向きに注意が必要です。

- *線形 Eliashberg が収束しない*: `U` を小さくする, `tempK` を高くする, メッシュ `Nx, Ny, Nz` を増やすなどを試してください。なお, 固有値 $lambda$ が 1 を超えている温度は超伝導相の内側に対応します。

- *非線形 Eliashberg が発散する*: `m_diis_num` を 5〜10 に増やす, `tempK` を上げる, `Nw` を増やすなどを試してください。先に `sw_check_only=True` で Stoner 因子と $lambda_"eliash"$ を確認しておくのも有効です（`option=23` の節をご覧ください）。

- *FLEX で max$|Sigma|$ が発散する*: `sw_rescale_flex=True` を設定するか, `U` を少し下げてみてください。

- *`[FLEX] WARNING: Stoner factor >= 1 at the final iteration` が出る*: 磁気的な不安定点に近づいているサインです（`option=14` の注意枠をご覧ください）。温度を上げるか `U` を下げてください。不安定性の近くでは, 反復の初期の振れで非物理的な解に落ちることがあります。

- *gfortran でビルドしたライブラリが非常に遅い*: OpenMP ランタイムどうしの競合が原因です（「Fortran カーネルのビルド」の節をご覧ください）。通常は `_loader.py` が `OMP_WAIT_POLICY=PASSIVE` を自動設定しますが, 環境変数で別の値を指定している場合はそちらが優先されます。

- *計算ノードで `Illegal instruction`（SIGILL）で落ちる*: ログインノードの CPU 向けにビルドしたライブラリを別の CPU で動かしたときに起きます。`make auto` でビルドし直してください（「クラスタで使う場合」をご覧ください）。

- *`Cannot load libfmod: ... lacks ... (incompatible ABI)` で止まる*: Python 側を更新したあと, ライブラリを古いソースのまま使っているときに出ます（欠けている関数名が表示されます）。`make -C libs`（クラスタでは `make auto`）でビルドし直してください。

- *`get_chi_map: missing reversed orbital pair` / `duplicate orbital pair` で止まる*: 自分で与えた `chiolist` に逆順の対が欠けているか, 同じ対が重複しています（`chiolist` の項をご覧ください）。

- *MLO 模型で Stoner 因子や $lambda$ が異常に大きい / 周波数の端でギャップや $Sigma$ が乱れる*: MLO のバンドは高いエネルギーまで延びているため（Cu で約 $+30$ eV）, 一様格子（`freq_grid='matsubara'`）で窓 $(2 N_w - 1) pi T$ が足りないと打ち切り誤差が大きくなります。`sw_chi0_tail=True` のまま `Nw` を増やすか, 既定の `freq_grid='ir'` を使ってください。$d$ 軌道だけに `U` を置く dp 模型では, `orb_dep` の `Umat`/`Jmat` で $s, p$ の行と列を 0 にし, `chiolist` を $d$–$d$ の組だけに限ると高速になります。

- *伝導率の単位が合わない*: `sw_unit=True` になっているか確認してください。`False` にすると無次元単位系になります。

- *ホール係数が $bold(k)$ メッシュで符号が変わる*: ホール伝導度 $sigma^((1))$ はメッシュに敏感なため, 粗いメッシュで起きる典型的な現象です（バグではありません）。`hall_mesh_list` でメッシュを変えながら計算し, 診断値を確認してください。$N_"eff"$ が $10^3$ 未満ならフェルミ窓の状態数が足りず, 相殺率が $10^(-2)$ 未満なら補償近傍でさらに細かいメッシュが必要です。`tempK` を少し上げてフェルミ窓を広げるのも効果的です。

- *ホールキャリア密度が実験と合わない*: 出力に併記される Luttinger 体積と突き合わせてください。$n_e \/ n_h approx 1$ に近い場合は電子とホールが補償し合う金属であり, $n_H$ は単純なキャリア密度にはなりません。また `sw_soc` が正しく設定されているか, 実験磁場で $omega_c tau lt.tilde 0.1$ の弱磁場条件を満たしているかも確認してください。

- *$R_H$ に温度依存性が出ない*: `tau_mode='const'` では緩和時間が定数のため, 温度依存性がほとんど出ないのが正常な挙動です。温度依存性を見たい場合は `tau_mode='epa'` などで $bold(k)$ 依存の $tau$ を入れてください。

= 付録: テストコード

`tests/` ディレクトリには, 数値計算カーネルと物理的なベンチマークを確認するためのテスト（回帰テスト）が入っています。Fortran ライブラリをビルドしたあと, リポジトリのルートで次のコマンドを実行してください（`pytest` が無くても動きます）。

```bash
python tests/run_all.py            # 全テストを実行
python tests/run_all.py rpa        # ファイル名に "rpa" を含むものだけ実行
python tests/run_all.py --runslow  # 時間のかかる（slow）テストも含める
```

`pytest` がインストールされている環境では `pytest tests` でも実行できます。各テストファイルの内容は `tests/README_JP.md` と `Doc/internals_JP.typ` をご覧ください。
