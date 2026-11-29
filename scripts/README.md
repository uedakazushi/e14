# 計算・証明書の再現案内

2026-11-30 / v1.18

本稿の計算は、保存入力の整合性、有限範囲の整数・有理数計算、数学的な停止上界の三層からなる。以下のコマンドはすべて **リポジトリ直下** で実行する。`scripts/` へ移動する必要はない。

現行結果の再検算には、保存入力が必要なものは証明書を復元して `verify_*.py` を使う。候補の探索や証明書の作り直しは後半の再生成手順に分ける。証明の正本は [環の主原稿A](../papers/e14.tex)、[幾何の独立稿B](../papers/e14-compactifications.tex)、[E7の独立稿C](../papers/e14-e7.tex)、研究上の優先順位は [研究方針](../00_research_plan.md)、個別の補足は [研究ノート](../notes/research_notes.md) である。

## 1. 環境と出力先

Python と [requirements.txt](../requirements.txt) の依存を用意する。2026-11-28 の検算環境は Python 3.12.14、SymPy 1.14.0、NumPy 2.5.5、python-flint 0.9.0。復元プログラムだけなら Python 標準ライブラリで動く。各 checker は `assert` による厳密検査を含むため、`-O` を付けず、`PYTHONOPTIMIZE` を設定しない通常の Python で実行する。

```bash
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
mkdir -p build/checks build/generated
```

`build/` と `.venv/` は Git の追跡対象外である。圧縮入力・証明書は `certificates/` に保持し、展開物、再計算結果、ログをそこへ混在させない。TeX の組版は repo 直下の `latexmk` でA/B/C三稿を対象とする。個別には `latexmk papers/e14.tex`、`latexmk papers/e14-compactifications.tex`、`latexmk papers/e14-e7.tex` を使い、他稿のauxなしで組版できる。

C++17 コンパイラは `--native` による任意の高速化だけに必要である。`source_quotient_kernel.py` が `CXX`（未指定なら `g++`）を使い、共有ライブラリを `build/native/` に作る。`--compact` は native 実装の圧縮格納を選ぶ。`--exact-blas` は演算前に整数範囲と内積上界を検査した binary64 演算による高速化であり、全生成の最終 checker は整数演算を用いる。

## E7の最小生成と判別式

二つのcheckerはPython標準ライブラリだけで実行できる。

```bash
python scripts/verify_e7_generators.py --output build/e7/minimal-generators.json
python scripts/verify_e7_discriminant.py
```

第一の入力は既存 `certificates/inputs/generators.json.gz` 一つだけ。c=0で残る129個をQQ上で簡約し、69最小生成元・最大重さ46を認証する。全二重次数の文字次元と分解可能部分の階数を照合し、60個の省略恒等式と最初の重さ28の二関係、合計62恒等式を独立に展開する。重さ28未満に関係がないことも照合する。出力には選択した69個の係数多項式・元の名前・重さと省略恒等式、および重さ28の二関係を含む。全次数の生成性はAの偶数環153生成定理とCの全重さ制限定理による。153個の内訳はこの129個と24個の奇数二元積であり、後者はc²で割り切れて制限で消える。源入力は232多項式を含むが、奇数部分全体の生成定理は必要ない。このコマンドはAの全生成証明書を再検証するものでも、69元間の全関係表を生成するものでもない。

153族の内訳を確認する場合は、`certificates/inputs/even-module.json.gz` も用い、`algebra_indecomposable_rows[*].representatives` を読む。名前・係数の結合は `compute_even_module.generator_table_binding` で源入力・偶数入力・manifestと照合し、`verify_fiber_generation.reconstruct_candidates` で153語を整数多項式へ復元できる。2026-11-30の限定点検では、単元語129個が源の全偶数名に一致し、残る24語が二奇数元の積で、復元後の全項がb8=c²を因子に持つことを確認した。この内訳確認と、153元の全生成を保証する大規模な階数証明書の再実行は別である。

第二はE8根の射影、theta主部、Weyl重みと判別式の二重次数を検算する。標準Sylvester determinantと座標交換を使って二つの普遍次数低下の例を厳密に確認し、E8増強上の非消失例も確認する。一般の割切れ・既約性と保型形式への同定はCの証明を参照する。両出力は短時間で再生成できるためGitで追跡しない。

### E7の有限範囲の最小関係と全det加群、E8制限像

```bash
python scripts/compute_e7_relations.py --max-weight 54 --output build/e7/relations-w54.json.gz
python scripts/verify_e7_determinant.py
python scripts/verify_e7_e8_restriction.py
python scripts/verify_e8_discriminant_tower.py
```

第一のコマンドは上の `minimal-generators.json` を入力とするPython標準ライブラリのQQ計算である。既存gzip入力のhashと69元の係数を照合し、各二重次数で全源単項式の評価核を計算した後、下位核の生成元倍の厳密な線形包を除く。重さ54までに735最小関係、2452個の全核基底恒等式を得る。恒等式は積の順序を反転した別展開で全て確認する。2026-11-29の独立再実行では全JSONが一致し、2026-11-30の限定再実行でも69生成元・62恒等式と、735最小関係・2452恒等式を確認した。後者の計測は約67秒・最大209MiB、圧縮出力約0.37MBであり、出力は再生成してGitでは追跡しない。`--estimate-only --max-weight 56` で次の範囲の単項式数を見積もれる。

全関係が166以下で生成されることはCの `e7can:relations-166`、有限border行列式による全核性は `e7can:border-determinants` の数学的証明による。上界166にはAの八元正則列に加え、元23式上の214加群生成族によるt0=66と、153変数表示への変更を用いる。これらのA側の証明書は、上の二コマンドでは再実行しない。54までの計算から全関係を生成すると主張しない。166までの一律列挙は既定の再現手順に含めない。

`verify_e7_determinant.py` はSymPyを用い、分母消去用Hに加え、正ell形式 `K=7a4b7−5a5b6` と全57個の最小候補式を検算する。導分不変性・係数/ell/det/canonicalの重さ、K²恒等式、二次零の評価商における57×57対角小行列式7^28、独立なdet Hilbert係数195〜225を確認する。出力は57式の係数と重さを含む。全生成57・type57・全指標環126生成という結論には、本文の全h制限完全列・最小性・標準加群・既存69生成定理を用いる。checkerの有限算術をそれらの形式証明とは扱わない。

`verify_e7_e8_restriction.py` はSymPyを用い、11個の多項式slice座標と導分・次数を確認する。重さ100までの全234二重次数で制限余核の文字計算を照合し、22生成元の非分解性と121関係の二点fiber・互いに素な二単項式を列挙する。E8の全重さ余核C(-4)、121関係の全核性、導手・局所コホモロジーはCの証明による。両checkerは2026-11-29にPASSした。

`verify_e8_discriminant_tower.py` はSymPyを用い、Sylvester determinantの次数低下の符号、実際の次数(5,7)→(4,7)の特殊化定数−729（b7=1,2,−3）、b7²因子の正確な位数を検算する。E8根数、theta contraction、入力E4²/Deltaの初項、全57元の準引き戻し重さも確認する。h=1,…,30の半不変Hilbert再帰を係数重さ196まで独立な単項式計数と照合する。一般の既約性・準引き戻し・全重さ完全列はCの証明を参照する。2026-11-29に両checkerを独立再実行してPASSした。

同じ `verify_e8_discriminant_tower.py` は、C_−1のHilbert欠損、C_+の59個の標準生成重さ188〜250、二重Hilbert相反性、h=29の有限双対性のshift −68/−72も検算する。2026-11-29の実行では全項目PASS、約0.7秒であった。標準加群の同型、類群、CM範囲と非Q-Gorenstein性はCの主束・双対性の証明による。相反性の検算は既証のR7標準加群を条件として入力し、Hilbert級数だけで新しい加群同型を認証したとはしない。

### 全半不変加群の最小関係116本とdetの3248本

```bash
python scripts/verify_e7_generators.py --output build/e7/minimal-generators.json
python scripts/compute_e7_semicharacter_relations.py
```

第二のスクリプトはPython標準ライブラリだけを使い、C1の3生成元a5,b7,Kに対するR7加群関係を重さ56まで求める。各係数成分にはR7の実際のQQ基底を使い、文字次元と照合する。下位関係の69生成元倍もR7基底へ還元してから除くので、R7自身の関係の倍を余分に数えない。116個の全最小式、全核基底2312本の源係数への展開恒等式、最小式の線形部分の独立性を与える20個の整数小行列式を確認する。入力は既存のsource gzipと上の69元JSONであり、source hash・多項式・重さ・二重次数・ellを照合する。

既定の出力 `build/e7/semicharacter-minimal-relations.json` は116最小式の全整数係数、重さ・二重次数・階数・minor・入力hashを含む約0.26MBの再生成物で、Gitでは追跡しない。全核基底も出力する場合は `--include-kernel-bases` を付ける。通常モードでも2312本全てを計算・検算し、JSONに収録するものだけを最小116本へ絞る。2026-11-29に独立した二実行の全JSON一致を確認した。計測例は約34秒・最大94MiB、最大の二重次数ブロックは361列、各最小式の項数は高々24である。

全次数性にはCの `e7pres:c1-relations` の理論上界56を用いる。`e7pres:kernel-direct-sum` により、各C1関係 `cP0+rP1+sQ0` をj=0,…,27に対して `cXi_j+rXi_(j+1)+sUpsilon_j` へ移すと、det57元の3248全最小関係を得る。出力はこの構成と重さ209〜301の全分布を含む。3248式を個別に再展開する計算や、1653積を69変数の多項式に全展開する計算は行っていない。全指標環の最高関係重さ510・1653積関係の最小性は `e7full:sharp510` の証明による。

### E7の標準解消と欠損の検算

```bash
python scripts/verify_e7_canonical_resolution.py
```

Python 3・SymPyと、上記二コマンドの `minimal-generators.json`、`semicharacter-minimal-relations.json` を用いる。入力のhashを結び付け、二chartの一次遷移・法束・Jacobian determinant・Hodge shift、全11個のE8境界座標、負重さ−4,−6,−3のquartic半不変式I,J,TのD消滅・係数次数・ellを厳密に照合する。Sym^6(V5)の重さ0・2の次元32も整数で再現する。さらに実際の116基本式から作ったE30の全580関係を境界residueへ送り、すべて零になることを確認する。n=1,…,30の欠損生成重さも照合する。2026-11-29に新しい半不変式・文字計算を含めて再実行し全PASS、約0.9秒。七つの境界不変式、例外集合の両chartの全係数の像環への所属、正規化の厳密な座標遷移とO(1)のcocycleも同じcheckerで確認する。smallness、全欠損の有限表示・最小性、Grothendieck双対性はC、Hodge商の大域同定はBの数学的証明による。h=33,35および全h≥37の欠損のdepth0は、これらの不変式と有限長商の単射を用いるCの `e7def:odd-torsion` の論証による。checker単独で全整数の非CM性を機械証明したとはしない。新たな大量出力や入力は保存しない。

### E7欠損の有限長部分と負の制限余核

```bash
python scripts/verify_e7_deficiency_torsion.py
```

新しいcheckerはPython標準ライブラリだけで動き、保存された巨大入力を必要としない。既定ではs=0,…,10について、負制限 `C_(-s)^7→C_(-s)^8` の102個の例外ブロックと、Čech導分 `D7:B_(-s-1)→B_(-s)` の91ブロックを有理数上で直接消去する。各核・像・余核の次元を独立したsl2文字計算と照合し、最低重さベクトルa0,b0,G5,G7の整数恒等式・両次数・非imageと14変数上の交換子も確認する。

負制限では `a≥1, 3a+5b<2s+5` だけ、Čech余核では `3a+5b≤2s` だけを列挙する。相補範囲の全射性は上昇作用素の理論で保証されるため、指定した各sについて全余核を計算している。Hodge重さを途中で打ち切った計算ではない。一方、全sの非消滅、Čech余核とH⁰(E_h)の同定、CM商、負C_hのdepthは本文の証明による。

出力 `build/e7/deficiency-torsion.json` は全Hodge表・余核代表・検査範囲を含む。`--s 2 3 5 7` で範囲を選び、`--include-bases` で源核・標的核・像・制限核の全基底も出力できる。全基底を含むs=0,…,10のJSONは約20.8MBとなるため、再生成物としてGitでは追跡しない。既定の軽量出力は2026-11-29の独立再実行で全PASS、約21.0秒・最大25.1MiBだった。

全Čech余核の次元はs=0,…,10の順に1,0,0,0,2,1,7,6,18,23,47。s=7の負制限余核は4次元で、全Čech余核の6次元とは異なる。両者を同一視しない。全h≥33のdepth0の論証には、有限個のlowest証人の積で全s≥4を覆うことを用いる。従来の `verify_e7_canonical_resolution.py` が扱うquartic式I,J,Tの非lift証人も有効であり、特定のHodge重さの類として本文に保持する。

### CM商のannihilatorと鋭い消滅指数

```bash
python scripts/verify_e7_deficiency_annihilator.py --max-n 12 --output build/e7/deficiency-annihilator.json
python scripts/verify_e7_deficiency_torsion.py --s 5 7 11 --output build/e7/deficiency-torsion-exceptions.json
```

第一のcheckerは標準ライブラリだけの整数疎多項式計算で、追加入力を要しない。四つの不変式f,g,k,Θ20のD7消滅と二重次数、Θ20のb7=0制限とI=(a5,b7)進位数1、n=2,…,12のČech非消滅証人及び次の冪による消滅を確認する。各nについて11個の不変式でも純分母によるannihilator検出を照合する。全nに対する `Ann_R7 barE_(28+n)=R7∩I^(n−1)` とp-primary性・一般点での鋭さはCの `e7def:generic-length` の証明による。69変数での最小ideal生成表や、有限長部分を含む全E_hのannihilatorを計算するものではない。第二のコマンドは最初のHodge重さの例外s=5,7,11を既存の独立なQQ線形代数で再現する。2026-11-30に両コマンドを実行して全PASSし、後者は46負制限ブロック・41Čechブロックを確認した。shift後の最初の重さは82,82,86、全Čech余核の次元は1,6,64である。全範囲の最初の重さと非分裂性は `e7def:torsion-initial-weight`、`e7def:extension-nonsplit` の数学的証明を用いる。

## modular stack・粗空間・双有理模型の局所計算

以下は既存の大きな証明書の展開を必要としない。`verify_variety_local_models.py` と `verify_boundary_canonical_models.py` はPython標準ライブラリのみ、他はSymPyを使う。

```bash
python scripts/verify_modular_strata.py
python scripts/verify_modular_blowup.py
python scripts/verify_variety_local_models.py
python scripts/verify_e8_birational.py
python scripts/verify_curve_endpoints.py
python scripts/verify_boundary_cartier.py
python scripts/verify_e7_boundary_contraction.py
python scripts/verify_cusp_local_models.py
python scripts/verify_boundary_canonical_models.py
python scripts/verify_hkl_transverse_models.py
```

| checker | 厳密検算する内容 |
| --- | --- |
| `verify_modular_strata.py` | A2直交群12元・stable群6元、三本のH6鏡、枝の安定化群、Gram行列、次数2・3不変式、H2/H6の方程式 |
| `verify_modular_blowup.py` | E7の十二個のv_d=z^d s_d、標的の多項式逆変換、E14/E13/E12の重み、例外因子上のn、基底曲線の係数 |
| `verify_variety_local_models.py` | 明示E8基底のcovolumeとGram、Jの整数性・等長性・J²=−I、N上の特性多項式と接character、法線不変式、7/6/13個の二次単項式 |
| `verify_e8_birational.py` | q1上のDp=1、slice行列式7、13標的座標の多項式性と二torus character、U1/U6、例外曲線、C側の11個の法線恒等式 |
| `verify_curve_endpoints.py` | 第一blowupの多項式、étale centering、十一個のV_d=ε^(d/2)e_d、pの可除性、qのcharacters・61生成元・fiber ideal |
| `verify_boundary_cartier.py` | E8/A2の根の二乗和・primitive forms、比27/57とE7のparity類、境界係数・monic三次式・微分・graph ideal、一般cuspのtoric link |
| `verify_e7_boundary_contraction.py` | E7非最小曲面の係数環、filtered normal座標と二つのRees chart、toric fiberの重複度3・2、標準因子の重み和と次数29・28 |
| `verify_boundary_canonical_models.py` | 三つの係数gauge、全32 Cox support、鏡・Hodge・標準類、特殊jの有限characters、正のE6/E7模型の全非自明元のage>1 |
| `verify_hkl_transverse_models.py` | 三つのHKL壁の埋込変形とJacobian基底から20次元接表現を独立に計算。全自己同型群のSmith minor、明示部分族、q端点のμ3 characterも照合 |
| `verify_cusp_local_models.py` | F8/F12の不変性、Lunaの二つの重み表、primitive facets、標準類26・28、特殊fiberの不変単項式とArtin長さ4・2 |

既存の八本の実行範囲は研究ノート第5節に保持する。追加した `verify_boundary_canonical_models.py` と `verify_hkl_transverse_models.py` は2026-11-29に実行して全項目PASSした。後者はSymPy 1.14.0の有理数上の行列計算であり、浮動小数・ランダム特殊化を使わない。数学的なLuna/AHR適用、semitoricの相対ampleness、正規化の普遍性をコードで証明するものではない。証明の正本はBの `phase:*`、`loosemi:*`、`looglobal:*`、`hkl:*` である。

境界正規性の有限代数は `verify_cusp_local_models.py` の `verify_boundary_rees_charts` と `verify_boundary_formal_normality_local_algebra` に統合した。前者は非最小根の係数、二つのambient Rees chart、cotangentの係数84・−10/3と未正規化像の導手を確認する。後者は二段階の全係数の重み下界、平行移動、Θの係数5/196、特殊jの余接写像、両端のstabilizer gcd 3・2、零切断の二つの厳密式、effective Hodge gaugeの重みをQQ上で検算する。2026-11-29の統合版は10項目全てPASS。正規性・tame降下・形式函数・有理特異点は本文の数学的証明であり、計算による機械証明とは区別する。

## 2. 現行入力18件を復元する

```bash
python scripts/restore_certificates.py --output-dir build/certified
```

[manifest](../certificates/manifest.json) にある圧縮前後の SHA256、入力間の hash 参照、名前付き生成元表の binding を検査してから書き出す。成功時の件数は `archives_verified=18`、`current_input_hash_links_verified=41`、`named_generator_bindings_verified=18`。同一内容の既存ファイルは保持し、異なる内容には上書きしない。これはファイルの整合性の検査であり、数学的な階数証明書の検算は次節以降で行う。manifest の版は計算資産の版であり、原稿の版と同時に更新する必要はない。

| 展開される入力・証明書 | 役割 | 検算プログラム |
| --- | --- | --- |
| `inputs/generators.json`, `inputs/even-module.json` | 232個の源多項式と偶奇の生成語の共通入力 | 各 checker が binding・必要な源恒等式を検査 |
| `even-direct.json`, `odd-direct.json` | 偶数136・総次数29、奇数135・総次数28の有限生成判定 | `verify_fiber_generation.py` |
| `even-four.json`, `even-seven.json`, `even-eleven.json` | 偶数の四式・七式・十一式商、重さ96以下 | `verify_even_quotient.py`, `verify_seven_quotient.py`。十一式96全域は生成処理内の検証 |
| `odd-four.json`, `odd-seven.json`, `odd-eleven.json` | 奇数の四式・七式・十一式商、重さ87以下 | `verify_odd_quotient.py`, `verify_odd_seven_quotient.py`, `verify_odd_eleven_quotient.py` |
| `odd-products.json` | 平方を含む5356個の奇数積、最大重さ102 | `verify_odd_products.py` |
| `even-parameters.json` | 23式上の最小214加群生成族、最大重さ66 | `verify_even_parameter_quotient.py` |
| `pure-octic-module.json`, `pure-octic-algebra.json` | 純八次偶数部分の自由表示・21元105関係 | `verify_pure_octic_relations.py`, `verify_pure_octic_algebra.py` |
| `pure-odd-P8-module.json`, `pure-odd-Ag-relations.json` | 純八次奇数部分の41元76関係・15元220関係 | `verify_pure_odd_module.py`, `verify_pure_odd_relations.py` |
| `pure-octic-full-ring.json` | 純八次全環の32元342最小関係 | `verify_pure_octic_ring.py` |
| `mixed-linear-free.json` | 混合一次の210自由基底と42最小生成元 | `verify_mixed_linear_free.py` |

## 3. 最小生成族を支える全範囲の検算

復元した証明書に対し、偶数と奇数をそれぞれ再検算する。`--model-workers` は独立した QQ モデルの再構築だけを最大3並列にする。保存語の再評価と整数小行列式の検査は順序を保って行う。

```bash
OPENBLAS_NUM_THREADS=1 python scripts/verify_fiber_generation.py \
  --generators build/certified/inputs/generators.json \
  --module build/certified/inputs/even-module.json \
  --certificate build/certified/even-direct.json \
  --model-workers 2 --output build/checks/even-direct.json

OPENBLAS_NUM_THREADS=1 python scripts/verify_fiber_generation.py \
  --generators build/certified/inputs/generators.json \
  --module build/certified/inputs/even-module.json \
  --certificate build/certified/odd-direct.json \
  --model-workers 2 --output build/checks/odd-direct.json
```

偶数は定数成分を含めて395成分・次元和87128、奇数の重さ59以上は297成分・次元和80282を検査する。偶数 checker の `certified_target_components=394`・`certified_target_dimension=87127` には別に検査する定数成分を足す。奇数の重さ58以下に保存された1211本は評価像での独立性を保証するもので、七式商の低次数部分1232次元の全基底を意味しない。

checker は元の15変数の源多項式から候補を再構成し、保存された語・pivotを再評価する。QQ モデルの構築部分は生成器と共有するが、その有理認証も再実行する。これらの有限計算に、主稿の局所コホモロジー・有限停止上界と重さ58以下の QQ 非分解性を合わせて、232元の全生成と最小性を得る。checker 単独が周期環との同型や外部構造定理まで証明するわけではない。

## 4. 主要な公式と行列式表示の小さい例

次は保存証明書の展開なしでも実行できる。行列式プログラムは同梱された圧縮生成元表を直接読む。

```bash
python scripts/verify_borcherds.py
python scripts/verify_hilbert.py
python scripts/verify_canonical.py
python scripts/verify_odd_bounds.py
python scripts/verify_odd_quotient_dimensions.py --output build/checks/odd-dimensions.json
python scripts/source_determinants.py --catalog
python scripts/source_determinants.py --block 4 4 --output build/checks/source-weight28.json
python scripts/determinant_generators.py --catalog
```

`verify_odd_bounds.py` はPython標準ライブラリのみで26半直線・30符号型・16Weyl型・五つのLaurent単項式を全列挙し、BWB四場合とQ=Gの場合のi≤2、既存の有効次数上界を検査する。2026-11-29のv0.39でPASSを確認した。外部spectral sequenceと非半単純B加群の論証は主稿の `odd:small-deficiency-support` に置き、コードが証明したとはしない。独立の一時実装でも同じ有限算術を点検し、恒久的にはこの一つの検算器へ統合した。

`verify_borcherds.py` は E8 根の射影、障害形式の係数、重複度比1:27、重さ168などを整数計算する。`verify_hilbert.py` は重さ40までを検算する。局所コホモロジーや Buchsbaum 性の一般論とその適用の証明は主稿を参照する。

`source_determinants.py --catalog` は零式・従属式込みの添字数41,885,662,469を数える。`--block 4 4` は重さ28の28単項式・像の階数27・核の次元1を QQ で確認し、原始化した関係式を出力する。`--verify-through 40` は重さ40以下の全ブロック、`--block 14 2` は選択した混合ブロックを検算する。これらは重さ168までの全式を展開する操作ではない。

全核性の証明は主稿の `inv:source-border-determinants`、`odd:source-module-determinants`、`bor:source-full-cover` にある。全生成、切断の帰納法、関係重さの上界168・166・171・608を使う。行列式は各係数を有限個の整数演算で指定する完全な有限表示であるが、疎な最小関係表の全係数展開は別の計算である。

det部分の `--catalog` は零列込みの219,087,253個の源単項式を数える。`--verify-through 195` は168〜195の2473列について射影公式を検査する。全304以下の源列を生成して検査したという意味ではない。

## 5. 積・特殊化・加群の検算を選ぶ

以下は第2節の復元後に、調べる主張に対応するものを選んで実行する。全メニューを毎回実行する必要はない。異なる checker の成功を他の主張の検証へ読み替えない。

### 全5356奇数積と J の103生成多項式

```bash
python scripts/verify_odd_products.py \
  --generators build/certified/inputs/generators.json \
  --module build/certified/inputs/even-module.json \
  --certificate build/certified/odd-products.json --max-weight 102 \
  --output build/checks/odd-products.json
```

これは元の15変数上の整数多項式恒等式を検査する。J の生成多項式は積表の `F13_1` 行である。J の全最小加群関係を列挙する checker ではない。

### 元23式上の最小214加群生成族

```bash
python scripts/verify_even_parameter_quotient.py \
  --generators build/certified/inputs/generators.json \
  --module build/certified/inputs/even-module.json \
  --certificate build/certified/even-parameters.json --model-workers 2 \
  --output build/checks/even-parameters.json
```

このcheckerは重さ58以下の210類を復元済みの低重さ表に結合する。低重さ表の階数も計算し直すには、同じ232個の源多項式を入力にし、以下を追加で実行する。

```bash
python scripts/compute_even_module.py \
  --invariants build/certified/inputs/generators.json --max-weight 58 \
  --output build/checks/low58-qq.json
```

`--resume-module` を指定しなければ、重さ0から導分の核と積の階数を有理数上で計算する。出力の `nullcone_module.rows` には各偶数重さでの商次元・理想階数・代表語がある。元の23式と58以下の商の比較には、この欄と `inputs/even-module.json` の同じ欄を用いる。

### 純八次全環の32元342最小関係

```bash
python scripts/verify_pure_octic_algebra.py --generators build/certified/inputs/generators.json --module build/certified/inputs/even-module.json --certificate build/certified/pure-octic-algebra.json --check-minimality --output build/checks/pure-octic-algebra.json
python scripts/verify_pure_odd_module.py --generators build/certified/inputs/generators.json --parameter-quotient build/certified/even-parameters.json --certificate build/certified/pure-odd-P8-module.json --output build/checks/pure-odd-P8.json
python scripts/verify_pure_odd_relations.py --generators build/certified/inputs/generators.json --module build/certified/inputs/even-module.json --odd-parameter-certificate build/certified/pure-odd-P8-module.json --certificate build/certified/pure-odd-Ag-relations.json --output build/checks/pure-odd-Ag.json
python scripts/verify_pure_octic_ring.py --generators build/certified/inputs/generators.json --even-algebra build/certified/pure-octic-algebra.json --odd-relations build/certified/pure-odd-Ag-relations.json --odd-products build/certified/odd-products.json --certificate build/certified/pure-octic-full-ring.json --output build/checks/pure-octic-full-ring.json
```

`verify_pure_octic_ring.py` は偶数関係・奇数加群関係・奇数積の組立と最小化を検査する。依存する各入力の完全性はそれぞれの checker と主稿の証明を併せて確認する。純八次の結果を混合係数を含む全Rの最小関係表へ転用しない。

### 混合一次の自由基底

```bash
OPENBLAS_NUM_THREADS=1 python scripts/verify_mixed_linear_free.py \
  --generators build/certified/inputs/generators.json \
  --module build/certified/inputs/even-module.json \
  --pure-octic build/certified/pure-octic-module.json \
  --certificate build/certified/mixed-linear-free.json \
  --output build/checks/mixed-linear-free.json
```

対象は自由基底と生成元の検査である。混合一次の1260自由関係、最小微分行列の全係数、混合二次の735自由基底を計算済みとするものではない。

### 四式・七式・十一式商による別経路

```bash
python scripts/verify_even_quotient.py --generators build/certified/inputs/generators.json --module build/certified/inputs/even-module.json --certificate build/certified/even-four.json --output build/checks/even-four.json
python scripts/verify_seven_quotient.py --generators build/certified/inputs/generators.json --module build/certified/inputs/even-module.json --input-four build/certified/even-four.json --certificate build/certified/even-seven.json --output build/checks/even-seven.json
python scripts/verify_odd_quotient.py --generators build/certified/inputs/generators.json --module build/certified/inputs/even-module.json --certificate build/certified/odd-four.json --output build/checks/odd-four.json
python scripts/verify_odd_seven_quotient.py --generators build/certified/inputs/generators.json --module build/certified/inputs/even-module.json --input-four build/certified/odd-four.json --certificate build/certified/odd-seven.json --output build/checks/odd-seven.json
python scripts/verify_odd_eleven_quotient.py --generators build/certified/inputs/generators.json --module build/certified/inputs/even-module.json --input-four build/certified/odd-four.json --input-seven build/certified/odd-seven.json --certificate build/certified/odd-eleven.json --output build/checks/odd-eleven.json
```

偶数96・奇数87までの実商基底と、第3節の偶数136・奇数135までの直接生成を区別する。有限体上の非零小行列式は QQ 上の独立性を保証するが、有限体での階数不足から標数零での不足は結論しない。

## 6. 証明書を作り直すとき

生成器は候補の選択と計算を行い、checker は保存された語・係数・小行列式を再評価する。入力表の作り直しは binding を変えることがあるため、古い表に対する証明書と混ぜず、`build/generated/` で一組として扱う。現行証明書の再検算だけなら第2〜5節で足りる。

### 低重さの入力表

```bash
python scripts/compute_invariants.py --max-weight 40 --output build/generated/invariants.json
python scripts/compute_even_module.py --invariants build/generated/invariants.json --max-weight 58 --extend-even-kernels --extend-odd-kernels --algebra-indecomposables --generators-output build/generated/generators.json --coordinate-output build/generated/kernel-coordinates.json --output build/generated/even-module.json
python scripts/extend_presentation.py --invariants build/generated/invariants.json --generator-extension build/generated/even-module.json --max-weight 58 --first-syzygies --output build/generated/presentation.json
```

これらは重い再生成である。`--max-weight 58` の関係・syzygyの計算は、その重さで打ち切った計算であり、全関係の有限表示の証明と同一ではない。

### 直接生成証明書

以下では現行入力表を使い、保存語の提案ファイルなしで直接生成する。

```bash
OPENBLAS_NUM_THREADS=1 python scripts/compute_even_fiber_generation.py --generators build/certified/inputs/generators.json --module build/certified/inputs/even-module.json --max-weight 136 --max-total 29 --b7 12 --b7-b0-samples 6 --extra-b8 80 --fiber-workers 2 --exact-blas --output build/generated/even-direct.json
OPENBLAS_NUM_THREADS=1 python scripts/compute_odd_fiber_generation.py --generators build/certified/inputs/generators.json --module build/certified/inputs/even-module.json --max-weight 135 --max-total 28 --b7 12 --b7-b0-samples 6 --extra-b8 64 --fiber-workers 2 --exact-blas --output build/generated/odd-direct.json
```

生成後は第3節の `--certificate` を `build/generated/` 内の新ファイルへ変更して検算する。`--basis-proposals` は任意であり、旧提案ファイルは再開の必須入力ではない。`--extra-b8` は異なる特殊化を追加し、`--fiber-workers` は QQ モデルの構築だけを並列化する。

### 商・積・純八次・混合一次

次の表は生成器とその必要入力を示す。完全な引数は各プログラムの `--help` で確認できる。証明書を一つ変更したら、その入力 hash に依存する証明書も作り直して検算する。

| 対象 | 生成器 | 追加入力・指定 |
| --- | --- | --- |
| 偶数四式→七式→十一式商 | `compute_even_quotient.py` → `compute_seven_quotient.py` → `compute_eleven_quotient.py` | `--generators`, `--module`, `--max-weight 96`。後段は `--input-four`、十一式はさらに `--input-seven` |
| 奇数四式→七式→十一式商 | `compute_odd_quotient.py` → `compute_odd_seven_quotient.py` → `compute_odd_eleven_quotient.py` | 同じ入力表と `--max-weight 87`。前段の実商を後段に渡す |
| 全奇数積 | `odd_product_presentation.py` | 入力表と `--max-weight 102 --batch-size 256 --exact-blas` |
| 元23式上の加群生成族 | `compute_even_parameter_quotient.py` | 入力表、`--basis` に偶数直接生成証明書、`--max-weight 136 --max-total 29 --certify-pure-octic-weights 60 66` |
| 純八次偶数自由表示 | `compute_pure_octic_relations.py` | `--generators`, `--parameter-quotient`, `--max-degree 20` |
| 純八次偶数代数表示 | `compute_pure_octic_algebra.py` | `--generators`, `--module` |
| 純八次奇数 P8 表示 | `compute_pure_odd_module.py` | `--generators`, `--parameter-quotient` |
| 純八次奇数 Ag 表示 | `compute_pure_odd_relations.py` | 入力表と `--odd-parameter-certificate` |
| 純八次全環 | `compute_pure_octic_ring.py` | `--generators`, `--even-algebra`, `--odd-relations`, `--odd-products` |
| 混合一次自由基底 | `compute_mixed_linear_free.py` | 入力表、`--pure-octic`, 任意の `--exact-blas` |

全て `--output` で `build/generated/` 内の新しいファイルを指定する。四式商の `--resume` は既存の候補語・pivotと入力を再検査してから続行する。native経路を使う場合は `verify_source_quotient_kernel.py` で Python 参照実装と照合できる。

## 7. その他の構造計算への入口

| 対象 | 主なプログラム | 検算の範囲 |
| --- | --- | --- |
| small cone・局所chart | `verify_small_cone.py`, `verify_charts.py`, `verify_h6_local.py` | 定義した不等式・局所式。一般的な周期比較は原稿 |
| 全 Hilbert 有理式・体積 | `verify_hilbert_rational.py`, `verify_volume.py` | 有理式・整数係数・体積の一致 |
| 奇偶被覆・源商 | `verify_parity_completion.py`, `verify_source_quotient.py` | 源恒等式、QQ Gröbner基底、55 S対、上界の算術 |
| 零錐 | `verify_nullcone.py` | 明示式と消去・有限帰着の計算 |
| Plücker・scroll・有限基礎環 | `verify_plucker.py`, `verify_scroll.py`, `verify_finite_base.py`, `compute_finite_base_relations.py` | 源式、局所表示、42変数84入力式。飽和の全展開とは区別 |
| 境界と正規化 | `verify_boundary_fiber.py`, `verify_boundary_models.py`, `verify_normalization_charts.py`, `verify_two_chart_completion.py` | 指定chartと導手の恒等式 |
| 根基除算・colonの初期段階 | `compute_normalization_steps.py`, `compute_s2_completion.py` | `--max-weight 24` 等で指定した段階・重さ。全反復ではない |
| 二次座標・境界加群 | `compute_quadratic_coordinates.py`, `compute_boundary_module.py` | 指定した有限重さの構成 |

計算結果を引用する際は、入力証明書、コマンドの切断範囲、checkerの成功、依存する主稿の定理を併記する。生成処理の成功、独立検算、数式による全次数の証明、形式証明器による検証は別々の状態として扱う。本リポジトリの checker は形式証明器ではない。

