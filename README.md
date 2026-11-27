# U⊕E6 偏極K3曲面の保型形式環

Kenji Hashimoto、Atsuhira Nagano、Kazushi Uedaの共同原稿を扱う研究リポジトリ。

2026-11-27 / v1.16。研究草稿・計算資産。正本は [`main`](https://github.com/uedakazushi/e14/tree/main)。

**最初に [研究方針](00_research_plan.md) と [AGENTS.md](AGENTS.md) を読む。**
対象は `P=U⊕E6(-1)` 偏極K3曲面と、直交補格子 `Q=2U⊕E8(-1)⊕A2(-1)` の保型形式環。
目標は有限個の具体的生成元と全関係式の決定、および判別式の Borcherds 積表示である。
全保型形式環の有限表示はまだ完成していない。

原稿の著者表示は Kenji Hashimoto、Atsuhira Nagano、Kazushi Ueda。
現在の編集・保存は公表の承認を意味しない。

## 現在の結論

| 対象 | 結論と確実性 |
| --- | --- |
| 周期比較・群 | `R≅A(Γ)`。適合small cone、相対Weierstrass回復、H2/H6の同変比較とHartogs延長による証明。`O⁺(Q)=Γ×{±1}`、full自明指標環は偶数部分A。 |
| 判別形式 | Θ_(E8⊕E6)/ΔのBorcherds積Φ168は重さ168、零因子H2+27H6。H6はnorm−6・divisibility3。明示的障害により比1:27が必要。係数判別式Δtは非零定数倍でΦ168²。 |
| 全体の構造 | 全Hilbert有理式と体積の独立検算、標準加群、Cl(A)=Cl(R)=Zと標準類−26/−27を得る。AはCM、a=−156、type≥321。RのH²=C(−3)、深さ2。det被覆はquasi-Gorensteinだが深さ2。 |
| 奇数部分の回収 | q=q5、δ=q²、V=V14に対し `J=√(δA)=qR_odd=(δA:V)`、`R=A⊕q^{-1}J`。Aの全表示から一つの通常のcolonと加群関係・積でRを復元できる。Jの全表示は未計算。 |
| 奇偶被覆・導手 | 高さ一分岐はBcのみ、頂点では非平坦。A[q]のRへの導手は `c=IH⊕qA`、`IH=(VA:n)`。A[q]・c・M*はCM、正規化Rは深さ2。通常のM²は反射的平方Icより真に小さい。 |
| 二chartと全生成判定 | 指定50元・最大重さ48のC*で `R=C*_n∩C*_q5`。C*以後のBでは `B=R ⇔ (nB:q5)=nB`。元23零錐式も含めば `n^45R,q5^61R,(n,q5)^90R⊂B`。根基除算61段・固定colon90段は理論保証で、全反復は未実行。 |
| 偶数環の圧縮した有限判定 | 六正則元で割り、`4d+6e≤136, d+e≤30` の404次数で既知153元の像を調べれば全生成を判定できる。商の総次元141614、最大ブロック3340。式・全次元は独立検算済み、基底・乗法・全階数は未計算。 |
| 有限範囲の計算 | Rの重さ58以下の非分解元232個、最小関係11973個。一次syzygyは全核14585・最小13884、二次syzygyは58で初めて一次元。Aの非分解元は153個、元23式上の加群商は58以下で210次元。全生成元数とは未確定。 |
| 停止上界 | Aの代数生成136・全関係272。元23式上で生成136・一次関係166、係数総次数は30・35。CM加群L=(ker D)_(ell=1)は138・168、IHは148・178。非CMなMへ転用しない。Mの最終分解項は23変数上でP(−521)。 |
| 完全表示した部分環 | Gr(2,8)の28元70式、二次整閉包CとS4,S5、全P-chartの有限正規化と導手を具体化。42最小元の有限双有理基礎環Bredの全核は84入力式の飽和で指定。飽和と全正規化の展開は未実行。 |
| 保持する障害・具体例 | C14はR1だが非S2。P根基除算第二段階≤24にも重さ16の不足が残る。固定十元を含むHSOPの和≥1204で、全自由基底を使う方法は生成136を改善しない。二次共役はRを保たない。 |
| det部分と規格化 | det部分はΦ168N、N=T∩z^−27S。全Hilbert級数、660生成元下界、退化面の405元を得る。全指標環の代数生成元は最低892個。全加群表示とliftの絶対規格化は未完成。 |

証明と仮定の正本は主原稿。具体的構成の新規性は未確認である。非多項式性はWangの分類、非CM現象とVeroneseの対照はTsuyumine、共変式加群のCM判定はVan den Berghの既知結果と区別する。

## 残る核心と次の一手

まず偶数環Aの六正則元商を二重次数ごとに構成し、404ブロックで既知153元の像が張るかを正確に判定する。141614は商の次元和であり、計算を完了したという意味ではない。非還元群源の商とD核を無条件に交換せず、A内の積空間または還元群表示のReynolds降下を使う。

Aの全生成を確定してから全関係を証明し、一つのcolon `J=(q5²A:V14)`、Jの全加群関係、積 `j_i j_j/q5²` によりRを復元する。既知232元の環B58の全colon判定も並行する。q5根基除算61段・固定colon90段はこのB58に適用できるが、B58=R自体は未証明である。C*単独からの18499段とは仮定を区別する。

構造結果の公表準備は全表示の完成と並行する。著者確認・公表・論文の物理的な分割は未実行。det全表示と絶対規格化は、基礎となる自明指標環の表示方法を確定してから進める。

## 現行資料

- [研究方針](00_research_plan.md)：目標、達成基準、優先順位、一般原則・保存許可。
- [研究ノート](notes/research_notes.md)：壁の具体例、有限表示の計算方針、標準加群・深さの依存、一次資料と検証範囲。
- [主原稿](papers/e14.tex)：日本語LuaLaTeX。本文を `papers/sections/` に分割。
- [文献](papers/references.bib)：使用する一次資料に限定。
- [計算コード](scripts/)：正確な核計算、chart変換、根の射影、障害形式、small-cone壁の再現。

旧稿・汎用マクロ・出力付きnotebookの有効な内容は上記へ統合し、再生成可能な大量出力は追跡しない。
研究全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。

## 再生成

Python 3.10以降とSymPyを使用する。今回の実行環境はPython 3.12.14、SymPy 1.14.0。
必要なら `python -m pip install -r requirements.txt` で依存を入れ、repo直下から以下を実行する。
`compute_invariants.py` 内の変数 `f0,…,f5,g0,…,g7,c` は本文の `a0,…,a5,b0,…,b7,c` に対応する。

```bash
python scripts/verify_borcherds.py
python scripts/verify_small_cone.py
python scripts/verify_charts.py
python scripts/verify_hilbert.py
python scripts/verify_hilbert_rational.py
python scripts/verify_volume.py
python scripts/verify_h6_local.py
python scripts/compute_invariants.py --max-weight 40 --output /tmp/e14-invariants.json
python scripts/verify_boundary_fiber.py
python scripts/verify_bounded_presentation.py --invariants /tmp/e14-invariants.json
python scripts/verify_canonical.py
python scripts/verify_parity_completion.py --output /tmp/e14-parity-completion.json
python scripts/verify_nullcone.py
python scripts/verify_scroll.py
python scripts/verify_plucker.py --invariants /tmp/e14-invariants.json
python scripts/verify_boundary_models.py
python scripts/verify_normalization_charts.py --output /tmp/e14-normalization-charts.json
python scripts/compute_normalization_steps.py --output /tmp/e14-normalization-steps.json
python scripts/verify_finite_base.py
python scripts/compute_finite_base_relations.py --output /tmp/e14-finite-base.json --summary /tmp/e14-finite-base-summary.json
python scripts/compute_finite_base_relations.py --minimal-only --integrality14 5 --output /tmp/e14-integrality14.json
python scripts/compute_finite_base_relations.py --minimal-only --module14 5 --output /tmp/e14-module14.json
python scripts/compute_even_module.py --invariants /tmp/e14-invariants.json --max-weight 58 --extend-even-kernels --extend-odd-kernels --algebra-indecomposables --generators-output /tmp/e14-generators.json --coordinate-output /tmp/e14-kernel-coordinates.json --output /tmp/e14-even-module.json
python scripts/compute_quadratic_coordinates.py --generators /tmp/e14-generators.json --max-weight 58 --output /tmp/e14-quadratic.json --summary /tmp/e14-quadratic-summary.md
python scripts/compute_boundary_module.py --invariants /tmp/e14-generators.json --max-weight 48
python scripts/extend_presentation.py --invariants /tmp/e14-invariants.json --generator-extension /tmp/e14-even-module.json --max-weight 58 --first-syzygies --output /tmp/e14-presentation.json
```

Plücker部分環・局所二次表示・整閉包C・同一関数体のS4の構造だけを再現する場合は、`python scripts/verify_plucker.py` を単独で実行できる。全源式をコード内に持ち、重い生成元表は不要である。`--invariants` は既存の最小生成元・低次関係との照合を追加する。

有限基礎環の再現には `verify_finite_base.py` と `compute_finite_base_relations.py` を使う。後者は重い核JSONを必要とせず、42/46最小性、二次座標、42変数の全84入力を源式から再生成する。全係数出力は約3.6 MB、通し計算は本環境で約96秒。`--minimal-only --integrality14 5` は整次数の下界を約142秒、`--minimal-only --module14 5` は二元拡大の加群商と還元係数を約136秒で再現する。`verify_boundary_models.py` は全P-chartの復元式と導手を確認する。`verify_normalization_charts.py` は二境界の全座標復元・残余二族・F15の短式を約2秒で、`compute_normalization_steps.py` は第一根基除算環の重さ24までを約4秒、`--second-step --max-weight 24` で第二段階・重さ16拡張を約36秒で再現する。`verify_two_chart_completion.py` は二つの完全なchart・新残余族を、`compute_s2_completion.py --max-weight 24 --output /tmp/s2.json` は固定colonの初回を約4秒で再現する。全反復は未実行である。

`verify_parity_completion.py` は過去の係数JSONを必要とせず、源恒等式・23式の二重次数・導手上界の算術と、六正則元商の全404ブロックのHilbert次元を約1秒で再計算する。正規化・CM性・有限判定の全次数の論証は主原稿にあり、このスクリプトによる機械証明とはしない。

最初の二つと `verify_hilbert.py` は標準ライブラリのみ。他の検算と核計算はSymPyが必要。
核計算は各次数の導分行列、既得生成元の全積、関係空間を有理数上で計算する。
任意の出力先は `--summary /tmp/e14-summary.md`、全係数を含むJSONは `--output /tmp/e14-invariants.json` で指定できる。
通常は生成コードだけを保存する。境界加群の重さ48までの計算には、先に compute_even_module.py が出力する全生成元JSONを用いる。重さ40までの入力だけではR41以降の生成元が不足する。有限範囲の成功から全次数の完全性は従わない。
全次数の生成上界27750は、有限計算とは独立のGordan・零和長さの証明による。
`verify_bounded_presentation.py` はT-chart上で全積の階数、全関係の恒等式・全核性、最小関係の補空間性を検証する。
`compute_even_module.py` は入力のD不変性と次数を再検査し、本文の核の自由座標でHilbert次元との一致を確認する。
不足する偶数重さでは五次係数次数ごとにD核を補い、追加元の全係数、Aの代数非分解元と23式上の加群代表をJSONに出力する。
両拡張オプションでRの生成元を延長できる。重さ0〜56のRと全偶数重さのA・加群商を再開なしで通し計算し、全232生成元の係数と全行の一致を確認した。関係とfirst syzygyは extend_presentation.py で別に計算し、後者は全核と正次数倍を除いた最小基底を区別して出力する。
関係・一次syzygyの大きなJSONを入力し直すとメモリ使用量が増えるため、重さ58までの再現には上記の重さ40の入力からの通し計算を推奨する。大きな係数JSONは逐次書き出し、完成後に指定ファイルへ置き換える。10 GB程度の環境では、大きな核計算を並行実行するとメモリが不足する場合がある。

再開には全生成元JSONを `--invariants`、同じ基底の加群JSONを `--resume-module` に渡す。全生成元の名前・重さ・正規化した係数表のdigestが一致しなければ拒否する。digestのない旧出力は再開に使わず再計算する。

組版には LuaLaTeX、LuaTeX-ja（`ltjsarticle`）と日本語フォント（原ノ味）、latexmk、BibTeX、標準AMSパッケージが必要。

```bash
latexmk
```

主原稿を `papers/` から処理し、PDF・SyncTeXを `build/` に出す。
VS CodeのLaTeX Workshopも同じ `.latexmkrc` を読む。PDFと中間物はGitで追跡しない。
GitHub認証を伴う保存は接続済みコネクタからも行える。CLIの認証成功とは別に確認する。

## 検証状態

2026-11-27の研究更新では、奇偶colon・分岐・導手・CM性・最終syzygyと、係数総次数の上界・全体導手・有限圧縮判定を相互に論理点検した。Van den Berghのstrongly critical条件とTheorem 1.3(1)を著者公開一次資料で確認した。`verify_parity_completion.py` の源恒等式・次数・数値検算は全て成功。404ブロックの商次元は別の重み単項式DPでも一致し、偶数重さ136以下は既存のHilbert有理式とも一致した。

重さ58までの生成元・関係・syzygy、局所chart、零錐、境界加群などの既存QQ計算と再現コードを保持する。今回、大規模な全関係・全syzygy計算を再実行したわけではない。個別の検証範囲、独立照合と環境上の制約は研究ノートを参照する。

六正則元商の基底・乗法と全生成候補の階数、B58の全colon、Jの全加群表示、正規化の全反復は未実行。形式証明器は未使用。組版・参照検査とTeX環境の状態は研究ノートに記す。PDF・SyncTeXはbuild/に生成し、Gitでは追跡しない。
