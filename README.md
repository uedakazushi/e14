# U⊕E6 偏極K3曲面の保型形式環

Kenji Hashimoto、Atsuhira Nagano、Kazushi Uedaの共同原稿を扱う研究リポジトリ。

2026-11-27 / v1.18。研究草稿・計算資産。正本は [`main`](https://github.com/uedakazushi/e14/tree/main)。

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
| 全体の構造 | 全Hilbert有理式と体積の独立検算、標準加群、Cl(A)=Cl(R)=Zと標準類−26/−27を得る。AはCM、a=−156、type≥321。RとMのi<13の局所コホモロジーはH²=C(−3)だけで、深さ2。K=Hom_A(M,ωA)とωRは深さ12。det被覆はquasi-Gorenstein・深さ2で、i<13ではH²=C(−3),H¹²=C(−9)だけ。 |
| 奇数部分の回収 | q=q5、δ=q²、V=V14に対し `J=√(δA)=qR_odd=(δA:V)`、`R=A⊕q^{-1}J`。Aの全表示から一つの通常のcolonと加群関係・積でRを復元できる。Jの全表示は未計算。 |
| 奇偶被覆・導手 | 高さ一分岐はBcのみ、頂点では非平坦。A[q]のRへの導手は `c=IH⊕qA`、`IH=(VA:n)`。A[q]・c・M*はCM、正規化Rは深さ2。通常のM²は反射的平方Icより真に小さい。 |
| 二chartと全生成判定 | 指定50元・最大重さ48のC*で `R=C*_n∩C*_q5`。C*以後のBでは `B=R ⇔ (nB:q5)=nB`。元23零錐式も含めば `n^45R,q5^58R,((n,q5)B)^89R⊂B`。根基除算58段・固定colon89段はC*単独でも保証されるが、C*への同じ導手包含は主張しない。全反復は未実行。 |
| 偶数環の圧縮した有限判定 | 七正則元商の `4d+6e≤136,d+e≤29` の395次数（総次元87128、最大2094）、または十一正則元商の重さ136以下（総次元16958、最大680）で全生成を判定できる。全領域の階数は未計算。 |
| 商の実計算と生成72 | 正深さの商と源のD核の同型・明示右逆を証明。四式のQQ Gröbner基底とmod32003の階数証明書により、既知153偶数元がAの重さ72以下を生成する。七式商も72以下の全126ブロック、定数込み3875次元の実基底を構成した。 |
| 有限範囲の計算 | Rの重さ58以下の非分解元232個、最小関係11973個。一次syzygyは全核14585・最小13884、二次syzygyは58で初めて一次元。Aの非分解元は153個、元23式上の加群商は58以下で210次元。全生成元数とは未確定。 |
| 全R・奇数部分の停止上界 | 全Rは代数生成136・全関係272。Mは元23式上で生成135・一次関係165、全A関係271、Jは148・178・284。M0=c^{-1}Mの係数総次数は28・33、Jは31・36。非CMなMの局所コホモロジーとcanonical dualから証明した。23変数上のF11〜F21はKoszul尾部、F21=P(−521)。全表示の算出は未完了。 |
| 偶数・CM加群の上界 | Aは元23式上で生成136・一次関係166、係数総次数29・34。CM加群L=(ker D)_(ell=1)は138・168、IHは148・178。各上界の仮定と証明は主稿で区別する。 |
| 完全表示した部分環 | Gr(2,8)の28元70式、二次整閉包CとS4,S5、全P-chartの有限正規化と導手を具体化。42最小元の有限双有理基礎環Bredの全核は84入力式の飽和で指定。飽和と全正規化の展開は未実行。 |
| 保持する障害・具体例 | C14はR1だが非S2。P根基除算第二段階≤24にも重さ16の不足が残る。固定十元を含むHSOPの和≥1204で、全自由基底を使う方法は生成136を改善しない。二次共役はRを保たない。 |
| det部分と規格化 | det部分はΦ168N、N=T∩z^−27S。全Hilbert級数、660生成元下界、退化面の405元を得る。全指標環の代数生成元は最低892個。全加群表示とliftの絶対規格化は未完成。 |

証明と仮定の正本は主原稿。具体的構成の新規性は未確認である。非多項式性はWangの分類、非CM現象とVeroneseの対照はTsuyumine、共変式加群のCM判定・1PSスペクトル系列はVan den Berghの既知結果と区別する。本件の全中間局所コホモロジーと短い奇数上界は、その構成で補助次数と指数を追い、Hilbert相反式と双対性を組み合わせた帰結である。

## 残る核心と次の一手

偶数環Aについては既知153元による生成を重さ72まで証明し、七正則元商の基底も同じ範囲で構成した。次はこの商の乗法を再帰的に保持し、L18,L30,M36,F48をさらに割って、十一式商のk≤136・総次元16958の全生成判定を完成する。源の商とD核の交換は本件の正深さ・Cartan重み条件のもとで証明済みで、商代表を実不変式へ持ち上げる明示式もある。七式商の二重次数を使う別判定は395ブロック・総次元87128である。

Aの全生成を確定してから全関係を証明し、一つのcolon `J=(q5²A:V14)`、Jの全加群関係、積 `j_i j_j/q5²` によりRを復元する。Mの生成135・総次数28、Jの生成148・総次数31により、奇数部分にも同程度の有限判定を設計できる。Mは深さ2なので、七正則元のHilbert因子をMへ直接掛けることや、環A/Iの正深さを仮定する源商定理の無条件な転用は正当化されていない。使えるのはcanonical dual K上の正則性とMの有限次数保証であり、短い奇数商計算ではH²=C(−3)の欠損を扱う必要がある。既知232元の環B58の全colon判定も並行する。q5根基除算58段・固定colon89段はB58とC*単独の双方で成立するが、B58=R自体は未証明である。導手包含にはE23を含むという追加仮定が要る。

全Rの生成136・関係272は理論保証で、実計算の範囲はAの生成72、Rの核・積・関係58のままである。Gordanの共変式から得る重さ27750の冗長な明示有限族も保持する。現在は短い停止範囲を商の乗法と有限線形代数に組み込むことを優先する。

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

Python 3.10以降とSymPy、独立な有限体階数検算にはNumPyを使用する。今回の実行環境はPython 3.12.14、SymPy 1.14.0。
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
python scripts/verify_source_quotient.py --output /tmp/e14-source-quotient.json
python scripts/verify_odd_bounds.py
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
python scripts/compute_even_quotient.py --generators /tmp/e14-generators.json --module /tmp/e14-even-module.json --max-weight 72 --output /tmp/e14-quotient4.json
python scripts/verify_even_quotient.py --generators /tmp/e14-generators.json --module /tmp/e14-even-module.json --certificate /tmp/e14-quotient4.json --output /tmp/e14-quotient4-check.json
python scripts/compute_seven_quotient.py --generators /tmp/e14-generators.json --module /tmp/e14-even-module.json --input-four /tmp/e14-quotient4.json --output /tmp/e14-quotient7.json
python scripts/compute_quadratic_coordinates.py --generators /tmp/e14-generators.json --max-weight 58 --output /tmp/e14-quadratic.json --summary /tmp/e14-quadratic-summary.md
python scripts/compute_boundary_module.py --invariants /tmp/e14-generators.json --max-weight 48
python scripts/extend_presentation.py --invariants /tmp/e14-invariants.json --generator-extension /tmp/e14-even-module.json --max-weight 58 --first-syzygies --output /tmp/e14-presentation.json
```

Plücker部分環・局所二次表示・整閉包C・同一関数体のS4の構造だけを再現する場合は、`python scripts/verify_plucker.py` を単独で実行できる。全源式をコード内に持ち、重い生成元表は不要である。`--invariants` は既存の最小生成元・低次関係との照合を追加する。

有限基礎環の再現には `verify_finite_base.py` と `compute_finite_base_relations.py` を使う。後者は重い核JSONを必要とせず、42/46最小性、二次座標、42変数の全84入力を源式から再生成する。全係数出力は約3.6 MB、通し計算は本環境で約96秒。`--minimal-only --integrality14 5` は整次数の下界を約142秒、`--minimal-only --module14 5` は二元拡大の加群商と還元係数を約136秒で再現する。`verify_boundary_models.py` は全P-chartの復元式と導手を確認する。`verify_normalization_charts.py` は二境界の全座標復元・残余二族・F15の短式を約2秒で、`compute_normalization_steps.py` は第一根基除算環の重さ24までを約4秒、`--second-step --max-weight 24` で第二段階・重さ16拡張を約36秒で再現する。`verify_two_chart_completion.py` は二つの完全なchart・新残余族を、`compute_s2_completion.py --max-weight 24 --output /tmp/s2.json` は固定colonの初回を約4秒で再現する。全反復は未実行である。

`verify_parity_completion.py` は源恒等式・23式の二重次数・導手上界の算術、七式商の395ブロックと十一式商のHilbert次元を再計算する。`verify_source_quotient.py` は入力JSONなしで七式の全微分transvectant、四式のQQ Gröbner基底の全所属証明書と55 S対、右逆の例を検算する。`verify_odd_bounds.py` は1PSの16符号型の整数計算、局所コホモロジー候補と奇数加群の次数評価を検算する。外部スペクトル系列の適用、補助次数・コホモロジー指数の追跡、双対性、一般の同型の証明は主原稿にあり、数値検算や形式証明と区別する。

`compute_even_quotient.py` は同じ153候補の源を再検査し、QQ Gröbner正規形をmod32003へ還元して全126ブロック・9030選択列の非零小行列式を得る（定数込み9031次元、72まで約172秒）。`verify_even_quotient.py` は指数tupleを使う別の正規形とNumPy消去で全選択語・全小行列式を独立に確認する。`compute_seven_quotient.py` は残る三式の積空間5156次元を除いて、七式商の実基底3875次元を得る（72まで約309秒）。全て有理数上の基底を与える証明書であり、有限体での観察だけではない。階数不足は標数零での不足の証明にはならない。再生成可能な出力JSONはGitでは追跡しない。

最初の二つと `verify_hilbert.py` は標準ライブラリのみ。他の検算と核計算はSymPyが必要。
核計算は各次数の導分行列、既得生成元の全積、関係空間を有理数上で計算する。
任意の出力先は `--summary /tmp/e14-summary.md`、全係数を含むJSONは `--output /tmp/e14-invariants.json` で指定できる。
通常は生成コードだけを保存する。境界加群の重さ48までの計算には、先に compute_even_module.py が出力する全生成元JSONを用いる。重さ40までの入力だけではR41以降の生成元が不足する。有限範囲の成功から全次数の完全性は従わない。
全Rの生成136・関係272は、有限計算とは独立の局所コホモロジー・双対性の証明による。Gordan・零和長さの証明は冗長な明示生成族の構成に用いる。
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

全中間局所コホモロジーを決める1PS論証について、外部原文のスペクトル系列、補助次数の保存、コホモロジー指数、16符号型の整数計算を点検した。canonical dualの深さ12、二重双対三角、hyper-Tor、135/165/271と全Rの136/272、導手45/58/89と反復58/89は独立に論理点検した。形式証明器による確認ではない。

商の実計算では、四式QQ Gröbner基底の所属・全S対、七式の独立全微分式、72以下の全126ブロックの非零小行列式を検算した。七式商では理想部分と商代表の双方の階数が理論値へ到達した。Hilbert次元は独立な単項式DPと有理式でも一致した。

重さ58までの生成元・関係・syzygy、局所chart、零錐、境界加群などの既存QQ計算と再現コードを保持する。今回、大規模な全関係・全syzygy計算を再実行したわけではない。個別の検証範囲、独立照合と環境上の制約は研究ノートを参照する。

七式商の72を越える基底、十一式商の全判定、Mの短い停止範囲を使う商計算、B58の全colon、Jの全加群表示、正規化の全反復は未実行。奇数59〜71の全核、58を越える全関係・syzygyも未計算。現行主稿v0.20は158頁に組版し、345ラベル・30文献に未定義参照はない。非致命的なTeX環境の診断と未実施の画像・形式検証は研究ノートに記す。PDF・SyncTeXはbuild/に生成し、Gitでは追跡しない。
