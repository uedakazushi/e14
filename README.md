# U⊕E6 偏極K3曲面の保型形式環

Kenji Hashimoto、Atsuhira Nagano、Kazushi Uedaの共同原稿を扱う研究リポジトリ。

2026-11-28 / v1.30。研究草稿・計算資産。正本は [`main`](https://github.com/uedakazushi/e14/tree/main)。

**最初に [研究方針](00_research_plan.md) と [AGENTS.md](AGENTS.md) を読む。**
対象は `P=U⊕E6(-1)` 偏極K3曲面と、直交補格子 `Q=2U⊕E8(-1)⊕A2(-1)` の保型形式環。
目標は有限個の具体的生成元と全関係式の決定、および判別式の Borcherds 積表示である。
自明指標環の最小生成族は232元・最大重さ51と確定した。この232変数に対し、重さ168以下の整数係数行列式が全関係を生成する。各式と完全性の証明は[主稿の有限表示節](papers/sections/source_presentation.tex)にある。

原稿の著者表示は Kenji Hashimoto、Atsuhira Nagano、Kazushi Ueda。
現在の編集・保存は公表の承認を意味しない。

## 現在の結論

| 対象 | 結論と確実性 |
| --- | --- |
| 周期比較・群 | `R≅A(Γ)`。適合small cone、相対Weierstrass回復、H2/H6の同変比較とHartogs延長による証明。`O⁺(Q)=Γ×{±1}`、full自明指標環は偶数部分A。 |
| 判別形式 | Θ_(E8⊕E6)/ΔのBorcherds積Φ168は重さ168、零因子H2+27H6。H6はnorm−6・divisibility3。明示的障害により比1:27が必要。係数判別式Δtは非零定数倍でΦ168²。 |
| 全体の構造 | 全Hilbert有理式と体積の独立検算、標準加群、Cl(A)=Cl(R)=Zと標準類−26/−27を得る。AはCM、a=−156、type≥321。RとMの中間局所コホモロジーはH²=C(−3)だけで、深さ2。頂点でRとMはBuchsbaum、不変量66。K=Hom_A(M,ωA)とωRは深さ12のBuchsbaum加群、不変量1。任意の非斉次局所パラメータ系でも成立する。det被覆𝒜はquasi-Gorenstein・深さ2でH²=C(−3),H¹²=C(−9)を持つ。内部次数の順序による欠損複体の分裂から、頂点でBuchsbaum・不変量67を得る。 |
| 全Veronese部分環のCM性 | R^(r)=⊕R_(rj) はr=1,3の場合だけ非CMで、その場合は深さ2・Buchsbaum不変量66。r≠1,3ではCMで、Proj R自体もCM。重さ3だけの局所コホモロジーから証明した。全指標環𝒜^(r)もすべてBuchsbaumで、不変量はr=1,3で67、r=9で1、それ以外では0（CM）。quasi-Gorensteinであることはr∣12と同値、Gorensteinであることはr∈{2,4,6,12}と同値。r∣12では標準加群は𝒜^(r)(12/r)。 |
| 奇数部分の回収 | q=q5、δ=q²、V=V14に対し `J=√(δA)=qR_odd=(δA:V)`、`R=A⊕q^{-1}J`。Aの全表示から一つの通常のcolonと加群関係・積でRを復元できる。Jの行列式表示はMの表示を13シフトして得られる。 |
| 奇偶被覆・導手 | 高さ一分岐はBcのみ、頂点では非平坦。A[q]のRへの導手は `c=IH⊕qA`、`IH=(VA:n)`。A[q]・c・M*はCM、正規化Rは深さ2。通常のM²は反射的平方Icより真に小さい。 |
| 二chartと全生成判定 | 指定50元・最大重さ48のC*で `R=C*_n∩C*_q5`。C*以後のBでは `B=R ⇔ (nB:q5)=nB`。元23零錐式も含めば `n^45R,q5^58R,((n,q5)B)^89R⊂B`。根基除算58段・固定colon89段はC*単独でも保証されるが、C*への同じ導手包含は主張しない。全反復は未実行。 |
| 偶数環の圧縮した有限判定 | 七正則元商の `4d+6e≤136,d+e≤29` の全395次数・総次元87128を認証した。十一正則元商の重さ136以下・総次元16958は別の圧縮方法で、その全実基底は未構成。 |
| 四式・七式・十一式の実基底 | 正深さの商と源のD核の同型・明示右逆を証明。別経路のQQ Gröbner正規形計算では、偶数四式商は96以下の216非定数ブロック・定数込み51895次元、七式商は15507次元（理想部分36388次元）。四式・七式の小行列式は独立検算済み。十一式商は96以下で6107次元を構成し、生成処理内で全段階の階数を確認した。 |
| 奇数商の補正・有限判定 | s≤13の正則A部分パラメータ列で、Mの正のKoszulホモロジーはC(−3)⊗Λ^(p+2)V。Hilbert補正はt³(e3−e4+…)。s≤11ではH0=C(−3)⊗Λ²V、H1=C(−3)⊗V。源のD核との比較を証明し、四式・七式・十一式で各k>27・41・87なら実際の商と同型。七式商の奇数59〜135・総次数28以下は297ブロック80282次元。十一式商は135以下16487次元、59〜135の39重さ15516次元。四式商内の実イデアル商として構成すれば、58超のH0の12次元も保持できる。 |
| 奇数商の実基底 | 四式商87以下の169ブロック・26170本の源像の独立列を別実装で確認し、奇数59〜87の94ブロック・24043次元で理論階数に到達した。七式商は同範囲7939次元、十一式商は15重さ・3433次元の実基底を構成し、いずれも独立検算済み。直接生成の到達範囲とは区別する。 |
| 有限QQモデルによる全生成 | Aは全136・総次数29以下の395成分87128次元、Mは59〜135・総次数28以下の297成分80282次元で基底を認証し、E58=A、M=T58、B58=Rが全次数で成立する。偶数は280モデル・220 QQ代数・8112座標、奇数は264モデル・204 QQ代数・7920座標。独立整数checkerは偶数339.101秒、奇数337.709秒で全域PASS。低奇数の1211次元は評価像で、N7≤58の1232次元の全基底ではない。 |
| 非分解性と低重さの関係・syzygy | 重さ58以下のQQ計算でRの232類、Aの153類、Mの103類の非分解性を確認し、全生成の認証と合わせて最小性を得る。最小関係11973個、一次syzygyの全核14585・最小13884、二次syzygyが58で初めて一次元という明示計算は58以下。元23式上の加群商も58以下で210次元。 |
| 全R・奇数部分の停止上界 | 全Rは代数生成136・全関係272。Mは元23式上で生成135・一次関係165、全A関係271、Jは148・178・284。M0=c^{-1}Mの係数総次数は28・33、Jは31・36。非CMなMの局所コホモロジーとcanonical dualから証明した。23変数上のF11〜F21はKoszul尾部、F21=P(−521)。全表示の算出は未完了。 |
| 偶数・CM加群の上界 | Aは元23式上で生成136・一次関係166、係数総次数29・34。CM加群L=(ker D)_(ell=1)は138・168、IHは148・178。各上界の仮定と証明は主稿で区別する。 |
| Jの全生成多項式 | F13_1=q5/560なので、積表のF13_1行103本からJ=q5Mの全最小生成イデアルをA153変数の有理多項式として構成した。重さ64以下・合計2838項、全源恒等式を独立検算済み。全加群関係の係数表は未展開。 |
| 元23式上の全最小加群生成族 | Aは元23式上で最小214元、最大重さ66・係数総次数11で生成される。低58の210に純八次60の3類、66の1類を加える。全136/t29の395成分・87128次元を有限QQモデルで認証し、追加二成分のQQ階数29/26・38/37で最小性を確認。 |
| 全奇数積の具体的な表示 | 全103奇数元の5356対をQQで表示し、元15変数の整数恒等式として全式を独立検算した。101二重次数ブロック、全1341512項、最大重さ102。Jの103生成式も含む。全Aの関係と全Mの加群関係の疎な展開は残る。 |
| 純八次偶数部分の完全表示 | A_gは21最小生成元・105最小関係、最大関係重さ108。P8上の28×28全最小自由表示、明示七元HSOP上の35自由基底・最大重さ78、a=-114も確定。全源恒等式、全Hilbert恒等式、行列式、120以下の全核とQQ最小性を独立検算した。 |
| 純八次全環の完全表示 | R_gは32最小生成元・342最小関係、最大関係重さ102。全11130項を保存。M_gはP8上41最小元・76最小関係（最大129）、A_g上15元・220関係（最大105、220の最小性は未主張）。既知105偶数関係・120奇数積と組み立て、四偶数元を消去する。 |
| 混合一次部分の構造 | A_1=⊕_e A_(1,e)はA_g上階数6・最小42生成の非自由な最大CM加群。T7上の明示210自由基底（最大100）を重さ130まで認証。42元の関係核はT7上自由階数1260・最大130で、全A_g関係の生成上界130。P8上の最小Betti数は162対162、t0=82・t1=142。1260関係および162×162最小微分の全係数は未構成。 |
| 混合二次部分の理論 | A_2はA_g階数21の最大CM加群。T7上自由階数735・最高重さ116で、全自由シフトを全Hilbert有理式から決定した。735具体的自由基底の構成は未実施。 |
| 固定した高い係数次数の障害 | A_3=⊕_e A_(3,e)のT7 Hilbert分子はe=22で−1、23・24で−3なので非CM。全AのCM性とは異なる主張であり、固定次数の自由性を一律に仮定できない。 |
| 全次数の最小生成族と全関係上界 | Rは232元・最大重さ51、Aは153元・最大重さ54、Mは103個のA加群元・最大重さ51で最小生成される。J=q5Mも103元・最大重さ64。指定した生成族の全関係上界はR168・A166・M171・J184。232変数S上の射影次元は230、最終自由加群はS(−6632)で、その前十段もKoszul尾部で決まる。全関係式・全syzygyの算出を意味しない。 |
| 完全表示した部分環 | Gr(2,8)の28元70式、二次整閉包CとS4,S5、全P-chartの有限正規化と導手を具体化。42最小元の有限双有理基礎環Bredの全核は84入力式の飽和で指定。飽和と全正規化の展開は未実行。 |
| 保持する障害・具体例 | C14はR1だが非S2。P根基除算第二段階≤24にも重さ16の不足が残る。固定十元を含むHSOPの和≥1204で、全自由基底を使う方法は生成136を改善しない。二次共役はRを保たない。 |
| det部分と規格化 | det部分はΦ168N、N=T∩z^−27S。全Hilbert級数、660生成元下界、退化面の405元を得る。全指標環の代数生成元は最低892個。全重さでdet加群の生成304・加群関係355、全指標環の生成304・全関係608以下の表示を得た。最小化とliftの絶対規格化は未実施。 |

証明と仮定の正本は主原稿。具体的構成の新規性は未確認である。非多項式性はWangの分類、neat群の一般定理とSiegelの全Veronese非CM例はTsuyumine、共変式加群のCM判定・1PSスペクトル系列はVan den Berghの既知結果と区別する。全中間局所コホモロジーから本件の次数上界・商の補正・Buchsbaum不変量を導く。Buchsbaumの特徴付けと不変量公式はGoto–Yoshida `2にも再録された標準結果、Koszul Euler重複度公式はSerreの既知結果として引用する。

## 残る核心と次の一手

自明指標環Rの全最小生成族232元・最大重さ51、偶数環Aの153元・最大重さ54、奇数加群Mの103元・最大重さ51は確定した。主稿 `inv:direct-even-generation-certified`, `odd:direct-generation-certified` が全生成の認証を、`odd:minimal-generators-and-relation-bounds` が最小性と関係上界を述べる。証明は、構造からの136/135・係数総次数29/28の停止保証、全有限範囲の非零minor、既知58以下の生成性と非分解性、次数付きNakayamaの補題を組み合わせる。有限区間で新元が見つからなかったという観察による結論ではない。

[有限表示の定理](papers/sections/source_presentation.tex)は232元から直接、元の15変数の乗法と導分で定まる全関係を与える。各行列式は元の源で消え、重さ168以下の任意の関係がそれらの倍の和になる。添字は零式・重複を含め41,885,662,469個ある。系は偶数環153元と奇数加群103元にも適用できる。次の計算課題は、用途に合わせて混合関係の疎な係数と最小代表を抽出することである。

重さ168だけで232変数の単項式は215,958,656,370個あるため、全単項式の一律列挙は計算量の障害を持つ。係数二重次数、七式商の実基底、元23式上の加群構造と既知58以下の関係を使って圧縮する。有限体の基底証明書から有理関係の係数を無検証で読み取らず、QQでの復元・パラメータ倍の持ち上げ・源恒等式の検査を行う。Rの各重さの全核・最小関係・一次syzygyの明示計算は58までである。全奇数積の具体化に加え、純八次全環R_gの32元・342最小関係による全表示を得た。混合一次A_1はT7上210自由基底が明示でき、42生成元の関係核はT7上自由階数1260・最大重さ130となる。次にはこの1260関係の係数をQQで復元して源恒等式で検査し、A_g係数の最小関係を選ぶ。P8上の162対162の全Betti数も確定したが、微分行列の全係数とは区別する。A_2は理論的にT7自由735・最高116であるが、その具体的基底は未構成である。A_3は非CMであり、固定した全五次係数次数に自由性を仮定しない。

Aの全P23加群生成系214個・最大重さ66が確定し、A7の加群関係は七式の正則性によりAの関係へ持ち上がる。M側には別に35次元（重さ33〜55）のTor1補正があり、商の関係の持ち上げと共に保持する。これは最小関係35個の追加を意味せず、既存の低関係を選択したP23表示へ変換して像を確認する必要がある。

低奇数の保存像1211次元は、N7≤58の1232次元の全基底ではない。差21とH0の長さの一致だけから評価核=H0や七式源比較核T7=H0とは結論しない。全生成の証明はこの低次数の忠実性を使わず、既知58以下を起点とする。別経路の四式・七式・十一式の実基底は偶数96・奇数87までで、直接七式生成の全域認証とは別の計算資産として保持する。奇数十一式の59〜87・3433次元は独立検算済みで、残る89〜135の24重さ・12083次元を必要な乗法や関係の検査に使える。全135の四式入力には総次数33までの全二重次数が必要である。

J=(q5²A:V14)による回復、より小さいC*からの正規化反復、det部分の最小加群表示、liftと判別式の絶対規格化は引き続き有効な課題である。B58=R自体は確定しているので、その固定colon等式は既存の同値判定から従う。構造結果の公表準備は全関係の構成と並行するが、新規性の確認、著者の公表承認、論文の物理的な分割は別に扱う。

## 現行資料

- [研究方針](00_research_plan.md)：目標、達成基準、優先順位、一般原則・保存許可。
- [研究ノート](notes/research_notes.md)：壁の具体例、有限表示の計算方針、標準加群・深さの依存、一次資料と検証範囲。
- [主原稿](papers/e14.tex)：日本語LuaLaTeX。本文を `papers/sections/` に分割。
- [文献](papers/references.bib)：使用する一次資料に限定。
- [計算コード](scripts/)：正確な核計算、chart変換、根の射影、障害形式、small-cone壁の再現。

旧稿・汎用マクロ・出力付きnotebookの有効な内容は上記へ統合し、再生成可能な大量出力は追跡しない。
研究全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。

## 再生成

Python 3.10以降とSymPy、独立な有限体階数検算にはNumPy、厳密な積表示と整数多項式検算にはpython-flintを使用する。実行環境はPython 3.12.14、SymPy 1.14.0、python-flint 0.9.0。
必要なら `python -m pip install -r requirements.txt` で依存を入れ、repo直下から以下を実行する。
`compute_invariants.py` 内の変数 `f0,…,f5,g0,…,g7,c` は本文の `a0,…,a5,b0,…,b7,c` に対応する。

```bash
python scripts/source_determinants.py --catalog
python scripts/source_determinants.py --verify-through 40
python scripts/source_determinants.py --block 4 4 --output /tmp/e14-weight28-block.json
python scripts/source_determinants.py --block 14 2
python scripts/determinant_generators.py --catalog
python scripts/determinant_generators.py --verify-through 195
python scripts/determinant_generators.py --monomial 0 0 0 0 0 0 0 0 0 0 0 0 0 0 27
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
python scripts/verify_odd_quotient_dimensions.py --output /tmp/e14-odd-quotient-dimensions.json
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
python scripts/compute_even_quotient.py --generators /tmp/e14-generators.json --module /tmp/e14-even-module.json --max-weight 96 --native --compact --output /tmp/e14-quotient4.json
python scripts/verify_even_quotient.py --generators /tmp/e14-generators.json --module /tmp/e14-even-module.json --certificate /tmp/e14-quotient4.json --output /tmp/e14-quotient4-check.json
python scripts/compute_seven_quotient.py --generators /tmp/e14-generators.json --module /tmp/e14-even-module.json --input-four /tmp/e14-quotient4.json --max-weight 96 --native --compact --output /tmp/e14-quotient7.json
python scripts/verify_seven_quotient.py --generators /tmp/e14-generators.json --module /tmp/e14-even-module.json --input-four /tmp/e14-quotient4.json --certificate /tmp/e14-quotient7.json --output /tmp/e14-quotient7-check.json
python scripts/compute_eleven_quotient.py --generators /tmp/e14-generators.json --module /tmp/e14-even-module.json --input-four /tmp/e14-quotient4.json --input-seven /tmp/e14-quotient7.json --max-weight 96 --native --output /tmp/e14-quotient11.json
python scripts/compute_odd_quotient.py --generators /tmp/e14-generators.json --module /tmp/e14-even-module.json --max-weight 87 --native --output /tmp/e14-odd-quotient4.json
python scripts/verify_odd_quotient.py --generators /tmp/e14-generators.json --module /tmp/e14-even-module.json --certificate /tmp/e14-odd-quotient4.json --output /tmp/e14-odd-quotient4-check.json
python scripts/compute_odd_seven_quotient.py --generators /tmp/e14-generators.json --module /tmp/e14-even-module.json --input-four /tmp/e14-odd-quotient4.json --max-weight 87 --native --compact --output /tmp/e14-odd-quotient7.json
python scripts/verify_odd_seven_quotient.py --generators /tmp/e14-generators.json --module /tmp/e14-even-module.json --input-four /tmp/e14-odd-quotient4.json --certificate /tmp/e14-odd-quotient7.json --output /tmp/e14-odd-quotient7-check.json
python scripts/compute_quadratic_coordinates.py --generators /tmp/e14-generators.json --max-weight 58 --output /tmp/e14-quadratic.json --summary /tmp/e14-quadratic-summary.md
python scripts/compute_boundary_module.py --invariants /tmp/e14-generators.json --max-weight 48
python scripts/extend_presentation.py --invariants /tmp/e14-invariants.json --generator-extension /tmp/e14-even-module.json --max-weight 58 --first-syzygies --output /tmp/e14-presentation.json
```

Plücker部分環・局所二次表示・整閉包C・同一関数体のS4の構造だけを再現する場合は、`python scripts/verify_plucker.py` を単独で実行できる。全源式をコード内に持ち、重い生成元表は不要である。`--invariants` は既存の最小生成元・低次関係との照合を追加する。

有限基礎環の再現には `verify_finite_base.py` と `compute_finite_base_relations.py` を使う。後者は重い核JSONを必要とせず、42/46最小性、二次座標、42変数の全84入力を源式から再生成する。全係数出力は約3.6 MB、通し計算は本環境で約96秒。`--minimal-only --integrality14 5` は整次数の下界を約142秒、`--minimal-only --module14 5` は二元拡大の加群商と還元係数を約136秒で再現する。`verify_boundary_models.py` は全P-chartの復元式と導手を確認する。`verify_normalization_charts.py` は二境界の全座標復元・残余二族・F15の短式を約2秒で、`compute_normalization_steps.py` は第一根基除算環の重さ24までを約4秒、`--second-step --max-weight 24` で第二段階・重さ16拡張を約36秒で再現する。`verify_two_chart_completion.py` は二つの完全なchart・新残余族を、`compute_s2_completion.py --max-weight 24 --output /tmp/s2.json` は固定colonの初回を約4秒で再現する。全反復は未実行である。

`verify_parity_completion.py` は源恒等式・23式の二重次数・導手上界の算術、七式商の395ブロックと十一式商のHilbert次元を再計算する。`verify_source_quotient.py` は入力JSONなしで七式の全微分transvectant、四式のQQ Gröbner基底の全所属証明書と55 S対、右逆の例、四式の源正則性の初期単項式判定とτijのD閉性・次数・源での消失を検算する。`verify_odd_bounds.py` は1PSの16符号型の整数計算、局所コホモロジー候補と奇数加群の次数評価を検算する。`verify_odd_quotient_dimensions.py` は奇数商のKoszul補正、七式の297ブロック、十一式商、13元パラメータ系の不変量66・1・67の算術を検算する。外部スペクトル系列の適用、補助次数・指数の追跡、双対性、Buchsbaum性、一般の同型の証明は主原稿にあり、数値検算や形式証明と区別する。

`compute_even_quotient.py` は153候補の源を再検査し、QQ Gröbner正規形をmod32003へ還元して階数証明書を作る。96以下で216非定数ブロック・定数込み51895次元に到達した。`verify_even_quotient.py` は指数tupleによる別の正規形とNumPy消去で全51894選択語の小行列式を独立に検査した。七式商は残る三式の積空間36388次元を除き、15507次元となる。`verify_seven_quotient.py` は理想基底と商代表を合わせた小行列式を別実装で検査する。十一式商は検証済み小行列式への忠実な射影で七式座標を作り、追加四式を順に割って6107次元を構成した。各段階の理論Hilbert次元に到達し、72以下ではPython/nativeの全乗法列・選択語・pivotも一致した。96全体の十一式商を別checkerで再検算したものではない。非零小行列式はQQ上の独立性を保証し、階数不足は標数零での不足の証明とは解釈しない。

`compute_odd_quotient.py` は同じ入力の103奇数元と153偶数候補の積を四式商へ写す。低次数の源の核と実際の商の差を保持し、重さ59以上で忠実性とHilbert次元を使って生成性を判定する。`verify_odd_quotient.py` は全候補を独立に再構成し、別の正規形と階数計算で証明書を検査する。上記コマンドの指定次数は再生成・延長の入力であり、実際に完了・独立検算した範囲は下の検証状態と研究ノートで確認する。検証に必要な現行の入力・基底語・pivotの証明書は `certificates/` にgzip圧縮して保持する。それ以外の大量の再生成可能出力は追跡しない。

現在の証明書だけを再検算する場合は、低重さの生成元選別からやり直す必要はない。次のコマンドで入力2件と現行の商・有限代数の証明書を展開できる。圧縮前後のSHA256と現行入力の参照を全て検査し、異なる内容の既存ファイルは上書きしない。完全な再生成には上記のコマンドを使う。

```bash
python scripts/restore_certificates.py --output-dir /tmp/e14-certified
python scripts/verify_even_quotient.py --generators /tmp/e14-certified/inputs/generators.json --module /tmp/e14-certified/inputs/even-module.json --certificate /tmp/e14-certified/even-four.json --output /tmp/e14-certified/even-four-check.json
python scripts/verify_odd_seven_quotient.py --generators /tmp/e14-certified/inputs/generators.json --module /tmp/e14-certified/inputs/even-module.json --input-four /tmp/e14-certified/odd-four.json --certificate /tmp/e14-certified/odd-seven.json --output /tmp/e14-certified/odd-seven-check.json
```

有限QQ代数による七式商の別経路では `python-flint==0.9.0` により有理行列の認証を高速化できる。今回追加した積表示の生成・独立検算では同依存を使用する。SymPy参照経路もあるが、78次元モデル全体の非FLINT実行時間は未測定である。QQモデルの再生成・有理認証と、保存語の独立再評価・小行列式検査を分ける。直接生成器の任意オプション `--exact-blas` は整数範囲と内積の上界を確認したbinary64演算を使う高速化であり、最終checkerは整数演算の経路を使う。

```bash
python -m pip install python-flint==0.9.0
python scripts/compute_fiber_quotient.py --generators /tmp/e14-certified/inputs/generators.json --module /tmp/e14-certified/inputs/even-module.json --seven /tmp/e14-certified/even-seven.json --max-weight 96 --a5 64 --b8 64 --b7 3 --b7-b0-samples 15 --output /tmp/e14-fiber-check.json
python scripts/compute_even_fiber_generation.py --generators /tmp/e14-certified/inputs/generators.json --module /tmp/e14-certified/inputs/even-module.json --max-weight 136 --max-total 29 --b7 12 --b7-b0-samples 6 --extra-b8 80 --fiber-workers 3 --exact-blas --output /tmp/e14-even-direct.json
python scripts/compute_odd_fiber_generation.py --generators /tmp/e14-certified/inputs/generators.json --module /tmp/e14-certified/inputs/even-module.json --max-weight 135 --max-total 28 --b7 12 --b7-b0-samples 6 --extra-b8 64 --fiber-workers 3 --exact-blas --output /tmp/e14-odd-direct.json
python scripts/verify_fiber_generation.py --generators /tmp/e14-certified/inputs/generators.json --module /tmp/e14-certified/inputs/even-module.json --certificate /tmp/e14-even-direct.json --model-workers 3 --output /tmp/e14-even-direct-check.json
python scripts/verify_fiber_generation.py --generators /tmp/e14-certified/inputs/generators.json --module /tmp/e14-certified/inputs/even-module.json --certificate /tmp/e14-odd-direct.json --model-workers 3 --output /tmp/e14-odd-direct-check.json
python scripts/compute_odd_eleven_quotient.py --generators /tmp/e14-certified/inputs/generators.json --module /tmp/e14-certified/inputs/even-module.json --input-four /tmp/e14-certified/odd-four.json --input-seven /tmp/e14-certified/odd-seven.json --max-weight 87 --native --output /tmp/e14-odd-eleven.json
python scripts/verify_odd_eleven_quotient.py --generators /tmp/e14-certified/inputs/generators.json --module /tmp/e14-certified/inputs/even-module.json --input-four /tmp/e14-certified/odd-four.json --input-seven /tmp/e14-certified/odd-seven.json --certificate /tmp/e14-odd-eleven.json --output /tmp/e14-odd-eleven-check.json
```

上の直接生成コマンドは、認証済みの全136/135の表現族を指定する。`--extra-b8` は従来のモデルと座標の後に異なるb8特殊化を追加し、`--fiber-workers` はQQモデルの構築だけを並列化する。任意の `--basis-proposals` は保存語を提案として読み、現在の下位基底から画像を再計算し、新しいminorが非零の場合だけ高次数基底に採用する。低奇数では旧像のspanningを仮定せず、全種と残る積を調べる。提案ファイルを使わない上の実行でも同じ全生成判定を再現でき、独立checkerには提案ファイルは不要である。`compute_fiber_quotient.py` の既知語再評価は同梱の `even-seven.json` から再生成でき、専用の旧評価証明書を必須入力としない。

純八次奇数加群と全環、および混合一次の自由基底・全最小Betti数は次で生成・検査する。最初に上の `restore_certificates.py` で現行入力を展開する。保存証明書の検査だけなら `verify_` の行を使う。全核の有限停止上界は主稿の証明を入力とし、checker単独が外部の構造定理まで形式証明するわけではない。

```bash
python scripts/compute_pure_odd_module.py --generators /tmp/e14-certified/inputs/generators.json --parameter-quotient /tmp/e14-certified/even-parameters.json --output /tmp/e14-pure-odd-P8-module.json
python scripts/verify_pure_odd_module.py --generators /tmp/e14-certified/inputs/generators.json --parameter-quotient /tmp/e14-certified/even-parameters.json --certificate /tmp/e14-certified/pure-odd-P8-module.json --output /tmp/e14-pure-odd-P8-check.json
python scripts/compute_pure_odd_relations.py --generators /tmp/e14-certified/inputs/generators.json --module /tmp/e14-certified/inputs/even-module.json --odd-parameter-certificate /tmp/e14-certified/pure-odd-P8-module.json --output /tmp/e14-pure-odd-Ag-relations.json
python scripts/verify_pure_odd_relations.py --generators /tmp/e14-certified/inputs/generators.json --module /tmp/e14-certified/inputs/even-module.json --odd-parameter-certificate /tmp/e14-certified/pure-odd-P8-module.json --certificate /tmp/e14-certified/pure-odd-Ag-relations.json --output /tmp/e14-pure-odd-Ag-check.json
python scripts/compute_pure_octic_ring.py --generators /tmp/e14-certified/inputs/generators.json --even-algebra /tmp/e14-certified/pure-octic-algebra.json --odd-relations /tmp/e14-certified/pure-odd-Ag-relations.json --odd-products /tmp/e14-certified/odd-products.json --output /tmp/e14-pure-octic-full-ring.json
python scripts/verify_pure_octic_ring.py --generators /tmp/e14-certified/inputs/generators.json --even-algebra /tmp/e14-certified/pure-octic-algebra.json --odd-relations /tmp/e14-certified/pure-odd-Ag-relations.json --odd-products /tmp/e14-certified/odd-products.json --certificate /tmp/e14-certified/pure-octic-full-ring.json --output /tmp/e14-pure-octic-full-ring-check.json
OPENBLAS_NUM_THREADS=2 python scripts/compute_mixed_linear_free.py --generators /tmp/e14-certified/inputs/generators.json --module /tmp/e14-certified/inputs/even-module.json --pure-octic /tmp/e14-certified/pure-octic-module.json --exact-blas --output /tmp/e14-mixed-linear-free.json
OPENBLAS_NUM_THREADS=1 python scripts/verify_mixed_linear_free.py --generators /tmp/e14-certified/inputs/generators.json --module /tmp/e14-certified/inputs/even-module.json --pure-octic /tmp/e14-certified/pure-octic-module.json --certificate /tmp/e14-certified/mixed-linear-free.json --output /tmp/e14-mixed-linear-free-check.json
```

混合一次の独立検算は68.643秒で全PASSした。検査は、全e≤21の210自由基底の源minorと、P8最小Betti数を決める零ファイバー乗法を扱う。特にe=11,12,13の非最大階数はQQで検査する。出力は162×162微分や1260自由関係の全係数を含まない。A_3の非CM障害は同checkerの独立な整数character計算で検査する。

各証明書の次数範囲と独立検算の状態は `certificates/manifest.json` に記載する。`even-direct.json` は偶数136・総次数29以下の全395成分、`odd-direct.json` は奇数135・総次数28以下の全372行を持ち、後者の高297成分が全生成判定を担う。両方とも全モデル・保存語・小行列式の独立整数検算済みである。圧縮サイズとSHA256はmanifestを正本とする。保存証明書の検査には上のcheckerの `--certificate` をそれぞれ `/tmp/e14-certified/even-direct.json` と `/tmp/e14-certified/odd-direct.json` へ変更する。七式・十一式の別経路の入力hashも同梱資料と一致する。圧縮ファイルの整合性確認、数学的な階数の独立再検算、生成処理内の検算は区別する。

奇数積は次で再生成・独立検算する。保存積表は全5356対・1341512項を重複なく持つ。全式を元15変数の整数多項式として検査し、関係の係数を有限体から無検証で推定しない。全係数表を現行入力へ照合して回収し、今回の独立再検算は107.593秒でPASSした。全5356係数の生成処理自体を今回再実行したわけではない。

```bash
python scripts/odd_product_presentation.py --generators /tmp/e14-certified/inputs/generators.json --module /tmp/e14-certified/inputs/even-module.json --max-weight 102 --batch-size 256 --exact-blas --output /tmp/e14-odd-products102.json
python scripts/verify_odd_products.py --generators /tmp/e14-certified/inputs/generators.json --module /tmp/e14-certified/inputs/even-module.json --certificate /tmp/e14-certified/odd-products.json --max-weight 102 --output /tmp/e14-certified/odd-products-check.json
python scripts/compute_pure_octic_products.py --generators /tmp/e14-certified/inputs/generators.json --module /tmp/e14-certified/inputs/even-module.json --output /tmp/e14-pure-octic-products.json
python scripts/verify_odd_products.py --generators /tmp/e14-certified/inputs/generators.json --module /tmp/e14-certified/inputs/even-module.json --certificate /tmp/e14-pure-octic-products.json --pure-octic --max-weight 102 --output /tmp/e14-pure-octic-products-check.json
```

元23式上の214個の最小加群生成族は次で再現する。独立checkerは入力二件と現在の証明書からQQモデル・実際の理想積を再構成し、上界を与える全minorと60/66のQQ下界を検査する。

```bash
python scripts/compute_even_parameter_quotient.py --generators /tmp/e14-certified/inputs/generators.json --module /tmp/e14-certified/inputs/even-module.json --basis /tmp/e14-certified/even-direct.json --max-weight 136 --max-total 29 --fiber-workers 3 --exact-blas --certify-pure-octic-weights 60 66 --output /tmp/e14-even-parameters.json
python scripts/verify_even_parameter_quotient.py --generators /tmp/e14-certified/inputs/generators.json --module /tmp/e14-certified/inputs/even-module.json --certificate /tmp/e14-certified/even-parameters.json --model-workers 3 --output /tmp/e14-even-parameters-check.json
```

純八次偶数部分の全表示は次で再生成・独立検算する。P8上の28関係と35自由基底の証明書、21代数元に対する105関係の証明書は、どちらも現行入力だけで再現できる。代数表示の全核性はP8表示からの関係上界120にも依存する。`--check-minimality` は旧関係倍のQQ階数を実計算して105式の最小性も検査する。checkerの行は復元した保存済み証明書を検査する。直前の再生成結果を検査する場合は、`--certificate` をproducerの出力先に置き換える。

```bash
python scripts/compute_pure_octic_relations.py --generators /tmp/e14-certified/inputs/generators.json --parameter-quotient /tmp/e14-certified/even-parameters.json --max-degree 20 --output /tmp/e14-pure-octic-module.json
python scripts/verify_pure_octic_relations.py --generators /tmp/e14-certified/inputs/generators.json --parameter-quotient /tmp/e14-certified/even-parameters.json --certificate /tmp/e14-certified/pure-octic-module.json --output /tmp/e14-pure-octic-module-check.json
python scripts/compute_pure_octic_algebra.py --generators /tmp/e14-certified/inputs/generators.json --module /tmp/e14-certified/inputs/even-module.json --output /tmp/e14-pure-octic-algebra.json
python scripts/verify_pure_octic_algebra.py --generators /tmp/e14-certified/inputs/generators.json --module /tmp/e14-certified/inputs/even-module.json --certificate /tmp/e14-certified/pure-octic-algebra.json --check-minimality --output /tmp/e14-pure-octic-algebra-check.json
```

四式商の `--resume` は保存された全候補語・pivotを再計算し、入力の同一性も検査してから先へ進む。`--native` を指定すると、`source_quotient_kernel.py` が同名のC++17ソースを使い、有限体上の正確な演算を行う。C++17コンパイラ（環境変数 `CXX`、未指定なら `g++`）はこの任意の高速化だけに必要で、共有ライブラリは `build/native/` に生成される。`--compact` はnative実装での多項式の圧縮格納を選ぶ。参照実装との照合と保存済み証明書の再検査の例は次のとおり。

```bash
python scripts/verify_source_quotient_kernel.py --input /tmp/e14-quotient4.json --generators /tmp/e14-generators.json --module /tmp/e14-even-module.json --compact --output /tmp/e14-native-check.json
python scripts/compute_even_quotient.py --generators /tmp/e14-generators.json --module /tmp/e14-even-module.json --resume /tmp/e14-quotient4.json --max-weight 96 --native --compact --output /tmp/e14-quotient4-96.json
```

十一式商の全範囲へ進む際は、四式・七式商に保型重さごとの全二重次数が必要である。`compute_even_quotient.py` の `--max-total` は、目標重さ136なら少なくとも34に設定する。元の生成上界にある総次数29だけで切った証明書は、この十一式商の経路には使用しない。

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

全中間局所コホモロジーを決める1PS論証について、外部原文のスペクトル系列、補助次数の保存、コホモロジー指数、16符号型の整数計算を点検した。canonical dualの深さ12、二重双対三角、hyper-Tor、135/165/271と全Rの136/272、導手45/58/89と反復58/89は独立に論理点検した。奇数商の二つのスペクトル系列、源の有限個の例外次数、任意の局所パラメータ系でのBuchsbaum不変量66・1、全指標環の欠損複体の分裂・不変量67と全Veroneseの分類も独立点検した。形式証明器による確認ではない。

商の別経路では、四式QQ Gröbner基底の所属・全S対、七式の独立全微分式、偶数96以下の全216非定数ブロックの非零小行列式を検算した。七式商の理想部分と商代表は独立検算済みで、十一式商96以下は生成処理内の全段階を確認した。奇数四式87以下の169ブロック・26170列と七式59〜87の94ブロック・7939次元も独立検算済み。奇数十一式59〜87の3433次元は、独立tuple正規形とNumPy座標変換・消去で全94 source minor・15 quotient minor・60段階を検査しPASS（827.158秒）。直接生成の全域は、偶数395成分・87128次元を339.101秒、奇数372行・81493語（高297成分80282、低像1211）を337.709秒で独立整数検算し、全理論次元・モデルhash・minorが一致した。偶数の七パラメータのQQ所属恒等式も検査した。

重さ58までの生成元・関係・syzygy、局所chart、零錐、境界加群などの既存QQ計算と再現コードを保持する。今回、大規模な全関係・全syzygy計算を再実行したわけではない。個別の検証範囲、独立照合と環境上の制約は研究ノートを参照する。

偶数136・奇数135までの有限判定とその独立整数検算は完了した。全生成族の最小性は既知58以下のQQ非分解性にも依存する。全Rについて58を越える全重さの最小関係表・全syzygy、Jの最小関係表、C*からの正規化の全反復、detの最小表示は未構成である。純八次全環R_gは32元342最小関係の全有限表示まで完成しているが、混合係数を含む全Rについて全生成の完了を全有限表示の完成とはしない。最新の組版結果、非致命的なTeX環境の診断、未実施の形式検証は研究ノートに記す。PDF・SyncTeXはbuild/に生成し、Gitでは追跡しない。
