# U⊕E6 偏極K3曲面の保型形式環

Kenji Hashimoto、Atsuhira Nagano、Kazushi Uedaの共同原稿を扱う研究リポジトリ。

2026-11-27 / v1.15。研究草稿・計算資産。正本は [`main`](https://github.com/uedakazushi/e14/tree/main)。

**最初に [研究方針](00_research_plan.md) と [AGENTS.md](AGENTS.md) を読む。**
対象は `P=U⊕E6(-1)` 偏極K3曲面と、直交補格子 `Q=2U⊕E8(-1)⊕A2(-1)` の保型形式環。
目標は有限個の具体的生成元と全関係式の決定、および判別式の Borcherds 積表示である。
全保型形式環の有限表示はまだ完成していない。

原稿の著者表示は Kenji Hashimoto、Atsuhira Nagano、Kazushi Ueda。
現在の編集・保存は公表の承認を意味しない。

## 現在の結論

| 対象 | 結論と確実性 |
| --- | --- |
| 群と次数 | `O⁺(Q)=Õ⁺(Q)×{±1}`。stable/fullの粗周期商は同じで、full自明指標環はstable環の偶数部分。格子による証明を記載・点検済み。 |
| 指標 | GHSの可換化定理の仮定を確認し、stable群の指標は自明指標とdetの二つ、stable特殊直交群の非自明な指標は存在しない。 |
| Borcherds積 | `Θ_(E8⊕E6)/Δ` を入力とする重さ168の形式 `Φ168` を明示。領域上の零因子は `H2+27H6`。`H6` はnorm −6、divisibility 3の鏡に限る。 |
| 障害 | A2 thetaのSerre微分から `b=27a` を証明。二種類の鏡に零・極が支持される積は `Φ168` の冪に限られる。Bruinierの逆定理による有限位数指標の形式への拡張も記載。純 `H2`、純 `H6`、被約 `H2+H6` の正倍を零因子とする形式は存在しない。 |
| det部分 | `M_*(Γ,det)=Φ168·N`、`N=T∩z^-27 S`。全Hilbert級数と有限生成性を得る。`A(Γ₀)=R⊕Φ168N` は二次拡大の正規化であり、det部分には最低660個のR加群生成元が必要。二次元の退化面から405元を明示。さらに評価核から重さ213・214・215の非分解det形式を各7元、重さ216を6元、短い式で指定。重さ249の既知の非分解元も保持する。 |
| 周期比較と係数環 `R` | 適合small cone、相対Weierstrass回復、H2/H6でのHodge同次函数の比較とHartogs延長により `R≅A(Γ)` を証明。Rは有限生成正規環で、二つの局所多項式環の交差とreductive不変式による表示を持つ。 |
| 十三次元のPlücker部分環 | 具体的な28形式で生成されるS3を70個のPlücker関係で完全表示し、次数を忘れるとGr(2,8)のアフィン錐となる。Frac R/Frac S3は正確に二次。重さ60の明示形hを逆にするとR_hはS3_h上の明示形F32一元・一つのモニック二次式で表示される。一方、頂点上に閉じたA¹を含むためRはS3上有限でない。源の式・Jacobian・復元式をQQで検算し、論理も独立点検した。 |
| 整閉包と同一関数体の部分環 | S3のFrac R内整閉包Cを、重さ67の源多項式Y67を加えた29元・71式、Y67²=15G134で完全表示。G134を明示して既約性を証明した。Z54=Y67/q5∈Rを加えたS4も29元・71式で完全表示され、Frac S4=Frac R、C⊊S4⊊R。S4_h=R_hだがRはS4上も有限でない。 |
| 境界の追加元と完全表示 | 源で h=70000c²a5³H D16² と因数分解し、Rの四つの境界素因子と付値を決定。Z54=30n24 T30 と分解し、S5=S3[T30]を29元・71式で完全表示した。C⊊S4⊊S5⊊Rで、RはS5上も非有限。S3[V14,W22]は30元・73式で完全表示されるが非正規である。 |
| 広い開集合での全表示と正規化 | L26=D16(8c²a4−5a5b7)を明示し、R_P=S4_(Pn)[L26]をS3_(Pn)上の二元・二式で完全表示。q1Pn上では有限正規化と導手(q5,d40)=q5Rを決定。q1を逆にしない範囲では実際のA¹ファイバーがあり非有限。S4,S5の非正規性を重さ58の積分元Theta58で示した。 |
| 全P-chartの有限正規化 | 重さ16のQ4を加えたBQ=S3_(Pn)[Q4]=S3_(Pn)[J14]に対し、重さ42のUpsilon42を明示。局所多項式環D上でR_P=D⊕D Upsilon42、BQ=D⊕q1q5D Upsilon42と完全表示し、導手はq1q5R_P。q1を逆にする制限を外せた。BQ[Z54]の導手は(q4,q5)R_P。BQ[Z54]には高さ二で深さ1のS2障害が残る。Q4,Q5,J18,M16の四形式まで加えるとR_Pを生成し、Bred_P=Bfin_P=R_PとなることをBézout恒等式と大域復元式で証明した。 |
| 全環を回収する42元の有限な基礎環 | S3に15形式を加えたBredを構成。零錐式の冪所属と16個の省略反例をQQで確認した。p57=175616q5 K_(4,3)を除き、全積の階数からBredは正確に42最小元・最大重さ42と確認。RはBredの有限正規化。元Bfin=S3[23式]は46最小元で、Bred⊊Bfin⊊Rである。全Rの生成元数が42という主張ではない。 |
| 基礎環の全関係の指定 | Bredの42変数に対し、70Plücker式、13一次式、1二次式の計84式を二次座標から構成し、q1q5Pnで飽和すると全核を得る。全84式を多項式として出力しQQで検算済み。最大重さ580。84式は飽和前の入力数で、飽和のGröbner基底と正規化の全展開は未実行。 |
| 余次元一の正規化 | C14=Bred[U14,V14]はq1q5上とnq1G22上で全Rに一致し、P上の一致と合わせ全高さ一素点を覆う。G22=42q1E14−260q1V14+7q4q2。C14はR1を満たすがS2を満たさず、全Rはこの三局所環の交叉。全座標復元と有限加群の証明を独立点検済み。 |
| 根基除算の第二段階 | PRは被約、B=RとB/PB被約が同値。有限停止する根基除算の第一・第二段階を重さ24まで決定。第二段階の増分はF15,G17とq1F15で、Y16はなお入らず最低三段階、P導手指数N≥3。第一加群を33まで用いる縮約補題と全所属証明書を再現可能。 |
| 低重さの整関係と残余族 | C14はBred[U14]、Bred[E14]上で1,V14,V14²の正確に三加群元で生成される。Bred上の加群生成元は最低13個。R14のBred14にない全形式のモニック整次数は6以上。F15はC14上正確に二次。C15=C14[F15]はBred[E14]上で1,V14,F15の最小三加群元と短い乗法表を持つが、重さ16の次元3<5によりC15⊊R。q5上に二つの不足の族を構成し、A20の追加後にもF32で回収される尖点パラメータが残る。 |
| 二つの完全なchart | F32,X30,X46,Y48で全q5-chartを十三形式によるLaurent多項式環として完全表示。L26,T30で全n-chartも十三形式による多項式局所化。C*=C14[六形式]は指定50元・最大重さ48で、R=C*_n∩C*_q5。A20,F32だけでは不足する新しい族も構成。 |
| 固定colonによるS2化 | 残る支持はV(n,q5)。B=R⇔(nB:q5)=nB⇔(n,q5)正則列。Bnext=B[(nB:q5)/n]は有限停止。成分別分母上界と生成重さ27750から高々18499段、58以下は37段の理論保証。初回≤24はC*[F15]で、全生成は未完了。全導手指数の上界とは区別する。 |
| 重さ16の不足元 | X16,Y16を短いtransvectantと全源多項式で指定し、4PX16+K39=0。C15[X16,Y16]の最小加群数≥10、任意のC15外の重さ16形式のモニック整次数≥4。Y16は第二P根基除算段階にも入らない。 |
| 二次座標と境界の分母 | 既知の源生成元を1,Bと1,Z54の二次基底へ変換する厳密算法を実装。q5付値を局所冪零微分deltaの次数で正確に求める補題を証明。既知232元すべてをQQで表示し、K=Frac S3内18元、両係数共通分母の最大指数はB基底で(12,6,14)、Z54基底で(11,6,15)。69元の全係数・276付値を別実装で照合。二次共役はRを保たない。 |
| 全Hilbert級数・深さ | 三つの外側留数から全次数の有理式を決定。Krull次元13、`H²_(R_+)(R)=C(-3)`、頂点での深さは正確に2。偶数部分AはCohen–Macaulayだが非Gorensteinで、a不変量は−156、typeは少なくとも321。 |
| 標準加群・因子類群 | `ω_R=N(-156)`、`ω_A=N_even(-156)` を加群として証明。`Cl(R)=Cl(A)=Z`、標準類は生成元の−27倍・−26倍。両環は頂点で非Q-Gorenstein。 |
| 全指標環の標準加群 | `𝒜=A(Γ₀)` は `ω_𝒜≅𝒜(12)` を満たすquasi-Gorenstein環で、頂点の深さは2。Cohen–MacaulayでもGorensteinでもない。 |
| 独立な体積比較 | Hirzebruch–Mumford体積は `691/10329880264704000`。保型形式の次元漸近と係数環の主要項が一致する。主要項の一致だけでは環の同定を結論しない。 |
| 有限生成の有効上界 | 五次・八次共変式とGordanの定理から、重さ27750以下の明示有限生成族を指定し、全生成性を証明。Dubéの定理による全関係の停止上界も与えた。この族は巨大で冗長であり、最小生成系の展開・全関係式は未決定。 |
| 偶数部分の有限表示の範囲 | 零錐を切る23不変式を完全指定し、8式の正則性を零錐外の階数層とReynolds降下から証明し、九元目・十元目を重さ30・36で構成し、固定した前段の後ではそれぞれ最小と証明。十元列を含む代替23式も同じ零錐を切る。商の三次元成分を二次超曲面として完全表示し、固定十元列の後の十一元目の最小重さは正確に48。固定した三項式F48=J22 J26+J24²+K_(4,3)²を構成し、全六層で正則性を証明した。最小分解の双対性によりAの生成重さ136・全関係重さ272で足りる。全範囲の列挙は未実行。 |
| 有限範囲の計算 | 重さ58までのRの非分解元は232個。重さ58までの最小関係は11973個、全関係空間の基底は合計47339本。first syzygyは43〜58で全核14585次元、最小生成元13884個。二次syzygyは57以下で零、58で一次元。源係数とT-chartのQQ計算を照合。 |
| 固定十元列からのパラメータ系 | 八つの重み付き直線とf=0成分から、追加三重さの和≥1026、全十三元の和≥1204を証明。Artinian商の最高重さは≥1048。この固定十元を保持したHSOP上の全自由基底をそのまま使う方法では、生成上界136を改善できない。最小代数生成重さの下界とは区別する。 |
| 明示生成元と偶数加群 | Rの重さ51、Aの重さ52・54の新元を短いtransvectantで明示。Rの重さ52〜58には新元なし。Aの重さ58までの非分解元は153個、元の23式上の加群非分解商は210次元。q56=0に続いてq58=5となるが、A58の新元はない。これらは全生成元数の下界である。 |
| 小行列式部分環 | 八元部分環を10小行列式で完全表示。十元のPlücker部分環は5関係・次元7、十五元への拡張は15関係・次元9でGr(2,6)のアフィン錐となる。十五元のうち十四元は全Rの最小生成系に選べるがp45は分解可能。Koszul末端から重さ58の最初の二次syzygyを五項で明示した。 |
| det部分の停止範囲 | 全NのR加群生成族を因子数739以下・重さ27550以下で具体的に指定。全指標環の生成上界も27750。N_evenのA加群表示は生成136・関係272、det-evenは304・440、偶数全指標環の代数表示は304・608で足りる。全表示の展開は未実行。 |
| 保型形式の具体例 | 重さ8、10、13の係数式は、同じ重さの非零正則Gritsenko liftと非零定数倍で一致する。比例定数は未計算。低重さ9元の式と重さ28の関係を明示。 |
| 係数判別式 | `Δt=disc16(4k8³+27k12²)/Res5,8(k8,k12)³=CΦ168²`。重さ336、零因子 `2H2+54H6`。chart変換は `Δt=z^54Δs`。定数Cは非零で、絶対規格化は未決定。 |

ここで `H2` はnorm −2の鏡であり、同じ鏡を一度だけ数える。
既知の非多項式性はWangの分類の帰結である。上の具体的導出・計算の新規性は未確認。
証明の所在、外部定理への依存、計算と証明の区別は主原稿と研究ノートに記す。

## 残る核心

環同定、判別形式、全Hilbert級数、標準加群・深さ・類群を構造結果として公表準備し、全生成元・全関係式の決定を別の到達点として進める。非多項式性や非CM現象自体の既知結果と、本件の具体的計算を区別する。文献比較にはTsuyumineと、U⊕E8の係数・逆周期同定を扱うClingher–Malmendier–Williamsの著者公開稿も加えた。公表・論文の分割は未実行である。

完全表示には、既知232元の生成環B58をまず判定候補にする。二chartで全環と一致するC*の50形式はB58に属するので、`B58=R` は全次数での `(nB58:q5)=nB58` と同値である。58以下の一致や新生成元が出ない有限区間は停止証明にならない。既知関係・二重次数・有限加群で計算を圧縮し、全colon等式または正確な候補環の全Hilbert級数一致を証明する。C*の初回≤24とP根基除算の第二段階≤24は比較用の厳密計算として保持する。18499段は粗い理論保証であり、実行済み段数ではない。

補助経路として、偶数部分Aと `J=√(q5²A)` に対し `R_odd≅J(13)`、`R=A⊕q5^{-1}J`、`J²⊂q5²A` を源の素因数から導出した。短い証明と、Jの全加群関係・積からRを再構成する方法は[研究ノート](notes/research_notes.md)に置く。Aの生成136・関係272上界をJへ自動適用しない。dim A136=1273059、dim A272=677051227なので、全同次基底の単純列挙は実用方針にしない。det全表示と絶対規格化は保持するが、まず自明指標環の完成証明書を優先する。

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

2026-11-27にRの核・積、A・加群商、関係を重さ58まで確認した。一次syzygyは58まで全係数基底・下位倍の像・最小商を直接再生成し、恒等式を検証した。全47339関係・11973最小関係、全14585一次syzygy・13884最小代表の逐次JSON書出しも正常終了した。二次syzygyは57以下で消失し、58で初めて一次元現れる。別に列挙した源単項式の逆順QQ核と独立な座標系による計算で照合した。
chartの全13係数と逆変換、判別式の変換次数、E8根の射影・Borcherds入力・障害係数、small-cone反例については、既存の検証済み計算と再現コードを保持する。
証明の重点点検は鏡の軌道、指標の可換化定理とBorcherds逆定理の仮定、det環の正規化、幾何模型の基本性質に対して行った。
全Hilbert有理式と境界加群の留数・有理式恒等式、独立文字計算との一致、体積の局所型・Bernoulli数、H6局所Jacobian代数とE7/E6根データを厳密検算した。
二次元の退化面の像・405個の単項式liftを記号計算し、Nの重さ48までの非分解商を有理数上で計算した。重さ28以降は第二次数27のD核を直接構成し、全基底のDによる消滅・両次数・Hilbert次元と、積の所属を再検証した。別の単項式列挙・逆列順の核・全R_wの斉次基底による積で48までの商と全代表を独立に照合した。47・48の積の階数は2158・2412となり、生成元数の下界660・321・354も一致した。重さ45〜48の評価核を与える二十七の短式は、QQの基底変換、源係数へのlift、正確な極次数を別に確認した。
周期比較の相対構成・標識・Hodge符号・余次元二集合を論理点検した。
標準加群・類群・深さ・det被覆の双対性と、有効生成上界の証明は独立担当でも点検した。
Luna、Stacks、CayleyのTable87、OliveのTheorem5.7とTable10を一次資料で確認し、重みの有限検算を実行した。
零錐を切る元の23式と代替23式、十元正則列と九元目・十元目の最小重さ30・36の証明、最小分解による136/272の上界を独立に点検した。層ごとの式・核・積・Gröbner基底、商の成分を検出する制限式とJacobianを有理数上で再検算した。新しい三次元成分の全像・唯一の関係、十一元目の最小重さ48と、三項の固定式の全成分上での非消滅を論理点検した。第三層の原始性・特殊化とmod11のBézout恒等式、第五層の素イデアルによる次元論も独立に確認した。四つの原像の制限定数、第三層の因子を除く係数、第五層の共通零点の次元評価も独立に検算した。
重さ0〜56の核・積と全偶数重さのA・加群商を再開なしで通し計算し、全232生成元の係数・各商の全行の一致を確認した。57・58は同じ生成元表に結び付けて再開し、別列挙・独立実装D・逆順QQ核で全10ブロックを照合した。q58=5の全T係数による独立検算と五代表のA内での分解も確認した。関係は40以下の入力を全て再検証した上で41〜58を再計算し、全47339本・最小11973個を得た。57・58の下位関係の階数は6129・7983、最小関係は926・912である。一次syzygyの標準順での全係数基底・下位像・最小商は58まで直接再生成し、全係数の恒等式と復元を確認した。58の核4275次元は、12258列と像の階数7983の差からも確定する。独立な下位倍の係数行列184列・339列の階数184・338から、57・58の最小一次syzygyは2942・3937個、二次syzygyは57以下で零・58で一次元と分かる。重さ56までの標準順・逆順の全核比較に加え、今回の58までの通し出力と既存56までの係数表について、全生成元・全関係・最小関係・全一次syzygy・最小代表の係数と順序が一致した。核の自由座標補題と小範囲の実装同値性、明示transvectant、低次Plücker関係の最小性も点検済みである。
Gr(2,8)部分環の全生成式、28個の小行列式、70関係、13関数のJacobian、二次方程式と全slice座標の復元、非有限性を示すA¹族を検算した。q5を逆にしたRとslice環の一致により分数体の比較を正当化し、二次判別式の非平方性、h上の局所完全表示、整閉包との比較を独立に論理点検した。さらにS3のUFD性、G134の既約性と平方類、Y67の源恒等式、二次整閉包補題、CとS4の完全表示を独立に点検した。これらの具体的構成の新規性は未確認である。
境界の源恒等式・重さ・scroll核・L26の全局所二式・Theta58の整関係・非有限A¹族とJ14係数を独立検算した。有限基礎環、flat base change、局所表示、正規化と導手の証明も独立点検した。二次座標は全232元についてQQで計算し、全13座標の復元、重さ、基底変更を確認。源Dと二重次数を別に確認し、同じ算術本体の再現コードと69元の全係数を比較した。全232元の処理は約18.3分、係数出力は約18 MBで、再生成できるため追跡しない。大きな関係・syzygy計算は今回追加で繰り返していない。
縮小零錐、42/46最小性、84入力の全QQ恒等式を検証した。最小性は全候補を用いる別行列と逆順消去でも照合し、書き出した84多項式は別実装の源の二点で有限体評価して出力形式も検査した。全P-chartの自由加群表示・導手・S2障害、四形式による生成、Pのみを使う正規化停止判定を論理点検した。Upsilon42の大域復元式と重さ14の整次数下界は源の全係数で検算した。これらの新規性は未確認である。
二つの新しい局所正規化の全座標復元、F15とC15の短い乗法式、二反例族の像をQQで検算し、有限加群・高さ保存・三局所化交叉の証明を独立レビューした。第一根基除算環の重さ24までの全表・47除法基底・P倍証明書は別の15源変数D行列でも照合。C14加群商の総次数5までとモニック次数下界も全再現・逆順消去で確認。外部解析・不変式理論の定理を計算や形式証明器で証明したとは扱わない。
第二根基除算の全表・全P²証明書は別D核、異なる積列挙と逆順QQで照合。固定colonの全28ブロック・45基底・90所属証明書は、二つの別商射影とPython Fractionの別消去で独立確認した。全q5/n座標、source恒等式、成分別分母上界、有限停止と18499段上界の論理も独立点検した。形式証明器は未使用。
現状評価ではHilbert有理式と重さ58までの独立指標展開、二chartの全座標復元、固定colon初回≤24、P根基除算第二段階≤24を再実行して成功した。既存の232元・11973関係・全syzygyの大規模計算は今回再実行していない。周期比較・Borcherds・標準加群・二chartの中核の論理を重点点検し、全文の包括的再証明とは区別した。
主稿の組版状態は研究ノートの現行検証状態を参照する。PDF・SyncTeXの出力先はbuild/。全頁画像検査とVS Code UIからのビルド・前方逆方検索は今回未実施。
形式証明器およびVS Code UIからの操作は未実施。TeX環境と残る非致命的な診断は研究ノートに記す。
