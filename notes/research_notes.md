# E14：現在有効な研究ノート

2026-11-27 / v0.5。入口は [研究方針](../00_research_plan.md)。
証明の正本は [主原稿](../papers/e14.tex) とその分割節。ここには論文に重複しない着手情報、障害、検証範囲を置く。

## 1. 主張の依存と次の作業

| 主張 | 状態・依存 | 主原稿の参照 |
| --- | --- | --- |
| stable/fullの射影商一致と偶数部分 | 格子による証明。今回点検済み | `bor:projective-groups`, `grp:even-part` |
| 指標は自明とdetの二つ | GHS2009の条件をrank₂=14、rank₃=13で確認。Γ₀は完全群 | `bor:characters` |
| H2/H6各一鏡軌道、det被覆の分岐 | Eichler criterionと反射の直接計算。H6はdivisibility 3に限定 | `bor:mirror-orbits` とBorcherds節前半 |
| Φ168とH2+27H6 | Borcherds1998、Ma2019を入力。E8根の射影・主部を厳密検算 | Borcherds節 |
| 二種類の鏡の重複度比1:27 | 明示的重さ7 cusp obstruction。一般の有限位数指標への拡張はBruinier2014 | `bor:no-pure` |
| 係数環Rの有限生成性とS∩T | Weitzenböck、トーラス不変式、局所sliceの代数的証明 | `inv:finite`, `inv:intersection` |
| Hilbert級数 | sl2定数項を三留数で評価した全次数の有理式 | `inv:hilbert`, `inv:hilbert-rational` |
| 深さ・標準加群 | `ω_R=N(-156)`、`ω_A=N_even(-156)`、`H²_(R_+)(R)=C(-3)`、depth R=2。偶数部分AはCM、a=−156、type≥236 | `can:modules`, `can:depth`, `can:type-transfer` |
| 因子類・det被覆の双対性 | `Cl(R)=Cl(A)=Z`、標準類−27・−26、頂点で非Q-Gorenstein。全指標環𝒜は `ω_𝒜=𝒜(12)`、深さ2 | `can:class-groups`, `can:det-cover` |
| 全生成性の有効上界 | 既知の五次・八次共変式とGordanの定理から重さ27750以下の明示有限生成族。完全な展開・最小化・全関係式は未実行 | `inv:effective-bound` |
| 保型次元の主要項 | GHS2007の局所密度・体積を独立計算し、係数環の主要項と一致。環の同定とは別 | `grp:hm-volume` |
| 219個の非分解生成元、644個の最小関係 | 重さ40までの有理数線形代数。最初の関係は重さ28。全次数の上界ではない | `inv:bounded`, `inv:relation28` |
| RとA(Γ)の同定 | 適合small cone、相対Weierstrass回復、H2/H6のHodge比較、閉じた余次元二集合とHartogs。本文に証明し重点点検 | `per:cone`–`per:ring-comparison` |
| ΔtとΦ168²の一致 | 有限点I2因子の既約性・単純性、型II resultant因子の重複3、H2/H6比較から非零定数倍で同定 | `inv:discriminant` とBorcherds節末 |
| det加群と二次正規化 | `N=T∩z^-27S` の全Hilbert級数、有限生成性、最低493生成元。`M_det=Φ168N` | `inv:boundary-module` とBorcherds節末 |

公表用の新規性は未確認。既知定理の本格子への適用・明示計算と、未解決の全有限表示を分ける。
形式証明器は使っていない。証明本文、今回の重点的論理点検、有限計算の成功はそれぞれ別の保証である。

### 現在の核心

周期比較が完成したため、係数環の計算は保型形式環の計算として解釈できる。
現在の核心は、明示した巨大な有限生成族の縮小・展開と全関係イデアルの決定である。
理論上の生成上界27750は得たが、実用的な計算には全Hilbert級数による完全性の判定を併用する。
`H2` の `u²` と `H6` の `c=単元·u`、それぞれのHodge符号の違いは本文で処理した。
全Noether–Lefschetz層の可算和をHartogsの除外集合とせず、閉代数的な係数側のincidence集合と、周期側の局所有限な鏡の交差を用いる。

## 2. 有限表示の計算戦略

本文の `a_i,b_j,c` に対し、`b_8=c²` とする。係数環は

\[
R_k=\ker(D:B_{k,0}\to B_{k,1}),\quad
D a_i=(i+1)a_{i+1},\quad D b_j=(j+1)b_{j+1},\quad D b_7=8c^2.
\]

コードでは本文の二番目の重みを2倍して整数のsl2重みと照合する。
各重さで核の基底を取り、既得生成元の全単項式積が張る部分を除く。
この方法は指定した有限重さまで完全であり、ランダム特殊化や浮動小数近似を使わない。
重さ40までに219個の非分解元、644個の最小関係がある。重さ28の初期関係は

\[
F_{13}F_{15}=F_{14}^{(2)}F_{14}^{(3)}
\]

であり、両辺が `c²a5HJ` に等しい。低次9元の完全な式は `inv:first-even`--`inv:first-odd` にある。
各次数の関係空間次元と最小関係数は区別する。現行コードは全関係空間I_kを求めた後、Σ X_i I_(k−deg X_i)の階数を有理数上で計算してI/(P_+I)の基底も出力する。重さ40では全関係空間189次元に対し最小関係数171である。

全生成性については、二元五次式と八次式の共変式の既知生成系から、Gordanの整数半群の非分解解の因子数を27以下と評価した。出力order≤25、対角重み−729≤ell≤11なので、零和単項式の因子数は740以下、保型重さは27750以下となる。
`inv:effective-bound` は最高重み射影、因子数27以下のtransvectant、因子数740以下の零和積によって全係数を指定した有限族も与える。外部表の係数規格化には依存しない。巨大な族を展開したわけではないため、まず二重次数を保つHilbert basisと共変式の既知関係で候補を絞る。
Sakai2026の二元四次式・六次式の194生成元は別の環であり転用できないが、Roberts同型と探索方法は参考になる。
単に重さを増やして新生成元がしばらく出ないことは停止証明にならない。
全Hilbert級数は `inv:hilbert-rational` の三項有理式で決定済みである。候補環からRへの単射を確認した上で、そのHilbert級数がこの有理式と等しいことを証明すれば全生成性を得る。有限区間の係数一致だけでは十分でない。

Rは次元13で、Hilbert有理式の無限遠の多項式部分が正の `t³` である。奇数次元のCM環が斉次パラメータ多項式環上で有限自由なら、無限遠の最高係数は負になるため、RはCMではない。偶数部分は正則多項式環のSL2×Gm不変式環としてCMである。この部分の標準加群のHilbert級数は `−H_even(t⁻¹)`、初項は `t^156+t^158+2t^160+3t^162` なので、a不変量は−156であり、偶数部分はGorensteinではない。標準加群の同定と境界加群の計算から、typeの下界は236となる。全環にHironaka自由分解を仮定する計算方針を採らない。

GHS2007の体積公式を係数環と独立に適用すると、Γの体積は `691/10329880264704000` で、次元漸近の `k^12/12!` の係数は `691/5164940132352000` となる。Hilbert有理式から求める係数と厳密に一致するが、低次元・関係式・周期同定をこれだけで決定できるわけではない。

### 境界極の加群と具体的なdet形式

本文の `W3,W4,W6` と `D_W(t)=∏(1−t^d)` を使うと

\[
H_N(t)=D_{W3}(t)^{-1}-t^{28}D_{W4}(t)^{-1}+t^{86}D_{W6}(t)^{-1},
\qquad t^{156}H_N(t)=-H_R(t^{-1})+t^{-3}.
\]

`N=c^-27(ker D)_{ell=27}` は有限生成R加群であり、核計算をell=27へ変えることで次数別に計算できる。
重さ0〜27ではNとTが一致するが、全Tを使えるわけではない。
元係数を `a5=A,b7=8B,c=1`、他は零にしてから平行移動すると、Tの評価像は `C[A,AB,B²,B³]` となる。Rの正次数元は全て零に評価される。S側の評価 `z=A⁻¹,s2=B/A` より、Nの像は `A^i B^j, i+j≤27` からBだけを除いた405次元空間である。`X=t1,Y=−t4/5,Z=−t6/28,W=t9/112` による全liftは本文 `inv:boundary-explicit-family` に記す。これらはN/R_+Nで独立、Φ168倍は重さ168+i+3j、H6消失次数27−i−jの保型形式である。

さらにN_k=T_kとなるk≤27で非分解商を有理数上で計算すると、その次元の和は232、評価像の同範囲の次元は144となる。従ってμ_R(N)≥405+232−144=493。偶数環上ではμ(N_even)≥236、μ(N_odd)≥270。これは全生成元数の決定ではない。`Φ168 Z^12 W` の重さ249は必須で、H6の一般点で非零となる。全指標環の代数生成元数には、Rの219元とdet部分の493元から712という下界を得る。

`M_*(Γ,det)=Φ168N`、全指標環のHilbert級数は `H_R+t^168 H_N` である。
H2ではdet形式が全重さで少なくとも1次消えるが、H6では
`h(−u)=(-1)^(k+1)h(u)` なので、奇数重さは0次消失も許される。
NのS表示ではz以外が偶数重さなので、この偶奇は自動で入る。
二次正規化の積は `Δt·N²⊂R` であり、Φ168一個だけのR加群ではない。
さらに `d²=Q(f,g)`、`deg(d)=(87,−27)`、`D(d)=0` とすると、元の係数上の二次拡大のGa⋊Gm不変式がこの正規化を与える。`Φ168=c^27 d` に規格化すれば、t1冪の部分族は `d a5^j c^(27−j)` と書ける。

### 標準加群・深さと、二chartだけを使う方法の障害

主原稿 `can:section` で、reductive模型の有効群GL2の大きな自由閉軌道部分を構成した。sourceと商の両側で補集合が余次元2以上であることを直接評価し、主束上の微分形式を反射的に延長する。標準形式の(k,lambda)は偶数側(78,−52)、全環側(75,−54)であり、Roberts同型によって `ω_A=N_even(-156)`、`ω_R=N(-156)` を得る。Nは階数1反射的加群となる。

sourceの一意分解性と主束の降下から `Cl(A)=Z`、`Cl(R)=Z`、標準類はそれぞれ−26・−27である。次数付きNakayamaを使うと、頂点でのQ-Cartier性も否定できる。偶数部分のtypeは少なくとも236、標準加群に重さ234の必須生成元がある。全環の標準加群には最低493生成元、重さ237の必須生成元があるが、非CM環の「CM type」とは呼ばない。

深さの計算にはsourceの `X°={u,vが同時には0でない}` を用いる。自由閉軌道部分の補集合はX°内で余次元3以上なのでH¹が変わらない。Čech類のlambda重さ零部分は `c/(uv)` だけで、k重さ3である。主束に沿った不変式と台の合成のspectral sequenceにより `H²_(R_+)(R)=C(-3)`、depth=2を得る。det被覆𝒜の有限双対は `Hom_R(𝒜,ω_R)=𝒜(12)` であるが、Rが直和因子なのでdepthは2のままである。

二つのslice chartだけを貼った滑らかな空間Yでは、Jacobianは符号を除き `5z^27`、T座標の重さの和は156であり、同じ標準加群のシフトを予測する。しかしYのH¹を頂点の局所コホモロジーと同一視してはならない。Čech表示 `H¹(Y,O)=S[z^-1]/(S+T)` には重さ5の非零類 `s2²/z` があり、`T5=⟨z^-5,−5s2z^-3⟩` では消せない。正しい深さの証明は上記の大きな主束部分を用いる。

### 特殊化と正規化の候補

`a5=c=0, b7≠0` のU⊕E8境界は、Hashimoto–Ueda2022とSakaiの新稿 arXiv:2609.10669 の比較先になる。
後者の対象はsignature (2,10)であり、全10次元族の逆周期写像との一致は同論文§7でも予想である。
そのEisenstein級数による明示式を、既に証明された逆周期写像と取り違えない。
係数F8,F10,F13とGritsenko liftの非零定数倍での一致は、周期比較と各重さの次元1から従う。比例定数の計算には、二形式とcusp座標の規格化を固定したFourier–Jacobi展開を用いる。

## 3. 判別因子・中心作用・局所収縮

格子は `P=U⊕E6(−1)`、`Q=2U⊕E8(−1)⊕A2(−1)`。
判別形式には `q(x)=(x,x)/2 mod Z` を用い、`A_Q≅Z/3` の非零類は `q=−1/3`。
H2はnorm −2の鏡、H6はnorm −6かつdivisibility 3の鏡で、同じ鏡を一度だけ数える。
norm −6かつdivisibility 1のベクトル（例：U内のe−3f）は反射因子の対象ではない。

`O⁺(Q)=Γ×{±1}` であり、−1は射影領域には自明だがHodge錐には自明でない。
H6でstableな反射代表は `−s_v`、H2では `s_v`。前者はH6上の非零周期を−1倍する。
したがって粗周期商、射影的なdet二重被覆、アフィン錐の被覆の三つを区別する。
`P+Zv` がそのままU⊕E7になるのではなく、divisibility 3のときの原始閉包の指数3を取る。

判別式の意味ごとの結論は次の通り。

| 因子（領域上） | 結論 |
| --- | --- |
| H2、H6、H2+H6の正整数倍 | それだけを零因子とする正則保型形式は存在しない（有限位数指標）。 |
| H2+27H6 | Φ168が存在し、入力Θ_(E8⊕E6)/Δ、character det、重さ168。 |
| 2H2+54H6 | Φ168²が自明指標、重さ336。係数判別式Δtと非零定数倍で一致する。 |

二種類の鏡に支持される入力の主部はaとbの二係数であり、
`G=E6 Θ_A2+12 E4 D1 Θ_A2` の係数 `−648,12,12` から `−648a+24b=0` が従う。
主部の他の負指数を排除する証明も本文にあり、二項の入力だけを仮定した障害ではない。
Wang2024のCoxeter数条件（E8は30、A2は3）とも整合するが、純H2の非存在を新規定理として主張しない。

局所係数模型で `u_w=z^w t_w` は正則、`u_1=1` で、z=0を重み付き射影空間の `[1:0:…:0]` に送る。
この有効な収縮計算は `inv:local-contraction` に残した。
Baily–Borelコンパクト化全体からの射の存在は現在の局所計算だけでは未証明である。

領域の次元は12であり、商スタックの標準束は通常の規約でHodge重さ12とdet characterを持つ。
t-chartの正重みの和156と係数判別式の重さ336は `−156+336/2=12` を満たす。
これは整合性の確認であり、全分岐因子や正規化の証明を代用しない。

## 4. 一次資料の使い方

| 一次資料 | 実際に用いる箇所・範囲 |
| --- | --- |
| Dolgachev1996、Alexeev–Engel2025v4 | 前者の格子偏極定義は修正後の定義と併読。後者Definition4.2/4.9、Theorem4.7、Proposition4.17、Theorem5.5/Corollary5.10。 |
| Schütt–Shioda2010 | 楕円曲面のWeierstrass模型、Kodairaファイバー、最小性。 |
| Hashimoto–Ueda2022 | U⊕E8の場合の環、近接する係数模型。DOI10.1090/proc/15667。 |
| Gritsenko–Hulek–Sankaran2009 | Proposition3.3(i)のEichler criterion。2Uを含むこと、normと判別類を固定することが必要。指標にはTheorem1.7/Corollary1.8を用い、rank₂=14、rank₃=13とKneser条件を確認。 |
| Borcherds1998 | Theorem13.3。入力の重さ、指標、divisor、無限積。 |
| Ma2019 | Theorem1.1、Example3.13。unimodular周囲格子でtheta contractionがΘ_Kとの積になる。 |
| Bruinier2014 | Theorem1.2、Theorem4.2(ii)。2Uを含む本格子でspecial divisorを持つ形式の逆定理とintegral principal part。 |
| Wang2021 | Theorem4.3および分類。rank(E8⊕A2)=10なので多項式環ではない。 |
| Wang2024 | Theorems4.6/5.1/6.2(b)。Jacobi積のWeyl因子、準引き戻しの指標、Coxeter条件。 |
| Wang–Williams2024公刊版 | Theorem3.5、Notation3.8、Lemma5.11、(5.9)を加法liftに使用。Theorems1.4/6.8/6.13の非自由環の表示はE8成分を除外し、本件には適用しない。 |
| Sakai2026, arXiv:2410.12907 | Theorems4.4/4.17/4.18。四次・六次のcovariantsとE8 Jacobi環。対象は本件と異なる。 |
| Sakai2026, arXiv:2609.10669 | §§5–7、AppendixA。U⊕E8の場合の具体式。逆周期の一致は予想。 |
| Cayley, Ninth Memoir, Collected Papers VII | Article462, Table87, p.341。五次式の23共変式の係数次数≤18、order≤9を原典画像で確認。 |
| Olive2015, arXiv:1403.2283v5 | §5の式(5.1)、Theorem5.7。§8.4とTable10 p.40で八次式の係数次数≤12、order≤18。生成上界の外部入力。 |
| Luna1973 | I§2 p.84の閉軌道安定化群の還元性、III§1 pp.97–98のslice定理と主束。 |
| Bate–Herpel–Martin–Röhrle2017 | Introductionと§2.4、非閉軌道に対するHilbert–Mumfordの1PS極限。 |
| Stacks Project | 034O（Nagata）、0AWE・0DW3（標準加群の反射性・双対化加群）、0AX0・0AX1（有限射の双対）、0AVY（深さと局所コホモロジー）、0952（台の合成）。 |

追加の一次入力は、Katz–Morrison1992 Theorem1とTables2–3（同変同時解消、E7の不変式次数、根曲線の変形超平面）、Looijenga1975 §4 Theorem4.3（ADEの局所周期同型）、Lehn–Namikawa–Sorger2012 Proposition6.1の証明とProposition7.1（ADEのperiod/Poisson変形の同型）である。Schütt–ShiodaのTheorem6.3、Lemma11.2、Proposition11.4を、H6上でMordell–WeilによるPicard跳躍があっても楕円反転がQ上で−s_vとなる証明に用いる。
GHS2007 Proposition1.2、Theorem3.1、式(10)–(11)を体積に、Hochster–Roberts1974 Main Theorem p.115を偶数部分のCM性に用いた。

完全な書誌・識別子は [references.bib](../papers/references.bib)。外部論文PDFはrepoへ収録しない。

## 5. 計算・組版の確認範囲

- `scripts/compute_invariants.py --max-weight 40`：有理数上の全核、積空間、関係空間。重さ40までの219生成元と、関係空間を低次関係の変数倍で割った644最小関係を確認。
- `scripts/verify_hilbert.py`：sl2文字による独立の次数別次元確認。核のコードを再利用しない。
- `scripts/verify_hilbert_rational.py`：三留数の簡約、既約分子分母の次数290/287、13位極、無限遠の多項式部分、独立文字計算との重さ40までの一致を厳密確認。標準加群の初項とNの有理式相反恒等式も検算する。
- `scripts/verify_volume.py`：行列式3、mod 2/mod 3の階数、mod 2二次形式の非分裂型、一般化Bernoulli数、Hirzebruch–Mumford体積とHilbert主要項の一致を厳密確認。
- `scripts/verify_charts.py`：13個の変換係数、重さ、逆変換を記号的に確認。判別式変換は理論の指数120/22/54と一つの有理特殊化を確認。遷移Jacobian `5z^27`、I2/型IIの例の平方因子の不在、局所型II判別式の重複3も確認。普遍判別式の全係数展開は行っていない。
- `scripts/verify_borcherds.py`：E8の240根と射影数72、6、6×27、A2 theta/Serre微分の初期係数、積のWeyl指数31/30を厳密計算。
- `scripts/verify_small_cone.py`：以下のGram行列・内積・正錐内部点を有理数で確認。
- `scripts/verify_h6_local.py`：Jacobian加群の行列式と[t^4]非零の代数、E7/E6の行列式・原始補格子・指数3・根126本・normalizer・重みを厳密確認。解析的同時解消や局所周期定理を機械証明したものではない。
- `scripts/verify_boundary_fiber.py`：二次元評価のchart恒等式、全405単項式liftと極次数・偶奇を確認。
- `scripts/compute_boundary_module.py`：使用するR生成元のD・次数・使用範囲での全生成を再検証し、重さ27までのNの非分解商を有理数上の階数で計算する。
- `scripts/verify_bounded_presentation.py`：別のT-chart上で、重さ40までの全積の階数と675個の全関係空間基底の恒等式・全核性、644個の最小関係の補空間性を再検証した。
- `scripts/verify_canonical.py`：全1PSの有限重みchamber、有限巡回固定群の次元、標準指標と次数シフトを有理数で検算した。GITの外部定理や局所コホモロジー論証の機械証明ではない。
- 数学的証明は主原稿と下節に記載。周期比較は解析・代数幾何の論証として点検した。標準加群・類群・深さ・det被覆の双対性と、有効生成上界27750は別担当でも全文を点検し、主要な欠落を認めなかった。有限計算が全周期比較や全有限表示を機械証明したわけではない。
- Python 3.12.14、SymPy 1.14.0で上記計算を実行した。使用バージョンは `requirements.txt` とREADMEに記載。
- 現行稿v0.5は統合・組版の途中。直前のv0.4は43頁すべてを画像で確認済み。現行版の最終確認後にこの状態を更新する。VS Code設定は整合を確認したが、UIからのビルド・前方逆方検索は未実施。
- 実行環境では不足していたTeX依存とフォントを作業環境内に補い、LuaHBTeX 1.18.0、LaTeX 2026-11-01、L3 2026-11-16を使用した。通常の完全なTeX Live環境ではREADMEの `latexmk` を用いる。環境固有のパッケージ・フォント・キャッシュはrepoへ収録しない。
- 非致命的な診断として、namerefの `\label` 再定義警告とLuaTeX-jaの `lltjp-array: patch FAILED (\@tabular 2)` が残る。表と相互参照の実際の表示は確認したが、異なるTeXバージョンでの互換性までは検証していない。

## 6. small coneの必要性と正しい選択

### Weyl chamber と nef ファイバー類を区別する必要性

$P=T_{3,3,4}\cong U\perp E_6(-1)$ の単純根を $\alpha_0,\ldots,\alpha_7$ とし、辺を
$0-1-2$, $0-3-4$, $0-5-6-7$ とする。Gram行列は

$$
B=\begin{pmatrix}
-2&1&0&1&0&1&0&0\\
1&-2&1&0&0&0&0&0\\
0&1&-2&0&0&0&0&0\\
1&0&0&-2&1&0&0&0\\
0&0&0&1&-2&0&0&0\\
1&0&0&0&0&-2&1&0\\
0&0&0&0&0&1&-2&1\\
0&0&0&0&0&0&1&-2
\end{pmatrix},\qquad \det B=-3.
$$

$v_i$ を $B^{-1}$ の第 $i$ 列、すなわち $(v_i,\alpha_j)=\delta_{ij}$ を満たす双対頂点とする。全ての $(v_i,v_j)$ は非負で、$v_0,\ldots,v_6$ は同じ正錐に属し、$v_7$ はその境界に属する。ファイバー類に当たる等方ベクトルは

$$ f=v_7=3\alpha_0+2\alpha_1+\alpha_2+2\alpha_3+\alpha_4+2\alpha_5+\alpha_6.$$

一方、

$$
\beta_P=B^{-1}(0,0,-1,0,0,0,0,1)^t
=\tfrac13(-3,-1,1,-2,-1,-3,-3,-3)^t
$$

とすると

$$ \beta_P^2=-\tfrac43,\qquad (\beta_P,f)=-1,\qquad
(\beta_P,v_2)=\tfrac13,\qquad(\beta_P,v_0)=-1.$$

したがって $\beta_P^\perp$ は単純根に対して正の Weyl chamber の内部を実際に切る。厳密な内部点として $h_0=\sum_i v_i$、$h_+=v_2+h_0/30$、$h_-=v_0+h_0/30$ を取れば、両者は正平方長を持ち、全ての単純根との積が正であるが

$$ (\beta_P,h_+)=\tfrac16>0,\qquad(\beta_P,h_-)=-\tfrac76<0.$$

これは「Weyl chamberのどこかにbigかつnefな類があれば、その閉包の $f$ もnef」という推論を否定する。

### この壁が実際のK3格子の根から生じること

$P^\vee/P$ の非零類は平方長 $-4/3$ を持つ。$Q=2U\perp E_8(-1)\perp A_2(-1)$ の負の $A_2$ 成分の単純根を $u_1,u_2$ とすると

$$ \beta_Q=(2u_1+u_2)/3,\qquad\beta_Q^2=-2/3.$$

$P\perp Q\subset\Lambda_{K3}$ の判別形式のgluingに適合するよう、必要なら $\beta_Q$ の符号を選ぶ。このとき $\beta=\beta_P+\beta_Q$ は $\Lambda_{K3}$ の整ベクトルで $\beta^2=-2$ である。$P$ と $\beta$ の張る格子は双曲的であり、$\beta_Q^\perp\subset\mathcal D_Q$ は非空である。$3\beta_Q$ の平方長は $-6$、divisibilityは3なので、この超平面は $H_6$ に属する。

$h_+$ の十分近傍で、Weyl chamber内部かつ $(\beta_P,h)>0$ を保つ十分一般の実ベクトル $h$ を選ぶ。その $h$ が属するsmall coneにAlexeev–Engel, Theorem 4.7を適用し、$\beta_Q^\perp$ の一般点を実現する。得られた標識では $h$ はnefである。Riemann–Rochにより $\beta$ と $-\beta$ のいずれかが有効であり、$(h,\beta)>0$ とnef性から $\beta$ が有効である。ところが $(f,\beta)=-1$ なので、$f$ はnefではない。したがって問題は抽象的な定義の差だけでなく、この研究の $H_6$ 上で生じる。

出典：Alexeev–Engel, *On lattice-polarized K3 surfaces*, arXiv:2505.22557v4, Definition 4.9、Proposition 4.17、Theorem 4.7。一次資料：https://arxiv.org/html/2505.22557v4 。本例の新規性は未確認。

### 適合するsmall coneの構成

この反例はWeyl chamberの任意の場所でよいという推論を排除するものであり、適合するsmall coneの存在を否定しない。
現行本文 `per:cone` ではE6の単純根と負に組む一般のwを `||w||<1/√3` で選び、`h_t=e+t f+w`、`t>1+||w||²/2` の半直線が同じsmall coneに入ることを平方完成で示す。
その閉包にfが入るため、Alexeev–Engel Proposition4.17から全ての対象でfがnefとなる。
`per:elliptic` では他の切断のE6双対格子成分の最小平方長4/3を使って、s=e−fの既約性を証明する。
論文にあるこれらの証明をここでは重複させない。

### 証明済み：追加small-cone壁は $H_6$ 上に限られる

正錐を切るsmall-cone壁がK3格子の根 $\gamma$ から生じるとする。直交射影を $\gamma_P,\gamma_Q$ と書く。$\langle P,\gamma\rangle$ の双曲性から $P$ の補空間は負定値であり、$\gamma_Q^2\leq0$。正錐を切ることから $\gamma_P^2<0$。従って

$$ -2\leq\gamma_P^2<0,\qquad \gamma_P\in P^\vee.$$

自明判別類の平方長は偶整数、非自明判別類の平方長は $-4/3+2\mathbb Z$ である。よって $\gamma_P^2=-2$ または $-4/3$ しかない。前者では $\gamma_Q^2=0$、上記の負定値性により $\gamma_Q=0$ となり、既存の $P$ の根壁である。後者では $\gamma_Q^2=-2/3$ となる。$v=3\gamma_Q\in Q$ は平方長 $-6$、divisibility 3を持ち、原始的である。実際、$v$ が非原始的なら偶性からその原始因子の平方長は偶整数となれず、また全ての $(v,Q)$ が3の倍数で、判別群の位数が3なのでdivisibilityは3である。

従って新しい壁を実現する周期の因子は必ず $H_6$ に属する。前節の明示例は、少なくとも一つの追加壁が実際に存在することも示す。この限定と具体例は証明済みである。

### H6局所比較で必要な入力と証明の所在

現行本文 `h6:ks`–`h6:hodge-sign` は、全周期同定を仮定せずに与えられたIII*模型を調べる。
局所式 `z²=y³+t³A(t)y+b t⁴+t⁵B(t)`、`A(0)≠0` において、Tjurina代数の[t⁴]を関係行列で非零と示す。
E7のCartan内でE6を残す直線LのWeyl商は `τ=s²` であり、非零KSから `τ=b·単元` を得る。
`c²=b` により `s=c·単元`、局所周期定理により `u=c·単元` となる。
一般のK3二形式は標準残差二形式の単元倍であり、正の重みの項は周期の一次項へ寄与しないことを明記する。

楕円反転のQ上の作用は−s_vであり、Hodgeフレームと法線は同時に符号を反転する。
この同変作用は `(c,z)↦(−c,−z)` であり、zを固定した裸のCartan deck変換とは異なる。
接方向は相対U⊕E7模型の回復で同定する。H2はA1の平方降下を別に使う。
全体の結論は `per:ring-comparison` にある。H2/H6以外のNoether–Lefschetz因子を除外せず、Mordell–WeilによるPicard数の跳躍も含めている。

### 2026年の関連する明示的逆周期写像の文献

Sakai, *F-theory on K3 surfaces and orthogonal modular forms*, arXiv:2609.10669v1（2026-09-09）, https://arxiv.org/abs/2609.10669 。本文17頁を確認した。対象は $U\perp E_8(-1)$、直交格子は $2U\perp E_8(-1)$、signature $(2,10)$ である。§5とAppendix Aでは11個のWeierstrass係数を対応するorthogonal Eisenstein級数の多項式で明示し、§6では $U\perp E_8(-1)\perp E_7(-1)$ への特殊化を検証している。§7では元の10次元族に対する逆周期写像との一致を予想として明記し、period積分による証明を今後の課題としている。本研究の $U\perp E_6(-1)$ の有限表示を与える定理ではない。$U\perp E_8(-1)$ へ退化する境界でのFourier–Jacobi展開と正規化の照合に用いる。
