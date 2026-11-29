# E14：現在有効な研究ノート

2026-11-30 / ノートv0.56。入口は [研究方針](../00_research_plan.md)。
証明の正本は [環の主原稿A](../papers/e14.tex)、[幾何の独立稿B](../papers/e14-compactifications.tex)、[E7の独立稿C](../papers/e14-e7.tex) と各分割節。ここには論文に重複しない着手情報、障害、検証範囲を置く。

## 1. 主張の依存と次の作業

| 主張 | 状態・依存 | 主原稿の参照 |
| --- | --- | --- |
| 周期stackの代数化と比較 | BB・Milneによるneat levelの代数化、dual Hodge frameの粗空間、BB大開上のreflexive延長から証明。qのkernelはHodge characterのkernel | `stk:algebraicity`, `stk:relative-coarse` |
| root/canonicalによる回復 | GS2017 Theorem1を相対coarse射へ適用。H2にはroot2が必要、H6の慣性は既存Yに残る。最後のcanonical操作を省略しない | `stk:reconstruction`, `stk:a2-local` |
| E7/E8のorbifold部分 | H6鏡は各点で0/1/3本。X7はH6正規化、Z8=Sing_red H6=X8×BS3はsmooth closed。通常X8→Z8はfinite étale degree6、X7上の逆像はX8×Bμ2でdegree3 | `stk:long-mirror-intersections`, `stk:e-strata-theorem` |
| E7/E8のstacky Proj部分 | tame invariantsのexact性と三枝のS3商からY8⊂Y7⊂Y6をinteriorで証明。二段階ともCartier、合成はcodim2 regular immersion。全次数のrestriction全射性は不要 | `stk:enhancement-closed` |
| Looijenga多項式環とweighted blowup | H6に極を許すTの多項式性は既知。十二座標のv_d=z^d s_dとR_n=S_nからE7一般点を含むstacky weighted blowupを証明。coarse重みはd/2、stackにはμ2が残る | `loo:polynomial-ring`, `loo:weighted-blowup` |
| 粗空間とBBコンパクト化 | 内部M8⊂M7⊂M6はLO2019の既知結果で、現行稿ではBB境界までの閉埋め込みを別に証明。還元群のincidence商の正規性とYu–Zhengの有限延長を使用。三者は有理・有理特異点を持ち、被約境界は共通のP¹。内部はQ-factorialだがμ4周期点ではCartier指数2、codim2 idealは13最小生成元。 | `coarse:bb-closed`, `coarse:cusps`, `var:rational-singularities`, `var:mu4-counterexample` |
| 全内部と射影的な双有理グラフ | pure-bidegree invariantのloweringから全最小E8を覆うplinth sliceを構成。内部グラフはCartier flagの(2,3) filtrationの変更の粗空間であり、Looijengaの通常orbifold arrangement blowupの粗空間と同定した。両方向の不定集合はBB8とC。全グラフの二因子はBB7とBB8×C。W側の全被約fiberはpでBB7、Cの他の点でBB8、C外で一点。 | `e8global:interior-graph`, `loo:interior-arrangement`, `e8global:compactified-divisors`, `e8global:global-indeterminacy` |
| 二段階の大域的解消射と例外曲面 | pのE7重みとC1のE8重みの二段階変更W2から、全グラフへのprojective small Q-factorialization hを構成。例外集合はS7=Nor Bl_(r³,b²)P(1,2,3)で、全境界点へ被約P¹を収縮する。一般収縮曲線でK_W2·F=29、全グラフは有理特異点を持ちCMだが非Q-Gorenstein。全反射的標準環は有限生成で、W2はその相対Projとして内在的に一意。 | `e8global:projective-resolution`, `e8global:qfactorialization`, `e7bd:section`, `cusp:graph-rational-singularities` |
| 端点とscheme fiber | qの粗局所模型はA⁶×(A⁶/μ3)、Cのidealは61最小生成元。内部graphの被約fiberはpでM7、他でM8。一般E8上の横断scheme fiberの長さはC一般点で2、qで3。p近傍は二段階の厳密多項式座標で記述。 | `curve:q-ideal`, `curve:two-step`, `curve:fiber-thickness` |
| 境界の正規化と全cusp fiber | 鏡のQ-Cartier比はE6で1:27、E7で1:57。全被約境界は正規でZ∂≅J14=Nor Bl_(a³,b²)P(1,3,4,6)。全被約cusp fiberも正規で、一般およびj∞ではP(1,2,3)、j0ではP(1,1,2)、j1728ではP(1,3,4)。H¹(O)=H²(O)=0。境界射の多重度は3・2。 | `bdry:qcartier-ratio`, `bdry:e7-nonqfactorial`, `cusp:boundary-normalization`, `cusp:fibers`, `cusp:multiplicities`, `cusp:normal-away-p`, `cusp:boundary-normality` |
| 境界の局所商とscheme fiber | 閉軌道とLuna sliceから負重み(1,2,2,3,3,4,4,5,6)、E6/E7/E8の正方向3/2/1を求める。BB6・BB7は境界で非Q-Gorenstein。Δ7→BB7とhのj0 fiberは一般横断長さ4、j1728では2であり、S7上の多重度3とは区別する。 | `csl:section` |
| 鏡の両符号とcanonical modifications | 正負の反射的因子環は有限生成、BB6のsmall Q-Cartierizationsを与える。正の模型とΔ7は内部でGHSのcanonical、全境界で有限商のage>1によりterminal。両者をBB6/BB7の相対canonical Projと同定。W2→正の模型はE8中心の粗重み(1,3)の変更。 | `phase:divisorial-chambers`, `phase:canonical-modifications`, `phase:w2-positive-factorization` |
| 正規化グラフの実際のCox模型 | Σ=BB境界×pの近傍は負重み(d,1)、正重み(1,1)のaffine商で、特殊jのμ3/μ2を保持。三gauge・Hodge類・全切断環で同定し、normal bundleだけから推定していない。j≠0,1728のh scheme fiberは全閉点で被約P¹。 | `phase:graph-cox-local`, `phase:graph-local-consequences` |
| 粗空間の交差とrestriction | 一般E8でD2:(4u³+27w=0),D6:(w=0)。i7*D2=D7,1+3M8はQ-Weil因子の等式。E6→E7は全重さで全射。E7→E8の余核は正確にC(−4)で、重さ4以外は全射 | `var:triple-contact`, `var:divisor-restriction`, `e7ring:modular-surjection`, `e7e8:restriction` |
| E7の最小生成・全関係の有限指定 | R7は12次元の正規CM環で、69最小生成・最大46。重さ54以下に735最小関係があり、全関係は166以下で生成される。源係数による有限行列式で全核を指定済み。54を超える疎な最小関係表は未計算 | `e7ring:minimal-generators`, `e7ring:low-minimal-relations`, `e7can:relations-166`, `e7can:border-determinants` |
| E7の全determinant加群 | C_h^(7)=(ker D7)_(ell=h)としてM7^det=ξC28^(7)、ξ²=a5Q7、deg ξ=(83,−28)。全指標環はR7[Φ195]の有限正規化。最小重さ195、全最小生成系は29個のtop族と28個のK族の計57個、最大255。全h≥0でC_hの最小数2h+1 | `e7det:full-module`, `e7det:noncyclic`, `e7det:minimal-generators`, `e7det:hilbert` |
| E7の全最小加群関係と全指標環の関係 | C1は116最小関係、C_hは116h。det57元は3248最小関係・209〜301。C_+は117最小相対関係。N7は自明指標関係・3248加群関係・1653積関係で全表示、最高510は鋭い。 | `e7pres:c1-relations`, `e7pres:all-module-relations`, `e7pres:positive-algebra`, `e7full:sharp510` |
| E7の欠損の完全CM分類と全整数depth | h≥30のE_hは二次元、CMはh=30,31,32だけで、h≥33はdepth0。全H⁰は有限導分余核、H¹は零、H⁰を除く商はCM。負C_hはh=−4,−3,−2でdepth4、h=−1またはh≤−5でdepth2。 | `e7def:torsion-cm-quotient`, `e7def:depth-classification`, `e7def:negative-depth-classification` |
| E7の因子類群とMCM加群 | R7の大域・頂点のClはZ、標準類28、全標準反射冪の最小数56m+1で非Q-Gorenstein。C_hは0≤h≤28でのみMCM、頂点の階数1 MCMは29種類。K1は階数2の直既約MCM加群。 | `e7plus:r7-class-group`, `e7cm:window`, `e7cm:rank-one-and-indecomposable` |
| 非負半不変式環の標準類 | C_+は13次元正規CM、type59・a=−188。標準成分C_(h+28)(−72)、Cl=Z[P]・標準類29、通常冪=symbolic power。階数1 MCMはP^0,…,P^29の30種類。全標準反射冪の最小数58m+1で頂点は非Q-Gorenstein。 | `e7plus:canonical`, `e7plus:class-group`, `e7pos:mcm-classes` |
| E7の標準加群と全指標環 | ωR7=C28^(7)(−72)、a(R7)=−184、CM type=57。M7^det=ωR7(−11)で、全指標環N7は12次元Gorenstein、ωN7=N7(11)、a(N7)=11。N7の最小代数生成数は126 | `e7can:canonical`, `e7can:type57`, `e7can:all-character-gorenstein` |
| E8制限像の全最小表示 | R8は既知の11変数多項式環。像S8=C[u²,u³,x_i,ux_i]は22最小生成・121最小二項関係、最大関係重さ92。正規化はR8、導手S8,+、欠損C(−4)、頂点depth1、Projは一致 | `e7e8:polynomial-slice`, `e7e8:image-relations`, `e7e8:conductor` |
| stable/fullの射影商一致と偶数部分 | 格子による証明。群・重さの規約を独立点検済み | `bor:projective-groups`, `grp:even-part` |
| 指標は自明とdetの二つ | GHS2009の条件をrank₂=14、rank₃=13で確認。Γ₀は完全群 | `bor:characters` |
| H2/H6各一鏡軌道、det被覆の分岐 | Eichler criterionと反射の直接計算。H6はdivisibility 3に限定 | `bor:mirror-orbits` とBorcherds節前半 |
| Φ168とH2+27H6 | Borcherds1998、Ma2019を入力。E8根の射影・主部を厳密検算 | Borcherds節 |
| 二種類の鏡の重複度比1:27 | 明示的重さ7 cusp obstruction。一般の有限位数指標への拡張はBruinier2014 | `bor:no-pure` |
| 係数環Rの有限生成性とS∩T | Weitzenböck、トーラス不変式、局所sliceの代数的証明 | `inv:finite`, `inv:intersection` |
| Gr(2,8)部分環と局所完全表示 | S3を28元・70Plücker関係で完全表示。Frac R/Frac S3は正確に二次、重さ60のh上で明示形F32一元一二次式。S3上非有限で、整閉包CとはC⊊R⊂C_h、C_h=R_h | `inv:plucker-eight`, `inv:plucker-local-cover` |
| 整閉包Cと同一関数体の部分環S4 | Y67²=15G134でC、q5²Z54²=15G134でS4を各29元・71式で完全表示。G134既約、Frac S4=Frac R、C⊊S4⊊R、h上で一致 | `inv:plucker-normalization`, `inv:plucker-birational-model` |
| 境界の四素因子と低重さ追加 | h=70000c²a5³H D16²。T30でS5を29元・71式、V14/W22でB14,22を30元・73式で完全表示。双方の全関係は証明による。 | `inv:boundary-S5`, `inv:boundary-VW-presentation`, `inv:four-boundary-divisors` |
| 全環の局所表示・導手 | R_PをL26/Z54と二式で完全表示。q1Pn上のS4=S5の有限正規化はR、導手(q5,d40)=q5R。q1を外すとA¹ファイバー。Theta58はS4,S5上整で非所属 | `inv:boundary-normalization-chart`, `inv:S4-explicit-nonnormal`, `inv:normalization-open-obstruction` |
| 全P-chartの有限正規化 | BQ=S3_(Pn)[Q4]=S3_(Pn)[J14]。Xi38,Upsilon42によりR_P=D⊕D Upsilon42、BQ=D⊕q1q5D Upsilon42と単首二次式で完全表示。導手q1q5R_P、Z54も加えた環の導手(q4,q5)R_P。Q4,Q5,J18,M16による復元とBézout証明書によりBred_P=R_Pを証明 | `inv:P-chart-finite-normalization`, `inv:P-chart-Z54-improvement` |
| 有限双有理な基礎環 | Bfin=S3[元23式]は46最小元。零錐を縮小したBred=S3[15式]は42最小元・最大重さ42で、全Rはその有限正規化。零錐の冪所属、16省略反例、全積のQQ階数を確認 | `inv:finite-birational-base`, `inv:finite-base-reduced`, `inv:finite-base-minimal` |
| 基礎環の全核の指定 | Bredの42変数に対する70Plücker式・13一次式・1二次式の84入力をq1q5Pnで飽和すると全関係を得る。核の同定は証明、飽和GBと正規化の全展開は未実行 | `inv:finite-base-saturation` |
| 全高さ一素点の正規化 | C14_(q1q5)=R_(q1q5)、C14_(nq1G22)=R_(nq1G22)。P上と合わせR1、三局所化の交叉はR。F15非所属からC14は非S2。局所恒等式・有限加群の論理を独立点検 | `inv:boundary-q5-normalization`, `inv:boundary-c-normalization`, `inv:two-weight14-R1` |
| 根基除算の停止と第二段階 | PR根基、B/PB被約とB=Rが同値。第一・第二段階を重さ24まで決定。F15とG17は第二段階の追加方向で、Y16はなお入らずP導手指数N≥3。全反復は未計算 | `inv:P-reduced-normalization-criterion`, `inv:radical-division-termination`, `inv:radical-division-second-step` |
| 二chartと固定colon | 50指定元のC*でR=C*_n∩C*_q5。B=Rと(nB:q5)=nBは同値。C*単独でも固定colon89段・q5根基除算58段以内。初回≤24を厳密計算、全反復は未実行 | `inv:two-chart-completion-base`, `inv:fixed-colon-effective-steps`, `inv:two-chart-completion-without-E23` |
| 一回のcolonと奇偶被覆 | J=√(q5²A)=q5M=(q5²A:V14)、R=A⊕q5^{-1}J。高さ一分岐はBc、頂点で非平坦、M²⊊M^[2]=Ic。証明を相互点検 | `can:odd-colon-reconstruction`, `can:parity-cover-local`, `can:odd-class-depth` |
| CM導手と非CM正規化 | A[q]⊂Rの導手はc=IH⊕qA、IH=(V14A:n)。A[q]・c・M*=IH(13)はCM、正規化Rは深さ2。L生成138・一次関係168、IHは148・178 | `can:quadratic-order-conductor`, `odd:conductor-cm`, `can:cm-order-noncm-normalization` |
| 全体導手と停止保証 | C*と元23式を含むBでn45R,q5^58R,((n,q5)B)^89R⊂B。q5根基除算58段、固定colon89段。C*単独への同じ導手包含は未主張 | `inv:explicit-two-conductor-elements`, `inv:q-radical-effective-completion` |
| 七式・十一式商による有限判定 | Aの加群元は4d+6e≤136,d+e≤29。七式商の395次数・総次元87128の全域を直接生成で認証した。十一式商k≤136・総次元16958・最大680は別の圧縮方法で、全実基底の構成は未完了 | `inv:coefficient-total-module-bound`, `inv:compressed-even-generation`, `inv:eleven-compressed-even-generation` |
| 忠実な源商と全生成の認証 | 正深さの偶数商と源商のD核の同型を証明。有限QQモデルによる全136/135・係数総次数29/28の判定と独立整数検算により、A=E58、M=T58、B58=Rが全次数で成立。別経路の実基底は偶数四式・七式・十一式96、奇数四式・七式・十一式87まで | `can:source-quotient-exact`, `inv:direct-even-generation-certified`, `odd:direct-generation-certified` |
| 奇数加群の全中間局所コホモロジーと尾部 | i<13ではH²(M)=C(−3)だけ。23変数P上の分解長21、F11〜F21はKoszul尾部でF21=P(−521)。局所コホモロジーの決定と次数付き双対性から証明 | `odd:small-deficiency-support`, `odd:full-local-cohomology`, `odd:effective-module-bound` |
| 低重さの整関係 | V14はBred[U14]/Bred[E14]上正確に三次、C14は各上で最小三加群元。Bred加群元≥13、Bred14外の全R14のモニック次数≥6。F15はC14上二次 | `inv:weight14-mixed-cubic`, `inv:weight14-uniform-monic-obstruction`, `eq:F15-monic-quadratic` |
| 二次座標と分母 | q5付値のdelta次数公式を証明。既知232元をQQで表示、K内18元。B/Z54の最大共通分母指数は(12,6,14)/(11,6,15)。69元・276係数は別に照合した。全生成性の検査とは別 | `inv:quadratic-coordinate-profiles`, `inv:q5-denominator-valuation` |
| Hilbert級数 | sl2定数項を三留数で評価した全次数の有理式 | `inv:hilbert`, `inv:hilbert-rational` |
| 深さ・標準加群 | `ω_R=N(-156)`、`ω_A=N_even(-156)`、Rのi<13ではH²=C(-3)だけ、depth R=2。K=Hom_A(M,ωA)とωRはdepth12。AはCM、a=−156、type≥321 | `can:modules`, `can:depth`, `odd:full-local-cohomology`, `can:type-transfer` |
| 因子類・det被覆の双対性 | `Cl(R)=Cl(A)=Z`、標準類−27・−26、頂点で非Q-Gorenstein。全指標環𝒜は `ω_𝒜=𝒜(12)`、深さ2。i<13ではH²=C(−3),H¹²=C(−9)だけ。次数付き欠損複体が分裂し、頂点でBuchsbaum・不変量67 | `can:class-groups`, `can:det-cover`, `can:det-cover-buchsbaum` |
| Hodge線束の欠損と双対性 | P(R)の中間Hodge cohomologyはH¹(O(3))=Cのみ。P(𝒜)ではH¹(O(3))とH¹¹(O(9))が各Cで、ω=O(12)のSerre pairingにより双対。粗空間では次数付き層として読む。 | `can:hodge-deficiency`, `can:hodge-serre-duality` |
| 全VeroneseのCM性 | R^(r)はr=1,3だけ非CMで深さ2・Buchsbaum不変量66。他の正整数rではCM。Proj RはCM。𝒜^(r)はすべてBuchsbaumで、不変量はr=1,3で67、r=9で1、他は0。quasi-Gorensteinはr∣12、Gorensteinはr∈{2,4,6,12}とそれぞれ同値 | `odd:veronese-cm`, `can:det-cover-buchsbaum` |
| 全Rと奇数加群の短い停止上界 | Rは代数生成136・全関係272。Mの元23式上の生成135・一次関係165、全A関係271。Jは148・178・284。M0の総次数は28・33、Jは31・36。疎な全関係係数の実計算は未完了 | `odd:effective-module-bound` |
| 最小生成族と関係上界 | Rは232代数元・最大重さ51、Aは153代数元・最大重さ54、Mは103個のA加群元・最大重さ51で最小生成される。Jも103元・最大64。全関係上界はR168・A166・M171・J184。全生成の認証と既知58以下の非分解性を合わせた結論で、全関係は行列式で指定し、全展開・最小化は未実施 | `odd:polynomial-presentation-change`, `odd:minimal-generators-and-relation-bounds` |
| 全奇数積 | 全5356対・1341512項・最大重さ102を元15変数ZZ恒等式として独立再検算。Jの全103生成式も含む | `odd:all-products-certified` |
| 純八次部分の全表示 | A_gは21最小代数元・105最小関係、最大108。P8上28×28の全最小自由表示と全Hilbert恒等式。明示七元HSOP上に具体的35自由基底、最大78、a=-114 | `inv:pure-octic-module-presentation`, `inv:pure-octic-seven-hsop`, `inv:pure-octic-algebra-presentation` |
| 純八次全環の最小表示 | R_gは32最小生成元・342最小関係、最大関係重さ102。M_gはP8上41最小元・76最小関係、最大129。A_g上15元・220関係、最大105（220の最小性は未主張）。105偶数関係・120奇数積との組立から全核性を証明する。 | `odd:pure-octic-p8-presentation`, `odd:pure-octic-Ag-presentation`, `inv:pure-octic-full-ring` |
| 混合一次加群と全関係上界 | A_1はA_g階数6・最小42生成の非自由最大CM加群。T7自由210の具体的基底を全e≤21で認証。関係核K1はT7自由1260・最高130で、全A_g関係は130以下で生成される。P8最小Betti数162対162、t0=82,t1=142。1260関係と最小微分の全係数は未構成。 | `inv:mixed-one-cm`, `inv:mixed-one-free-certified`, `inv:mixed-one-Ag-relation-bound`, `inv:mixed-one-p8-minimal-rank` |
| 混合二次加群の理論 | A_2はA_g階数21・最大CM。T7自由735・最高116、全自由シフトを決定。735具体的基底は未構成 | `inv:mixed-two-hilbert`, `inv:mixed-two-cm` |
| 固定係数次数の非CM障害 | A_3のT7 Hilbert分子にはe=22,23,24で−1,−3,−3が現れ、非CM・非自由。全AのCM性と区別し、固定次数一の自由法を無条件に拡張しない。 | `inv:mixed-cubic-noncm` |
| 明示的な共変式生成族 | 既知の五次・八次共変式とGordanの定理から重さ27750以下の冗長な明示有限生成族。係数を指定する構成として保持し、短い停止保証は136/272を使う | `inv:effective-bound`, `odd:effective-module-bound` |
| 保型次元の主要項 | GHS2007の局所密度・体積を独立計算し、係数環の主要項と一致。環の同定とは別 | `grp:hm-volume` |
| 構造からの偶数生成136・関係272 | 23零錐式と重さ8,10,12,12,14,16,18,22の正則列、CM性・a=−156、Koszul複体と最小分解の双対性から有限停止を保証。九元目・十元目の最小重さは30・36だがこの評価は不変。指定した153元の全関係上界166とは別の構造上界 | `inv:nullcone-equations`, `inv:regular-descent`, `inv:regular-nullcone-eight`, `inv:even-generation-bound` |
| 232個の非分解生成元、11973個の最小関係 | Rの核・積・関係は58までのQQ線形代数。源係数とT-chartで照合。first syzygyは43〜58で全核14585次元、最小13884個。二次syzygyは57以下で零、58で一次元 | `inv:finite-weight-calc`, `inv:first-syzygies` |
| 十一元目の最小重さ48 | F48=J22 J26+J24²+K_(4,3)²を固定し、全六層で正則性を証明。第三層は原始性・次数を保つ特殊化とmod11のBézout恒等式 | `inv:regular-nullcone-eleven` |
| 固定十元を含むHSOP法の障害 | 八軸・全6倍数から追加重さ和≥1026、全和≥1204、Artinian最高≥1048。最小代数生成重さの下界ではない | `inv:fixed-ten-hsop-obstruction` |
| 小行列式部分環とKoszul末端 | 八元10関係、十元Plücker5関係、十五元Plücker15関係を完全表示。最後は次元9のGr(2,6)錐。十五元中十四元は全Rで非分解、p45は分解可能。五つの一次syzygyから重さ58の最初の二次syzygyを明示 | `inv:scroll-subalgebra`, `inv:plucker-subalgebra`, `inv:plucker-six`, `inv:plucker-second-koszul` |
| 重さ58までの生成元と偶数加群 | Rの非分解元232個、Aの非分解元153個、23式上の加群非分解商210次元。51にRの1元、52・54にAの各1元を短いtransvectantで明示。Rの52〜58には追加元なし。q56=0だがq58=5 | `inv:even-module-computation` |
| 偶数det部分の表示の停止範囲 | N_evenのA加群生成136・関係272、det部分304・440、偶数全指標環の代数生成304・関係608。全指標環の行列式表示は `bor:source-full-cover`、最小表示は未計算 | `can:even-effective` |
| RとA(Γ)の同定 | 適合small cone、相対Weierstrass回復、H2/H6のHodge比較、閉じた余次元二集合とHartogs。本文に証明し重点点検 | `per:cone`–`per:ring-comparison` |
| ΔtとΦ168²の一致 | 有限点I2因子の既約性・単純性、型II resultant因子の重複3、H2/H6比較から非零定数倍で同定 | `inv:discriminant` とBorcherds節末 |
| det加群と二次正規化 | `N=T∩z^-27S` の全Hilbert級数、有限生成性、最低660生成元。`M_det=Φ168N` | `inv:boundary-module` とBorcherds節末 |

公表用の新規性は未確認。既知定理の本格子への適用、全核の行列式表示、未実施の疎な最小関係表の展開を区別する。
形式証明器は使っていない。証明本文、範囲を明示した重点的論理点検、有限計算の成功はそれぞれ別の保証である。

### E7の保型形式環・制限と判別式

証明の正本はCの [E7本文](../papers/sections/e7_restriction.tex)。自明指標の制限 `R6→R7` は全重さで全射で、`R7=C[V5⊕V7⊕V1]^(SL2×Gm)`、可換トーラス重さは `(-3,-5,1)` である。従ってR7は12次元の正規Cohen–Macaulay環。核は `b8 C_(ell=-2) ⊕ c C_(ell=-1)` であり、c自身は保型形式でない。全射性は上昇作用素の余核消滅と、既存BB閉埋め込み・高Veronese全射性・正規性から証明する。

**最小生成と低重さ関係。** Aの偶数153全生成元のうち、24個の奇数二元積はc²で割り切れて制限で消えるため、源表の偶数129元が制限後の全生成系を与える。奇数部分全体の生成定理は入力にせず、厳密QQ計算により69個の最小生成元（最大重さ46）へ簡約した。全二重次数の文字次元、分解可能部分の階数、60個の省略恒等式を照合した。69変数の多項式環をP、評価核をIとすると、全ての源単項式の評価からI_kを求め、下位関係の積の全空間(P_+I)_kを除くことで、重さ54以下の735最小関係を全係数付きで決定した。最初は重さ28の二関係で、28未満には関係がない。重さ54では `dim P54=1209, dim R7,54=477, dim I54=732, dim(P_+I)54=621`、新しい最小関係は111個である。各重さの完全な表は `e7ring:low-minimal-relations` を正本とする。全関係空間の基底2452本は源多項式へ独立に展開検算した。735本が全Iを生成するとはしていない。

Iの高さは69−12=57であるから、上記の関係数だけでもR7は完全交叉でない。最小関係の自由加群からIへの核のHilbert係数も54以下で定まり、最初の非零重さは42である。最小一次syzygy数は重さ42,44,46,48で順に1,5,14,33（`e7ring:first-syzygy-hilbert`）。これはHilbert係数からの帰結であり、syzygy代表の全係数を構成したという主張ではない。

**全関係の停止と有限行列式。** 全Iは重さ166以下の関係で生成される（`e7can:relations-166`）。証明はE6偶数環Aの153生成・関係上界166（八元正則列と214加群生成族によるt0=66、表示変更を使用）と、制限核 `J7=ker(A→R7)` のmaximal CM性、`a(J7)=−156`、八元正則列による生成上界136を入力とする。153変数表示と69変数表示の間のgraph idealで重さを保って代入するため、生成系の変更は上界を増やさない。E7の69個の重さと標準加群だけから得る上界332も、E6の表示を使わない別の保証として保持する。14源変数上のD7行列・乗法行列・語のGram行列を用いる `e7can:border-determinants` は、166以下の有限個の整数係数行列式によって全Iを指定する。これは消去idealの抽象的指定より具体的な全表示であり、疎な最小関係表の全展開とは区別する。実際の疎な核・最小化の計算範囲は54以下である。

**判別形式と全determinant加群。** 既知のWangのBorcherds積Φ195は `Theta_(E8⊕E7)/Delta` を入力とし、二つの根鏡で位数1と57を持つ。Φ168から27次の消失を除いて準引き戻すと得られる。係数側では `Q7=disc15(4f³+27g²)/Res_(5,7)(f,g)³`、`D390=a5^57 Q7`、`Q6|c=0=16 a5³ Q7` を証明し、`D390=C Phi195²` と同定した。以下では非零定数を規格化して `Phi195²=D390` とする。

`C_h^(7)=(ker D7)_(ell=h)` と置くと、全det加群は `M7^det=ξC28^(7)` であり、係数二重被覆の補助変数ξは `ξ²=a5Q7, deg_(k,ell) ξ=(83,−28)` を満たす。積は `(ξp)(ξq)=a5Q7pq`、`Phi195=a5^28 ξ` である（`e7det:full-module`）。ξ自身はell重さが零でないので保型形式とは呼ばない。全指標環 `N7=R7⊕M7^det` は `R7[Phi195]` の二次体内での有限正規化と一致する。全加群の同定は係数二重被覆と保型形式環の整閉包の一意性による全次数の定理であり、最小生成元の列挙とは別である。Γ7とそのdet核の射影像は一致するので、この二次拡大は次数付き錐の拡大であって粗周期空間の二重被覆ではなく、`Proj N7=Proj R7` となる。

非零det形式の最小重さは195で、その成分はΦ195が張る。一方 `Theta197=ξa5^27b7=Phi195·b7/a5` は正則でΦ195のR7倍でなく、`R7[Phi195]` は非正規である。`K=7a4b7−5a5b6` とすると、全最小生成系は `ξa5^(28−j)b7^j`（0≤j≤28）と `ξK a5^(27−j)b7^j`（0≤j≤27）の57個である。重さは195,197,…,251と201,203,…,255。自明指標の69元も全指標環で非分解のままなので、N7の最小代数生成数は126、最大重さ255となる（`e7det:minimal-generators`）。

**全hの半不変加群。** `e7semi:positive-restriction` はh≥1について `0→C_(h−1)^(7)(−4)→C_h^(7)→R8(−6h)→0` を与える。固定係数次数(a,b)、a≥1で左の上昇作用素のCartan重さは `3a+5b+2h−5≥0`、a=0は恒等である。E8側はsliceから `C_h^(8)=b7^hR8`（h≥0）と分かり、R8のR7加群生成元1,uをb7^hとK b7^(h−1)/7へliftできる。帰納法によりC_hは `a5^(h−j)b7^j`（0≤j≤h）と `K a5^(h−1−j)b7^j`（0≤j≤h−1）で生成される。最小性にはa0,…,a3,b0,…,b5を0にし、さらに(a4,b6)²で割る評価を使う。評価idealのD安定性は不要である。R7,+の像は0、表示2h+1個の像は独立である。証明全文は `e7semi:minimal-generators` を参照する。

非負ell部分 `C_+=⊕_(h≥0)C_h` はR7[a5,b7,K]に等しい。`K²=−(49/2)b7²F8+(35/6)a5b7F10+(25/3)a5²G12` と同じ評価から、`C_+/R7,+C_+=C[A,B,T]/(T²)` を得る。各ell重さは1、Hodge重さは4,6,10で、非分解商のHilbert級数は `(1+zt^10)/((1−zt^4)(1−zt^6))` である。大域の全関係には、以下の116個の一次加群関係も必要である。加群全体には `H_C_h=t^(4h)H_R7+Σ_(j=1)^h t^(4h+2j)H_R8` が成立する。有限な高重さ探索なしに全hの生成数を確定するため、type計算の一律列挙は不要となった。

**全半不変加群の最小表示。** 制限の非分解商に適合する69生成元を22個のlift `α,β,Xi,Yi` と47個の制限零元 `Zν` に取り直す。R8の二元1,7uの関係は94本の `(Zν,0),(0,Zν)` と22本の `(-7β,α),(-7α²,β),(-7Yi,Xi),(-7αXi,Yi)` で全て生成される。全核性は `R[u]/(Zν,u²−α,αu−β,Xiu−Yi)=R8` の変数消去による。47元だけが `ker(R7→S8)` をideal生成するとは主張しない。116列のm/m²における一次部分が独立なので、この系は最小である。

各列(r,s)を `(-(rb7+sK)/a5,r,s)` へ持ち上げると、C1の116最小関係を得る。商はa5=0での消失とD7不変性からR7の多項式であり、最大係数重さは52。関係重さは18,20,…,56、個数は順に1,2,3,5,7,8,9,11,9,10,10,8,8,7,6,4,4,2,1,1である。`e7pres:kernel-direct-sum` は各(c,r,s)を `cP_j+rP_(j+1)+sQ_j` へ配置してK_hをK1のh個のshiftの直和とする。したがって全最小関係数は116h、全高次Betti多項式も同じshift和に従う。高次Betti多項式自体の値を計算したわけではない。C_+の全関係は116一次式とK²の一二次式で生成され、117式は全て最小である。C_+は17変数多項式環のSL2×Gm不変式環でもあり、13次元正規CM整域である。証明全文はCの `e7pres:*` を参照する。

**全指標環の全関係。** det57元には3248最小R7加群関係があり、最小209・最大301はいずれも一つの関係で実現する。全N7の最小関係は `I_R7` の最小式、この3248式、57元の対称積に対応する1653式に分かれる。`N7/R7,+N7=C⊕(M/R7,+M)` の二次零性により積関係は全て最小に残り、最高関係重さは510ちょうど、最高成分は一次元。総数は `μ(I_R7)+4901≥5636`。69変数環上のMの関係には既存I_R7の倍も含まれるため、R7上の3248という数と混同しない。積の係数三族は `e7full:source-products` で判別式Q7とa5,b7,Kにより指定する。全1653個の69変数での疎な展開は未実施。

**標準類と半不変加群の正確なCM範囲。** 大きなGL2主束を使う `e7plus:r7-class-group` は、全整数hのC_hが階数1反射的で、積の反射化が添字の加算、標準双対が `h↦28−h` になることを証明する。大域と頂点の類群はZ[C1]。`ω_R7^[m]=C_(28m)(−72m)` の最小数56m+1から、頂点で非Q-Gorensteinと分かる。`e7cm:window` のMCM範囲は全整数で0≤h≤28。h=29の双対完全列は両側がR(−68)→R8(−68)であり、高さ1のDVRでconnecting mapの非零性を確かめると、余核はC(−72)となる。従って局所cohomologyは `H¹¹(C29)=C(72)`、重さ−72である。h≥29ではdepth11で、重さ4h−188の非零成分が持続する。全欠損の表示は下記の二chart模型と有限行列で与える。C_−1はdepth2で中間cohomologyはH²=Cだけ。m≥2の標準反射冪はdepth11である。

**階数1の分類と基本関係核。** 類群とCM範囲から、R7の頂点で階数1 MCM加群はC0,…,C28の29種類となる。`det K1=C_−1(−20)` の類は−1であるため、二つの階数1 MCM類（0,…,28）の和にはならず、K1は局所でも大域でも直既約である。既存のK_hのshift直和は、この一つの階数2 MCM加群で全てを記述する。分解のKrull–Schmidt一意性や高次自由分解の全Betti表は主張しない。最小重複度やscroll型は数値的な類似だけでは結論できず、採用した定理ではない。

**C_+の標準加群と30個のMCM類。** `e7plus:canonical` ではT7にトーラス重さ−2のzを加える。最高次微分形式のトーラス重さ−58、Hodge重さ72に加え、dzがellを1増やすため、標準成分はh≥1でC_(h+28)(−72)となる。h+29としない。最低成分C29の59元は重さ188,…,246（30個）と194,…,250（29個）であり、type59・a=−188を得る。P=ell正次数idealの通常冪はsymbolic power及びtailと等しく、`ω_C+^[m]=P^(29m)(−72m,28m)`、最小数58m+1。類群は大域・頂点ともZ[P]で、Weil因子D=V(P)の符号ではK=−29D。C_+/P^nをR7上の有限直和として局所cohomologyを計算すると、P^nは0≤n≤29でのみMCM、n≥30でdepth12となり、負の類は標準双対で排除される。最初の欠損H¹²(P30)は二重次数(−72,29)の一次元である。

**全指標環との両立。** R7の非Q-Gorenstein性とN7のGorenstein性は両立する。determinant被覆には因子に沿う分岐があり、非Q-Gorenstein環のindex-one coverとは呼ばない。

**標準解消と全高次欠損。** `X7+=Proj_R7 C_+` は二つのA¹²で覆われる滑らかなprojective small解消で、`ω_X=O_X(28)(−72)`。R7の反射的標準環の相対Projでもあり、canonical次数1の57元で生成する。頂点のscheme fiberはP²内の二重直線で、被約P¹の法束も決定した。頂点fiberを除いたHodge粗商は既存のΔ7であり、Hodge twistを保持すると `K_Δ7=28E−184λ` を回復する。C_+の正ell ideal Pのblowupも `Tot_X O_X(−1)` という滑らかなsmall canonical modificationとなる。

**欠損加群の全表示と完全CM分類。** `E_h=Ext¹_R7(C_h,ω_R7)` はh=28+n≥29に対し、116基本式から作る `(2n−1)×116(2n+1)` 行列の余核で完全に指定でき、最小生成数は2h−57である。行列の列を全て最小関係と主張しない。E29=C(−72)に続き `E30=C[u,v](−62)`（重さu=4,v=6）をR7作用も含めて同定した。h≥30の全台は `Spec Q0`、`Q0=C⊕(u,v)² C[u,v]` で次元2。二次元CMとなるのはh=30,31,32だけで、全h≥33ではdepth0である。

**頂点の有限長部分とCM商。** s=h−29、B7のell成分をB_(ell)とすると、全ての頂点有限長部分は

\[
H^0_{\mathfrak m}(E_{29+s})=\mathsf T_s(-72),\qquad
\mathsf T_s=\operatorname{coker}(D_7:B_{-s-1}\longrightarrow B_{-s}).
\]

係数次数(a,b)で `3a+5b≤2s` の有限個だけが寄与し、次元はSym^a(V5)⊗Sym^b(V7)の最低重さ `−2s+3a+5b` の重複度である。これはR7加群としての同定で、Hilbert級数だけの一致ではない。二つの最高係数a5,b7を逆転したČech複体と、`H²_(a5,b7)(B7)` の分母指数和による有限濾過を用いる。各濾過商はC[u,v]の有限自由加群で、R7作用はρ0を経由する。二つの不変式 `2u²−5a3a5`, `3v²−7b5b7` は濾過上で2u²,3v²として作用するので正則列になる。これによりH⁰を除いた商は二次元CM、全hでH¹_m(E_h)=0である。有限長部分と二次元商による濾過はsequentially CMの定義を満たす。

**標準完全列の非分裂と最小生成元。** `e7def:extension-nonsplit` により、完全列が分裂するのは29≤h≤32だけである。h≥33では次数を忘れて頂点で局所化しても分裂しない。n=h−28≥2では、有限長部分の全重さが72以上である一方、E_h/mE_hの最大重さは76−4n≤68なので、H⁰_m(E_h)⊂mE_hとなる。これとNakayamaの補題が非分裂を与える。同時にCM商の最小生成空間はE_hと同じで、最小数2n−1と各重さを受け継ぐ。局所E_hは非零有限長直和因子を持たないが、加群全体の直既約性や非零拡大類の完全分類を結論したわけではない。

**有限長部分の最初の重さ。** s≥4に対しT_sの最初のHodge重さα_sは、sが偶数ならs、s=9または奇数s≥13ならs+1、s=5,7なら10、s=11なら14である（`e7def:torsion-initial-weight`）。従ってH⁰(E_(29+s))の最初の重さは72+α_sとなる。下界は係数添字和q=d−s≥0とq=0,1の導分行列から得られ、例外の上界はG5,G7,a0G7で与える。全範囲の証明を本文に置き、有限計算による外挿としない。

**全整数の半不変加群のdepth。** h≥0の既存depth表と、上のCM濾過をbidualityで結ぶと、h=−4,−3,−2ではdepth4、h=−1またはh≤−5ではdepth2となる。m≥1では `H²(C_(-m))=T_(m−1)`、H³は零、H⁴は `H²(E_(28+m))(72)`、5≤i<12のH^iも零である。これらは既存の `H²(C_−1)=C` とshiftまで一致する。D=RHom(-,ω_R)の二重双対と局所双対性は既知の一般論であり、具体的な非単調のdepth表の先行性は未確認である。

**境界の一般点での厚み。** `H²_(a5,b7)(B7)_(-n)` のC[u,v]自由基底数をr_nとすると、その生成函数は

\[
\sum_{n\ge0}r_n z^n=
\frac{z^2}{(1-z)^4(1-z^2)^2(1-z^3)^2(1-z^4)^2(1-z^5)(1-z^6)}.
\]

p=kerρ0でのE_(28+n)の長さはr_n−r_(n−1)で、n=2,3,4,5の値は1,3,8,18である。さらにI=(a5,b7)B7に対してCM商のannihilatorは正確に `R7∩I^(n−1)` であり、p-primaryである（`e7def:cm-annihilator`）。純分母 `1/(a5^i b7^j)`（i+j=n）がI進位数n−2以下の全係数を検出することが逆包含の理由である。p^(n−1)による消滅は鋭く、p^(n−2)による非消滅は一般点でも残る。具体的な重さ20の不変式Θ20とČech証人は `e7def:sharp-annihilation-witness` に置き、独立な整数checkerを用意した。収縮idealをpの通常冪と同一視しない。h=30,31,32では有限長部分が零なので全E_hのannihilatorでもある。h≥33の全E_hのannihilator、非零拡大類、特殊点の局所同型型は残る。

**明示証人と負制限の障害。** 全s≥4のT_sの非消滅には、loweringで消えるa0,b0（ell=−4,−6）と混合二次式G5,G7（ell=−5,−7）の積を使う。原稿のG5,G7の整数係数、sl2交換子、D7像への非所属を `verify_e7_deficiency_torsion.py` が検算する。一方、既存のquartic式I,J,Tは負制限の非lift障害を明示し、h=33,35またはh≥37で特定のHodge重さの有限長類を与える別の有効な情報として `e7def:odd-torsion` に保持する。全hの分類は有限範囲からの外挿ではなく、Čech複体と最低重さベクトルの一般論による。

**被約例外集合。** 全例外集合は二次元境界Spec Q0の被約逆像であり、その正規化はP¹×A²。正規化余核は頂点の被約曲線F≅P¹上のO_F(1)で、頂点以外では同型となる。これはambientな頂点fiberの二重直線のnilradical O_F(−1)と異なる。二chartの像環 `C[w,z,r²,r³,zr]` と `C[α,t,r²,r³,tr]`、正規化の厳密な貼合せを `e7proj:exceptional-normalization` に記す。全例外集合であることはE29・E30によるfiberのcohomologyとStein連結性から証明する。

**例外集合上のcohomologyを使う次の比較。** 正規化完全列をπで押すと、H⁰(P¹,O(1))の二次元が境界正規化で欠ける一次項u,vに一致し、π_*O_E=Q0、R¹π_*O_E=0を得る。負のtwistでの同じ完全列はE上のH¹を明示するので、X全体の欠損との比較に使える。ただしXのideal sheaf I_EのH¹が消えることは別問題であり、高いnの `H¹(X,O(−n))=H¹(E,O_E(−n))` を仮定しない。

**生成数の幾何的説明。** 頂点fiberの二重直線Fには `O_F=O_P¹⊕O_P¹(−1)` という加群表示がある。H⁰(F,O(h))の2h+1次元がC_hの最小生成数、H¹(F,O(−n))の2n−1次元がE_(28+n)の最小生成数を与える。後者のbase changeは二affine Čech複体の末尾の右完全性を使い、πのflatnessを仮定しない。頂点fiber全体を除いてからHodge商を取るので、この二重線をBBの特殊cuspのscheme fiberと読み替えない。

**負の制限の有限長障害と独立検算。** `C_−s^(7)→C_−s^(8)` の余核は `3a+5b<2s+5` の有限個の係数次数(a,b)だけで調べればよい。各次数で余核の次元は `η_s=d8(a,b,−s)−d7(a,b,−s)+d7(a−1,b,−s−1)`。d7はSym^a V5⊗Sym^b V7の最高重さ−2s+3a+5b、d8はSym^a V4⊗Sym^b V7の最高重さ−2s+4a+5bの重複度で、負最高重さのときは零とする。s=4,a=2,b=0の `12a0a4−3a1a3+a2²` はE8側に存在するが、E7側は最高重さ−2なのでlift不能。`I_s=b7^s im(C_−s^7→C_−s^8)` はR7部分加群であり、R8のidealと仮定しない。`J_s=R8∩b7^s B8` との商が有限長であることだけで全欠損の台が決まる。この余核だけからE_hのCM性を判定したりR8作用を与えたりしない。s=5では負制限余核は係数次数(2,1)の一次元でE34内の重さ82を与える。s=7では負制限余核は四次元だが、E36の全H⁰は六次元であり、重さ82,84の二成分をこの単射だけでは捉えられない。全H⁰にはČech導分余核を用いる。明示代表は `python scripts/verify_e7_deficiency_torsion.py --s 5 7 --include-bases` で再生成できる。

**一次資料と確認範囲。** Stacks Project [023T](https://stacks.math.columbia.edu/tag/023T)、[0EBJ](https://stacks.math.columbia.edu/tag/0EBJ)、[0EBM](https://stacks.math.columbia.edu/tag/0EBM)、[0AVB](https://stacks.math.columbia.edu/tag/0AVB)、[0A7M](https://stacks.math.columbia.edu/tag/0A7M)、[0B5A](https://stacks.math.columbia.edu/tag/0B5A)、[0DW4](https://stacks.math.columbia.edu/tag/0DW4)の本文を確認した。fpqc降下・反射的延長・CM双対性は既知の一般論である。Van den Bergh1991の[著者版](https://cantate.be/site/stanley.pdf) Theorems1.2–1.3は一般のcovariant加群のCM性の十分条件を与える。本件の具体的な類群・正確なCM範囲・直既約性の先行性は未確認。新設証明を独立AI点検し、既存checkerのh29/30・逆半不変Hilbert係数・二重Hilbert相反性も照合したが、形式証明・人間の最終確認ではない。

**標準加群とGorenstein性。** `e7can:canonical` は還元群模型の有効GL2作用の自由閉軌道の主部分、余次元評価、最高次微分形式の降下から

\[
\omega_{R_7}\cong C^{(7)}_{28}(-72),\qquad a(R_7)=-184
\]

を与える。最低標準重さ184はa5^28に対応する一次元で、CM typeは正確に57である。標準加群の生成重さは184,186,…,240の29個と190,192,…,244の28個である。特にR7はCMだがGorensteinではない。一方 `M7^det=ωR7(−11)` と実際の積による完全pairing、有限射の双対性から

\[
\omega_{N_7}\cong N_7(11),\qquad a(N_7)=11
\]

となり、N7は12次元のGorenstein環である（`e7can:all-character-gorenstein`）。E6の全指標環の深さ2・quasi-Gorenstein性とは異なる結論である。

**E8への制限の完全な欠損。** a5=0による全重さの制限には、`ker(R7→R8)=a5 C_(-1)^(7)`、`coker(R7→R8)=C(−4)` が成立する（`e7e8:restriction`）。従って欠けるのは重さ4の一元u=a4だけである。b7≠0で `s=b6/(7b7)` を用い、`A_i=b7^(4−i)[t^i]f(t−s)`（0≤i≤4）、`B_j=b7^(6−j)[t^j]g(t−s)`（0≤j≤5）を作ると、全て大域的な多項式となりR8を自由生成する。重さは4,10,12,16,18,22,24,28,30,36,42。E8の多項式性自体はHashimoto–Uedaの既知結果であり、ここでは係数座標と制限像を直接決定している。

残る10元を重さ順にx1,…,x10と書けば、像は `S8=C[u²,u³,x_i,ux_i]`。22個が最小生成元で、`A=u², B=u³, X_i=x_i, Y_i=ux_i` に対する全最小関係は `B²−A³, AY_i−BX_i, BY_i−A²X_i, Y_iY_j−AX_iX_j (i≤j), X_iY_j−X_jY_i (i<j)` の121本である。最大生成重さ46、最大関係重さ92。全核性は一意正規形、最小性は各細分次数の互いに素な二単項式だけのfiberから証明する。正規化は `R8=S8[u]`、導手は `(u²,x1,…,x10)R8=S8,+`、`R8/S8=C(−4)`。頂点ではdepth1で `H¹(S8)=C(−4)`、中間次数2〜10の局所cohomologyは零である。頂点外で正規化が同型なのでProjは一致する（`e7e8:image-relations`, `e7e8:conductor`）。

**E8判別式と準引き戻し。** `Q8=disc14(4f³+27g²)/Res_(4,7)(f,g)³` は普遍係数環でb7²をちょうど因子に持ち、`P8=Q8/b7²` は既約、二重次数(144,−60)である。`Q7|a5=0=−729b7Q8`、`D504=b7^58Q8=b7^60P8` を証明した。b7=0でhの次数が14から12へ下がることが追加因子の原因であり、既約な分岐式としてQ8をそのまま使ってはいけない。既知の `Phi252=Borch(E4²/Delta)` は被約根鏡に一次で消え、`D504≍Phi252²`。Phi195から57次を除く準引き戻しに等しい。

係数平方根η²=P8、degη=(72,−30)を使うと `Phi252=b7^30η`、`N8=R8[Phi252]`、唯一の関係は重さ504で、a(N8)=10となる。これらの環構造・Borcherds積・Jacobianの一元性自体は既知である。一次資料はHashimoto–Ueda [arXiv:1406.0332v2](https://arxiv.org/abs/1406.0332v2) §6・Lemma6.1と同節末尾の判別式公式、Dieckmann–Krieg–Woitalla [arXiv:1707.05029v4](https://arxiv.org/abs/1707.05029v4) Cor5.3/Remark5.4/Thm5.5/Cor5.7（Ramanujan J.48(2019),385–398）で本文を確認した。DKWのRemark5.4にある入力のq係数は、直接展開では73764となる。判別式の絶対Fourier規格化にはこの先頭項計算だけでは足りない。

`Phi195²=D390, Phi252²=D504, t²=a5/b7` の係数規格化では、29個のtop族のt^(57−2j)係数は共通符号の±27i Phi252、28個のK族のt^(55−2j)係数は±189i uPhi252である。通常のdet形式の制限は零だが、一次準引き戻しには `0→ξa5C27→M7det→M8det(1)→0` が成立する（`e7semi:first-normal`）。periodの線形法線による準引き戻しは非零定数倍で比較し、指定した係数法線の定数とFourier絶対規格化を同一視しない。

**残る計算と再開方法。** E7のdet57元の最小加群関係は3248本と決定し、非負半不変式代数の117最小相対関係と全指標環の最高関係重さ510も本文に証明した。因子類群、標準反射冪、29/30個の階数1 MCM類とK1の直既約性も確定した。h≥29の全欠損は `e7def:all-presentations` の行列、E30の作用はresidue、全h≥30の台は負の制限の有限長余核で決定した。欠損のCM性・H⁰の全体・一般点長さはČech法で決定した。CM商のannihilator・鋭い消滅指数・局所非分裂・CM商の最小生成系を入力に、次は小さいnでCM商を消す元の有限長部分への作用を求め、全E_hのannihilatorと非零拡大類を有限行列表示と照合する。滑らかな標準解消とHodge商Δ7の比較は `e7cone/e7proj` に証明を置く。未完なのは自明指標の重さ54を超える疎な最小関係・高次syzygy、1653積を69変数で全展開する計算、具体的成果の先行性の確定である。116基本式の再生成は `compute_e7_semicharacter_relations.py` を使い、det3248式はその28個の配置から回復する。自明指標の延長は既存69源多項式と `compute_e7_relations.py --estimate-only --max-weight <上限>` で規模を見積もり、必要な二重次数へ絞る。166までの総当たりの実用性は未確認。Φ195・Φ252とE8環の既知性を明記し、具体的な2h+1表示・最小生成数・係数比較の先行性は未確認とする。

### 現在の核心

modular interiorのstack比較、全内部graph、二段階W2とsmall Q-factorialization h、全例外集合S7、実際の被約境界と全被約cusp fiberの正規性を決定した。新たに正負の鏡因子環、BB6/BB7のcanonical modifications、実際のCox wall、一般j（∞を含む）のhの全閉点での被約scheme fiberを得た。Looijengaの全semitoric模型は正のchamberと同定し、収縮標的W14とarrangement模型からグラフへの非有限射を確定した。quartic HKLでは三壁の完全接表現と有限群、明示部分族の局所Rees模型まで比較した。正規化した全arrangement模型=W2と両射の整合も証明した。最後のHKL chamberの三層の被約閉包は正規化後にBB6⁺,Δ7,BB8となり、Hodge収縮のStein因子はBB6,BB7,BB8と決まった。残る核心は途中の壁のstrict transformと共通模型、正規化前の閉包・特殊二値のscheme構造と境界stackである。証明はBのphase・looijenga_comparison・hkl_last_chamber・hkl_transverse_models各節を正本とし、一般理論の既知性と本件の先行性未確認を区別する。

周期比較が完成したため、係数環の計算は保型形式環の計算として解釈できる。
既知232元の生成環は全Rに等しく、その生成族は最小で最大重さ51である。全136/135・係数総次数29/28の有限判定は独立整数検算を通過した。Aの153元・最大54、Mの103元・最大51も全次数で最小であり、指定した生成族による全関係上界は168・166・171・184となる。全関係は `inv:source-border-determinants` の行列式で指定済みであり、追加の計算課題はそれを疎に展開・最小化することである。Aの全関係≤166、Mの全A関係≤171、平方を含む5356個の奇数積≤102から256変数表示を作り、追加24偶数元を消去して232変数へ降ろす。全Rに対する各重さの全関係・syzygyの明示計算は58以下に限る。全5356奇数積は構成済みで、純八次全環の32元342関係の最小表示も得た。混合一次ではT7自由210・最小P8 Betti数162対162、A_gの42元に対する関係上界130を得た。具体的な1260自由関係の係数の復元・最小化は、計算手順を保持しておく発展課題とする。行列式による全核の指定と、疎な最小関係表の全展開を区別する。有限QQモデルの七式基底と、四式から十一式までの別経路の基底を持ち上げ・乗法の検査に使う。低評価像1211と実N7≤58の1232次元の区別を保持する。中間環のS2化と全Rの深さ2を混同せず、構造結果と有限表示の公表準備を、関係の最小化とは別に進める。
重さ27750の共変式族は冗長な明示構成として保持する。実用的な関係構成には、全生成を認証した232元、関係上界168、全Hilbert級数と偶奇の加群構造を用いる。
`H2` の `u²` と `H6` の `c=単元·u`、それぞれのHodge符号の違いは本文で処理した。
全Noether–Lefschetz層の可算和をHartogsの除外集合とせず、閉代数的な係数側のincidence集合と、周期側の局所有限な鏡の交差を用いる。

### 境界の両chamberと実際のCox商

証明の正本はBの [boundary_chambers](../papers/sections/boundary_chambers.tex)。BB6の鏡D6に対する正負の反射的因子環を有限生成と証明し、正の一般fiber P(1,1,2) と負の一般fiber P(1,2,2,3,3,4,4,5,6) を区別した。正の模型は全境界でterminal、内部はGHS2007 Cor2.16からcanonicalで、相対Kは正である。Δ7→BB7も同じ意味でcanonical modificationである。W2→Bbarのcanonical singularityを証明したという意味ではない。

W2→正の模型は、境界の三つの係数gaugeを用いてE8中心(A,C)の重み(1,3)の変更へ同定した。B-gaugeはétale局所のsliceであり、大域的に一意な規格化ではない。鏡のpullbackはΔ7+3Δ8。Cox重みはy=(-d,0),B=(1,0),a=(1,1),b=(2,3),ε=(0,−1)で、W2 chamberは0<s<r、グラフはwall(1,1)。Hodge式 μ*λ=H−(Δ7+Δ8)/2 と、Cox開集合の補集合の余次元2を使う全切断環の同定が根拠である。

wallのa=1 chartは、負重み(d,1)、正重み(1,1)のaffine商となる。j0の有限μ3は生成元を反転して、z・負a型・Qに指標1、n・P・負b型に指標0で作用する。j1728はμ2でz・負b型・n・Pに指標1、負a型・Qに指標0。有限群を先に消して特殊fiberの被約性を推定しない。一般j（∞を含む）の全scheme fiberの被約性は、二つの正座標chartでfiber ideal=(z−zj,n,y)と求めて証明した。

`verify_boundary_canonical_models.py` は三gauge、全32のCox support、因子類、有限characters及びE6/E7の全非自明な巡回群のageを厳密検算する。原典GHS Cor2.16とMorrison–Stevens1984 Thm2.3(iii)を確認し、別のAIによる有限群の手計算と論理点検も通過した。形式証明器は用いていない。

### Semitoric模型と原典の適用範囲

証明の正本はBの [looijenga_comparison](../papers/sections/looijenga_comparison.tex)。`loosemi:boundary-dimension` は、等方直線Iのpositive cone内のfaceを実際に定めるlong normalsのGramが負定値となることからrank≤2を使い、零次元cusp上のstratumを次元≤2と抑える。等方平面JではJ⊥/Jのprojected normalsのrank≤2から、modular curve上の全次元≤3を得る。元のnormalsのspanにJが含まれても、J⊥上の形式のrankは増えない。

`loosemi:positive-mirror` はneat levelで各λ^k(kH_i)の切断を合わせ、BB射とのjoint mapが有限であることを示す。正次元の既約compact fiberがあれば、各鏡に全包含されるか完全に避けるため、誘導arrangement complementの局所Stein性に矛盾する。Loo Proposition7.3の指数kはHodge lineがBBへ降下するNの倍数とし、closureの正規化への有限pullbackではfiberを支配する成分を取る。有限群商でτ*D6=2D_totalとなることから正の鏡のamplenessが下降する。smallnessと反射的因子環の一意性によりsemitoric=BB6⁺、さらにcanonical modificationと分かる。

`loosemi:intersection-normalization` はこの有限pullbackとStein性の適用範囲を独立に明記する。Lを含む鏡を除いたproper restriction、算術stabilizer、両種cuspのsupport spaceの制限を確認し、Yu–Zheng Theorem A.10により交叉閉包への有限射を得る。非常に一般の点での単射性は本件で証明するので、同論文Condition A.3を未確認のまま用いない。Looijenga §3A・§5Aの記述により交叉に境界だけの成分は生じず、全fiberを含む飽和近傍の鏡補集合にLemma3.1・Proposition5.3を適用する。任意の開部分集合がSteinであるとは仮定しない。

`loosemi:nested-positive-models` は、E7のproper restrictionが平方−2・divisibility2のE8鏡配置であることを用い、そのsemitoric模型をΔ7及びBB7上の正のBB8因子環の相対Projと同定する。`phase:w2-positive-factorization` によって正のE6模型の鏡閉包自身もΔ7に同型である。E8側は空配置なのでBB8から有限延長があり、BB6への合成が既知の閉埋め込みであることから、BB6⁺への射も閉埋め込みとなる。これらは粗空間についての結論であり、CのHodge粗商応用を使わない。

**HKLの最後のchamberへの適用。** ADL Theorem1.1(3)・1.2(1)のQ-Cartier化とYu–Zheng A5/A10を用いる具体的な比較は、下の「Quartic HKLの最後のchamber」にまとめる。含有鏡を除いたproper restrictionとfull stabilizerを確認し、境界での追加の適合性を証明した。閉包の正規化は決定したが、閉包そのものの正規性・scheme構造は別問題である。

**一次元交叉の十分条件を使わない理由。** Q=U1⊕U2⊕E8(−1)⊕A2(−1)、I=Qe1とし、A2の単純根をα,β、r=2α+β、s=α+2β、E8の単純根をw_iとする。十三本
\[
 r,\ s,\ r+3e_1,\ r+3e_2,\ r+3f_2,\quad
 r+3(e_2+f_2+w_i)\quad(1\le i\le8)
\]
は全てprimitive norm−6、divisibility3である。(e2+f2+w_i)²=0、A2成分に互いに素な係数があり、pairingに−3があることから直ちに分かる。差を取るとI⊥全体を張るため、その鏡のraw intersectionは等方直線Iとなる。しかしI⊥/Iでの壁の共通部分は0で、positive cone内のfaceではない。従って上のsupport次元評価と矛盾しない。2003年著者版Prop7.2/Cor7.5の一次元条件を無条件に援用せず、文言の解釈や未確認のerratumを主張しない。刊行版の該当本文との照合は未実施。

Looijenga–Swierstra2008 Appendix Theorem4.4はtype IVで**二次元交叉**を条件にする。符号を本稿へ直すとnonnegative planeを排除すればよく、そのK⊥がlong normalsで生成されるなら負定値Gramを持つ少なくとも十本を選べ、rank≤2に矛盾する。semitoric由来の境界strataは次元≤3、内部arrangement由来は≤1であり、収縮後も境界の余次元は≥2。ample Hodge powerのHartogs延長からhat=ProjTを得る。

**一次資料。** Looijenga2003著者版 [PDF](https://webspace.science.uu.nl/~looij101/ivarrdmj2a.pdf) の§3 Lemma3.1・§5 pp.23–25のretractionと誘導arrangement、Definition6.1・Example6.4・Notation6.5、Theorem6.7、Lemma7.1、Proposition7.3、Theorem7.4を使用する。頁は著者版の印刷頁。Looijenga–Swierstra2008 [著者PDF](https://webspace.science.uu.nl/~looij101/periodmap5a.pdf)、*J. Reine Angew. Math.* 617,169–192、[DOI](https://doi.org/10.1515/CRELLE.2008.029)はAppendix Theorem4.4（著者版p.21）。ballの場合のTheorem4.5の一次元条件とは区別する。

### 全arrangement模型の同定

`looglobal:arrangement-is-w2` により、正規化されたLooijenga arrangement模型ZはW2に同型で、BB6とW14への両射も一致する。従ってZから正規化グラフへの標準射はhそのものである。semitoric=BB6⁺、arrangement=W2、収縮標的=W14を区別する。

核心は有限normal neat levelの三鏡の**実際の**局所方程式x,y,x+yである。原典Part II §5A（著者版p.23）は閉包の任意の非空交叉が内部と交わることとretractionによる配置の引戻しを明記する。したがって境界だけに新しい高rank交叉は生じない。D_total=ΣH_i、Q=ΣO(H_i)と置けば、
\[
 \mathscr J=\mathscr Q\otimes O(-D_{\rm total}),\qquad
 xy(x+y)\mathscr Q=(y(x+y),x(x+y),xy)=(x,y)^2.
\]
配置blowupのbirational主成分をgraph[x:y]の閉包として扱い、Part I Lemma2.4、Part II §§3A/5Aの構成と照合すると、正規化されたBl_Jを得る。非flat base changeとRees環の交換、被約中心ideal=(x,y)、ambientなregularityを仮定しない。

二生成idealのblowupはP¹への閉埋込みを持ち、有限正規化後もfiber次元≤1。semitoric境界次元≤3よりその逆像次元≤4となり、12次元模型に境界だけの例外素因子は生じない。有限levelのtautological idealはO(−2ΣE'_a)で相対ample。有限群が成分を推移的に置換し、τ*E=eΣE'_a（e>0）となることを用い、−EのQ-Cartier性とamplenessを下降する。

内部の一般E8点の法方向の群はW(A2)×μ2で、不変式の次数は2,6、粗空間上で正規化された例外付値は(1,3)。W2と共通の唯一の付値νについてf_*O(−mE)=I_{ν,m}であり、十分可除なVeroneseの相対Projから同型を得る。W14のseparatednessと正規化graphの普遍性により、両射とhも一致する。全境界の粗模型の同定であり、全境界stackの慣性を同定した主張ではない。

参照：Looijenga Part I [著者PDF](https://webspace.science.uu.nl/~looij101/ballarev.pdf)、*Duke Math. J.* 118 (2003),151–187、Definitions1.1–1.2・Lemma2.4（著者版pp.4–5,9）。Part II §§3A/5A/7は前段の出典を用いる。一般のarrangement blowupやvaluation-Projの一意性を新規原理としない。


### Quartic HKLの最後のchamber

証明の正本はBの [hkl_last_chamber](../papers/sections/hkl_last_chamber.tex)。ADLの最後のchamber `0<a<1/9, 0<b<1` はhyperelliptic・unigonal配置のsemitoric模型である。その中のZ7,Z8,Z9の被約閉包C7,C8,C9について、有限正規化射により

\[
 C_7^\nu=\overline M_6^+,\qquad C_8^\nu=\Delta_7,\qquad
 C_9^\nu=\overline M_8
\]

を得る（`hkl:last-chamber-normalizations`）。Ambient BB内の被約閉包Djの正規化はBB_(j−1)であり、正規化したsourceからambient BBへのHodge収縮のStein分解は `Cjν→BB_(j−1)→Dj` となる（`hkl:last-chamber-stein`）。最初の二射は既存のcanonical modifications、三番目は恒等射である。

**格子と群。** N=2U⊕E8(−1)、Λ19=N⊕D9(−1)とし、前六座標のhyperelliptic normalsを2e1,…,2e6とする。その直交補格子Λ13=N⊕D3(−1)でv=2(e7+e8+e9)を取り、Q6=v⊥=N⊕A2(−1)を得る。Z7はcodimension7だが、含むambient hyperelliptic鏡は六つだけであり、arrangement flatではない。Full Γ19=O⁺(Λ19)内のnormalizerは `W(B6)×O⁺(Q6)`。前六座標の根系D6を保存すること、指数3と指数2の二段gluingから、線形restrictionの核W(B6)・像O⁺(Q6)を得る。射影的に自明な核はさらに−id_Q6を含み、coarse quotientはM6となる。Stable ambientへ替えた場合の線形核はW(D6)なので混同しない。

**配置の制限。** Proper restrictionはH6だけで、nodal H2を加えない。交わるhyperelliptic vectorを `w=2(n;a,b,c)`、s=a+b+c奇数とすると、射影の平方は−4+4s²/3。負となるのはs=±1で、射影の3/2倍がprimitive norm−6・divisibility3となる。Unigonal鏡は領域内では交わらない。これはLO2019の式(5.2.23)の `q13⁻¹Hh(13)=Hu(Q6)` と一致する。

**境界で必要な追加確認。** Yu–Zheng A10は含有鏡を除く規約を明記しないため、証明を本件で補う。等方直線では内在的なfaceの相対内部に会う最小ambient faceを取り、spanの交叉が内在的spanに等しいことを使う。等方平面では射影normalの平方が零ならその平面に属し、新しいsupport条件を課さない。従って両種cuspのsupport spaceが制限と両立し、境界torus・abelian torsorの格子の射は有限核を持つ。Neat levelから有限商で下降し、full stabilizerによる一般点単射性を合わせて有限正規化射を得る。A3を仮定せず、arrangement complementのA14を適用しない。

**先行研究と残る問題。** 一般の有理部分空間の閉包に関する記述はLooijenga2003著者版p.32のLemma7.1直後、有限延長はYu–Zheng arXiv v2 pp.19,22–23、最後のchamberの同定はADL arXiv v2 Theorems1.1(3),1.2(1)を確認した。LOの群・配置はarXiv1607.01324v1 §§1.2,1.4,1.6–1.7、式(5.2.23)による。一般構成・quartic HKLの解決を新成果とせず、具体的な格子・群・本稿の模型との同定として位置付ける。Cj自身の正規性・scheme構造、途中の壁のstrict transform・共通模型、stack比較は未決定である。

### Quartic HKLの接表現と制限Rees模型

証明の正本はBの [hkl_transverse_models](../papers/sections/hkl_transverse_models.tex)。ADLの壁c=3/4,7/9,9/11の対をP(1,1,2,4)上のd²+a²c³+b⁸、d²+a²c³+ab⁵c、d²+a²c³+ab⁷と書く。完全自己同型群はGm×μ2、Gm、Gm。primitive変数重みは(0,3,8,12)、(0,4,10,15)、(0,6,14,21)であり、係数重みは方程式重み−単項式重みとする。

weighted degree8のJacobian商は各18次元。三fold自身の変形q+αz+βx3²の二方向を加え、全て20次元・零重み無しとなる。正負次元は13/7、12/8、11/9。E14のdeckはJacobian18方向には自明でαだけを反転する。変形範疇はADLのL=O(2)のindex-one coverを保持するQG smoothable locusに限定する。正の粗置換模型はW14、P(w)、P(n)となるが、quartic側の一般μ2はE6図式標識付き有効stackには存在せず、直接のstack同型を妨げる。

E13では正の12係数とλb⁸、E12では正の11係数とξab⁵c+ηb⁸を使う。KSは単射で、共通μ2を除いた重みは(−1;w)、(−1,−3;n)。前者は第一段階のpoint weighted blowup、後者はstack P(1,3)上の⊕O(−n_i)を零切断で変更するRees模型である。vector bundleはstack上の記述で、粗曲線上のvector bundleとは主張しない。後者の共通模型の粗空間は、proper・quasi-finite・normalから粗グラフの正規化となる。η=1の残余μ3は(ξ,v_i)→(ζξ,ζ^(−n_i)v_i)で、本稿のq端点の商と一致する。

KS単射と同変形式座標は、選んだversal chart内の**形式的**な部分空間と完備化されたVGITの制限を与える。途中の壁をまたぐ大域HKL層のstrict transformが同じ部分族であること、標識・正規化・有限商の順序は未同定である。最後のHodge収縮の正規化後のStein因子はBB6等であり、Bbarではない。同じ接表現と一般点の周期だけでこれらを結論しない。

使用箇所はADL2023 [arXiv v2](https://arxiv.org/pdf/2108.06848v2) のTheorem3.8（局所VGIT、本文p.14）、Lemma5.4と証明（変形範疇とT¹、pp.34–35）、Theorem5.12/Table1、Theorem5.16。AHR2020 [刊行PDF](https://annals.math.princeton.edu/wp-content/uploads/annals-v191-n3-p01-s.pdf) Theorem1.2（p.676）は滑らかな閉点で接表現の商との共通étale近傍を与える。これらの一般定理を新規成果としない。


### 境界全体の正規性と実際の像の環

証明の正本はBの `cusp:boundary-normality`。正規化n:J14→Z∂は全域で同型であり、全jの被約fiberは既知の重み付き射影曲面そのものである。従ってQ=0、δ_j=h¹(O_Fj)=0、H²(O_Fj)=0。境界射の特殊fiberの多重度3・2、ambientなhの横断長さ4・2は別の情報である。

**pの上を除く部分。** `cusp:normal-away-p` のq-chartでは非最小根Rとt=a−5ARを用い、F4=t、F3=−4tR−10AR²、G5=−21R²−56R³、G4=70R³+210R⁴、重み(t,R)=(2,3)を得る。二つの実際のRees chartでcotangentの係数84と−10/3により正規化射のunramified性を示し、finite・universally injectiveと合わせて同型とする。有限群商と被約strict transformの一致も証明に含む。

**pの上の実際のstrict transform。** A=1、s=r−uε²/5で、境界の自然なsmooth stackは[(s,ε,u,v)/Gm]、重み(0,−1,2,3)、(u,v)≠0である。(s,ε)の通常stack blowupから二段階変更のsmooth weighted-blowup stackへ閉埋め込みを作る。ε-chartとs-chartの実際の多項式、s-chartの平行移動γ、V18/V4⁴=(5v³/(196u⁴))ζ+O(ζ²)を使い、一般jの余接空間を回収する。j0・1728ではμ3・μ2を保持し、第一chartのG5/G6、第二chartのe4/e10の一次項を使う。粗空間のblowupとstack上の通常blowupを特殊jで同一視しない。

**positive phaseと交叉。** Hodge character kの自明μ2を除いたq=k²に対して、a5=1のgaugeはτ=q^-2、b7=1のgaugeはτ=q^-3。前者はE7の粗重み、後者はαの重み−1とE8の十一重みを正確に与える。同じ係数の平行移動・規格化が重なりの遷移を与えるため、stackも貼り合う。第一例外因子上の二つの表示を非最小根へ戻すと、(f,g)=(x⁵+ux⁴,8tx⁷+vx⁶) および (ζx⁵+(u/64)x⁴,x⁷+(v/512)x⁶) となり、負方向の全係数が恒等的に零である。これがscheme theoreticなzero sectionと横断性の根拠である。

**形式函数の入力。** 各被収縮stack曲線は[P¹/G]（G=1,μ3,μ2）。P¹へのpullbackで K=N*Y/W2|F=⊕O(d_i)、E_Y=N*F/Y=O⊕O(1)、d_i=(1,2,2,3,3,4,4,5,6)。nested regular immersionからideal filtrationのgraded kernelを得てH¹を消す。Artin–Reesとradicalの比較はstack上で先に行い、m_z-adic商に移ってからtame coarse pushforwardの完全性を使う。通常のschemeの形式函数定理からR¹h_*I_Y=0、構造層の全射から像の正規性を得る。normal bundleの符号だけからambient germを決定していない。

**保持すべき障害。** coarse pushforwardとidealの冪は一般には可換でない。[A¹_x/μ2]→A¹_t、t=x²、J=(x)ではp_*J=(t)、p_*(J²)=(t)≠(t²)。本証明で使うのは基底から来るidealについてp_*(m_z^n I)=m_z^n p_*Iであり、上の偽の等式ではない。また、良いsource開を単に取るのでなく、その閉補集合のproper像を標的から除き、全Fを保って縮小する。

**初期像と実際の像の区別。** `cusp:generic-image-ring` の未正規化像は B0=K[[s,ε³−κsε²,ε⁴,ε⁵,ε⁶,ε⁷]]⊂C=K[[s,ε]]、導手ε⁴C、C/B0≅K[[s]]²である。実際の幾何学的中間環はB=Cと確定し、二つのelementary divisorの指数はともに0。B0の非正規性はZ∂の非正規性を意味しない。[有限余長中間環の研究ノート](boundary_intermediate_rings.md) に、乗法条件付きの完全分類、半正規性と正規性の同値、二つのBuchsbaum中間環、導手と任意欠損の反例を証明付きで保持する。これは実際の境界の未解決候補の列挙ではない。具体的分類の先行性は未調査である。

### 全グラフの有理特異点

`cusp:graph-rational-singularities` が証明の正本である。同じ余法列の対称積filtrationにa=0の因子を加え、H¹(O_[P¹/G])=0も使うと、構造層の全進位近傍のH¹が消える。tameな降下と形式函数からR¹h_*O_W2=0。全fiberの次元は高々1なので、[Stacks02V7](https://stacks.math.columbia.edu/tag/02V7)によりi>1も消える。W2の全域の有限商chartは `curve:global-candidate` にあり、[Greb2011刊行版](https://numdam.org/item/ASNSP_2011_5_10_2_413_0.pdf) Theorem4.3・§2.1・Remark2.1を一次本文で確認して、解消とLerayからBbar全域の有理特異点・CM性を得る。境界Z∂の正規性を入力とするのではなく、同じregular conormal計算から並行して従う。Q-Gorenstein性は仮定せず、既存の非Q-Gorenstein locusと両立する。有理特異点からfinite quotient singularityを結論してはいけない。

### 内部グラフとarrangement blowup

`loo:interior-arrangement` ではZ8=Sing_red(H6)=X8×BS3に沿う通常blowupを取る。Hodge frame上の安定化群はK8×S3で、K8は法線標準表現に自明に作用する。標準表現の不変式u,vの次数2,3から全mで(m^m)^(K8×S3)=(u^i v^j:2i+3j≥m)となる。有限群商とrelative Projの可換性、完成局所環の忠実平坦性とflagの座標変更により、この同定は全特殊周期点を含めて貼り合う。一般のcoarseでは−1がvを反転し、(u,v²)の原始重みは(1,3)。追加慣性を持つsmooth stacky weighted blowupとの同一視はしない。

Looijenga §7の領域側arrangement blowupはこの通常blowupであり、有限neat levelを経て元の群で割った粗空間がBになる。Theorem7.4のW14への射も稠密開で一致し、separatednessから全域で一致する。semitoric変更は内部上恒等だが境界では非自明であるため、全W2またはBbarを原典の全模型と同定したことにはならない。LO2018 Proposition6.5の一変数退化のK3 tail抽出と、本稿のパラメータ空間上の二段階変更は別の操作である。内部の抽象的構成を新規性の中心とはせず、境界の局所環・small収縮・慣性へ比較を絞る。

### 公表に向けた価値と一次資料の比較

公表単位はA＝E6環・欠損・判別式、B＝コンパクト化・境界・modular stacks、C＝E7環・半不変加群・標準解消の三稿とする。優先順位・達成基準は[研究方針](../00_research_plan.md)が正本である。各稿の序論は `introduction_algebra.tex`、`introduction_geometry.tex`、`introduction_e7.tex`。Aの共通基礎をB/Cで定性的に再述し、B前半のBB閉埋め込み→Cの全重さ制限・解消→B後半のHodge粗商の順に使う。Bの全コンパクト化・境界の証明は最後の応用を使わず、証明依存は循環しない。各稿は固定版の定理番号を引用して独立組版する。著者欄・PDF著者情報・本シリーズ草稿引用は著者空白とし、人間の最終確認は未実施である。

| 比較対象と確認箇所 | 既知の範囲と本稿への意味 | 公表前に区別・確認する点 |
| --- | --- | --- |
| H. Wang, *The classification of free algebras of orthogonal modular forms*, Compositio Math. 157 (2021), 2026–2045, Theorem 4.3（[arXiv:2006.02291](https://arxiv.org/abs/2006.02291)）。Shvartsman–Vinbergの非自由性も参照。 | `2U⊕E8(-1)⊕A2(-1)` のstable群の環が非多項式であること自体を新規性としない。 | 本稿の中心は正確な次数付き欠損・全Veronese分類・最小生成である。適用する群と指標を揃える。 |
| H. Wang, *The classification of 2-reflective modular forms*, J. Eur. Math. Soc. 26 (2024), 111–151, §5.2（[DOI](https://doi.org/10.4171/JEMS/1358)、[arXiv v2](https://arxiv.org/pdf/1906.10459v2)）。 | 同節の一般の反射形式のquasi-pullbackのリストにはE8⊕A2も含まれる。Φ168の存在だけを新結果としない。 | 係数判別式との一致、H2+27H6という因子・次数・character、det加群との関係を具体的に比較する。本稿の形式はH6も持つので純粋な2-reflective形式とは呼ばない。 |
| S. Tsuyumine, *Rings of automorphic forms which are not Cohen–Macaulay I*, J. Math. Soc. Japan 38 (1986), 147–162, Theorem 2（[DOI](https://doi.org/10.2969/jmsj/03810147)）。 | neat群に関するBB境界の次元条件による非CM性と、一般の保型形式環の非CM現象は既知である。 | 本稿ではtorsionを持つ特定の群、粗BBのCM性、cone頂点の有限長次数付き欠損を扱う。neat levelでの定理を、そのままこの群のBBへ適用しない。 |
| M. Van den Bergh, *Cohen–Macaulayness of modules of covariants*, Invent. Math. 106 (1991), 389–409, Theorem 5.2.1・Lemmas 6.2–6.7（[DOI](https://doi.org/10.1007/BF01243917)、[著者PDF](https://cantate.be/site/stanley.pdf)）。 | 本稿の欠損消滅・有限停止の主要入力。 | `odd:small-deficiency-support` はBWB次数を保持してi≤2へ強化済み。原典の指数と多重次数を照合し、Hilbert相反・23零錐式から核心定理を独立させた。全後続証明の監査完了は意味しない。 |
| M. Van den Bergh, 同1991論文 Theorem1.3(1)、strongly criticalの定義（著者稿pp.2–3）。 | 安定点を持つ還元群表現に対するCM十分条件。E7の重さ(−3,−5,1)ではC_hの指標(0,2h)に適用でき、0≤h≤28の全十分範囲を既知判定から回収する。 | Cの `e7cm:strongly-critical-comparison` に端点(2,0),(2,56)の有理証人と凸性による証明を記載。全29整数hの算術を照合した。鋭さ・範囲外のdepth・欠損は別の本文証明による。 |
| L. Bedratyuk, *Weitzenböck derivations and classical invariant theory: I. Poincaré series*, Serdica Math. J. 36 (2010), 99–120（[出版社PDF](https://www.math.bas.bg/serdica/2010/2010-099-120.pdf)）。§1 pp.100–101、§2 Lemma2.1 p.103・Theorem2.1 p.105。 | Weitzenböck導分の核と二元形式の共変式の同定、SL2文字から最高重さの多重度を求める方法は既知。二つの形式に特化した[arXiv:0904.3344](https://arxiv.org/abs/0904.3344) §2も比較資料。 | 文字公式自体の新規性は主張しない。本稿は次数(5,7)、Jordan blockの大きさ(6,8)と追加トーラス重みに対し、R7上の全H⁰、CM商、H¹消滅、全整数depthを結ぶ。具体的結果の文献上の優先性は未確認。 |
| M. Van den Bergh, *A converse to Stanley's conjecture for SL2*, Proc. Amer. Math. Soc. 121 (1994), 47–51、Theorem1.1・§2（[著者PDF](https://cantate.be/site/convst.pdf)）。 | SL2共変加群のCM判定と逆判定を、不安定集合に支持する局所cohomologyを用いて扱う。 | W=V5⊕V7⊕V1について、純粋SL2の判定はs=9+16+1=26から最高重さ0≤μ≤23をCM範囲とする。μは本稿の追加トーラス指標2hとは別である。基礎環も追加トーラス重み零のR7とは異なるため、そのまま転用しない。一般結果から別証明が得られないという意味ではない。 |
| M. Van den Bergh, *Local Cohomology of Modules of Covariants*, Adv. Math. 144 (1999), 161–220, Theorem2.1・§7.3・Example7.4.2（[DOI](https://doi.org/10.1006/aima.1998.1809)、[著者PDF](https://cantate.be/site/perv.pdf)）。 | Condition(*)の下で局所コホモロジーの構造と指標を扱う。Example7.4.2（著者稿pp.43–44）では純粋SL2に対する(*)の成立範囲を説明する。 | 本件ではCondition(*)の第一条件が不成立。λ=(2,3)、μ=(0,1)は次元13・14の異なる不安定部分空間を与えるが、五次式の根の存在によりG-飽和が一致する。Cの `e7cm:strongly-critical-comparison` に証明を置き、当該公式を直接の証明入力にしない。 |
| E. Looijenga, *Compactifications defined by arrangements II*, Duke Math. J. 119 (2003), 527–588, §§3–7・Corollary10.1（[著者PDF](https://webspace.science.uu.nl/~looij101/ivarrdmj2a.pdf)）。 | 多項式環・抽象的arrangement構成は既知。現行稿は全semitoric模型を正の鏡因子環と同定し、canonical modificationと結び付ける。正規化arrangement模型=W2と両射の一致も証明済み。 | 2003年著者版Cor7.5の一次元条件は使わずsupport次元を直接検証。収縮標的の同定には2008年の二次元条件も確認。1984年のtriangle singularity論文全体の照合は未完。 |
| R. Laza–K. O'Grady, *Birational geometry of the moduli space of quartic K3 surfaces*, Compos. Math. 155 (2019), 1655–1710, DOI 10.1112/S0010437X19007516（[arXiv v1](https://arxiv.org/pdf/1607.01324)）。Propositions 1.6.3・1.5.3、式(1.6.7)・(1.5.10)・(1.5.5)。 | M7とM6のHeegner divisor、M8とM7のHeegner divisorの内部coarse同型は既知。群も本件と一致する。 | 当該命題はBB閉包の正規性やstackの閉埋め込みを述べない。刊行版の書誌は確認、本文・番号はpreprintで確認した。 |
| R. Laza–K. O'Grady, *GIT Versus Baily-Borel Compactification for Quartic K3 Surfaces*, in *Geometry of Moduli*, Abel Symposia 14 (2018), 217–283（[出版者](https://doi.org/10.1007/978-3-319-94881-2_8)）。[arXiv:1612.07432v2](https://arxiv.org/abs/1612.07432v2) §6.3–6.5・Proposition 6.7。 | E13/E14の変形と一回・二回のflip、E8/E7/E6の格子層を関連付ける。本稿の構成と直接比較すべき議論である。 | この箇所は予測・部分的検証の文脈であり、後続の解決と区別する。同じ名前の層であっても、marked/unmarked・算術群・正規化・Hodge重さ・許す極を揃えてから比較する。 |
| K. Ascher–K. DeVleming–Y. Liu, *K-stability and birational models of moduli of quartic K3 surfaces*, Invent. Math. 232 (2023), 471–552（[出版社](https://doi.org/10.1007/s00222-022-01170-5)）。 | quartic HKLを解決。Theorems3.8/5.12/5.16、Lemma5.4が本稿の接表現・局所VGIT比較の一次入力。 | 20次元接表現と明示部分族は計算・証明済み。Theorems1.1(3),1.2(1)を使い最後のchamberの三層の閉包正規化とHodge収縮を同定した。途中のstrict transformと正規化前のscheme構造は未完であり、局所一致を大域一致と扱わない。 |


**関連する分類定理の追加照合。** B. Broer, *Classification of Cohen–Macaulay modules of covariants for systems of binary forms*, Proc. Amer. Math. Soc. **120** (1994), 37–45、[DOI:10.1090/S0002-9939-1994-1189743-X](https://doi.org/10.1090/S0002-9939-1994-1189743-X)。[大学公式出版一覧](https://dms.umontreal.ca/fr/repertoire-departement/professeurs/portrait/broera)で書誌を確認した。[出版社登録の抄録](https://api.crossref.org/works/10.1090/S0002-9939-1994-1189743-X)で、Stanleyの函数等式からのずれを測る公式による分類の別証明が主題であることを確認し、Cの序論でこの範囲を引用した。AMSの本文取得は403で失敗し、定理の正確な仮定・結論は今回未確認である。本文未確認のため証明入力や本研究との同値性判断には用いない。Van den Bergh1994序論の部分的な逆判定への参照[1]はBroerの別論文 *On the generating functions associated to a system of binary forms*, Indag. Math. (N.S.) 1 (1990), 15–25であり、1994年の分類論文への参照ではない。追加トーラス重みを含むR7上のC_hとBroer1994の分類との関係は、本文の取得後に照合する。

**追加トーラスによるVdB1999の適用障害。** 多項式環の座標表現は $W=V_5(-3)\oplus V_7(-5)\oplus V_1(1)$、$X=\operatorname{Spec}\operatorname{Sym}W=W^*$ である。原典の規約では、$X_\lambda$ は座標重みと1PSのpairingが負の双対方向で張られる。$\lambda=(2,3)$ のpairingは $a_i:4i-19$、$b_j:4j-29$、$u,v:1,5$、$\mu=(0,1)$ では $-3,-5,1$ である。両1PSは同じ閉Weyl chamberに属する。このため $X_\lambda=\{a_5=u=v=0\}$ と $X_\mu=\{u=v=0\}$ を得る。$a_5=0$ は五次式が固定点に根を持つ条件であり、複素数上の根の存在から $GX_\lambda=X_\mu=GX_\mu$ となる。完全な短い証明と一般次数5のincidence射はCの `e7cm:strongly-critical-comparison` を参照する。この障害はCondition(*)を仮定する公式の直接適用を妨げるが、1991年の十分条件や他の一般的方法を否定せず、個別成果の新規性認定でもない。

#### 格子・群・HKLの比較辞書

Q6=2U⊕E8(−1)⊕A2(−1)、Q7=2U⊕E8(−1)⊕A1(−1)、Q8=2U⊕E8(−1)。LO2019のQ6側はstable群、Q7/Q8側はfull群を用い、後二者はstable群に等しい。quartic ambientのdecorated Γ19はfull O⁺(Λ19)であり、Q6側と同じ群の規約とはしない。Q6をfull群へ替えるとcoarseは同じだが一般慣性μ2とHodge重さが変わる。

| 格子偏極 | 三角特異点・Dolgachev格子 | LO/ADLの内部period中心（次元） | quartic GIT中心（次元） | aの壁 | K-moduli cの壁 |
| --- | --- | --- | --- | --- | --- |
| U⊕E6(−1) | E14、T334 | Z7=M6（12） | W6（6） | 1/6 | 3/4 |
| U⊕E7(−1) | E13、T245 | Z8=M7（11） | W7（7） | 1/7 | 7/9 |
| U⊕E8(−1) | E12、T237 | Z9=M8（10） | W8（8） | 1/9 | 9/11 |

出典はLO2018 Proposition 6.7、ADL2023 (3.2)、Theorems 1.1–1.2・5.16。換算はa=(1−c)/(2c)、b=9a/2である。壁上・両側の中心は各モデルでのproper transformであり、原始のBB閉包と無条件に同一視しない。LO2018 §6.4の一部にはZの添字のずれがあり、辞書はProposition 6.7とADLに合わせる。

本稿の12次元W14はE14の負重み変形の射影化で、6次元W6ではない。LO2018 Proposition 6.5のweighted blowupはbase changeした一変数退化族の全空間でK3 tailを抽出する操作であり、本稿W14のpとCの変更とは対象が異なる。ADLのKirwan weighted blowupもquartic GITの二重quadric等の点に関するもので、そのまま本稿の二段階変更への同定を与えない。

**原典を転記する際の注意。** LO2019の確認したarXiv:1607.01324v1、式(1.6.7)直後にはunigonal vectorのsquareが−12、divisibilityが3とあるが、q(A_Q6)=−2/3よりv²≡−6 mod18でなければならない。A2(−1)でα²=β²=−2、(α,β)=1とすればv=α−βのnormは−6、divisibilityは3、直交格子はZ(α+β)=A1(−1)。その次の根のdivisibilityは2で直交格子Q8となる。本文にはこの独立計算を置き、誤記を転記しない。掲載版での訂正有無は未確認である。

LO2018 arXiv v2 Example 6.3のE12の重み(3,4,6,…)とJacobian ideal末尾のx⁶も、方程式からの独立計算と異なる。x²+y³+z⁷のJacobian idealは(x,y²,z⁶)、正の係数重みを2で割ると(2,5,6,8,9,11,12,14,15,18,21)。E13のx²+y³+yz⁵では同様に(1,3,4,5,6,7,8,9,10,11,13,15)、E14のx³+y²+z⁸では(1,4,6,7,9,10,12,13,15,16,18,21,24)を得る。各Jacobi代数にはただ一つの係数重み−2があり、それを除く。E13/E12の共通因子2を除く操作はcoarse weighted Projを保つがstackとHodge lineを変える。後二者の半整数規格化をstackに無条件に適用しない。E12の掲載版本文の訂正有無も未確認。

**途中のHKL共通模型とW2・graphとの比較。** 完全な壁の表現・有限群と明示部分族の局所Rees模型は証明済みである。Z7の被約閉包を正規化して最後のHodge収縮を制限した射のStein因子はBB6であり、Bbar→BB6はE8上でP¹ fiberを持つため有限でない。従ってhをそのStein分解の第一射とすることはできない。残るのは、途中のHKL共通模型とW2・graphとの比較、E14置換空間の指定閉包がE13/E12でその形式的部分族を定めること、図式標識と正規化・有限商の順序である。新規性の未確定と、現行稿の独立証明の正否を区別する。

#### 主定理の依存と今回点検した範囲

| 結論 | 直接の入力と順序 | 確認状態・残る範囲 |
| --- | --- | --- |
| H²(R)=C(−3) | `inv:reductive-realization` → `can:principal-locus` → 主G束・二chartのc/(uv) → `can:depth` | 指標と次数、1PS・有限安定化群の寸法評価、台の合成spectral sequenceを点検。高余次元だけでH¹を同一視しているわけではない。Lunaの一般定理そのものは外部入力。 |
| i≥3の中間消滅 | VdB Theorem 5.2.1・Lemmas 6.2–6.7 + BWB次数 + 26半直線・16Weyl型 → `odd:small-deficiency-support` | 非半単純B加群、Q=G、λ=0、係数次数保持を原典と独立照合。i≤2を直接導く。有限表の算術はcheckerでPASS。 |
| canonical dual・Buchsbaum・Veronese | 上の全局所cohomology → 任意13元hsopの双対三角 → `odd:full-local-cohomology` → det被覆・欠損複体 | 核心定理にHilbert相反と23零錐式は不要。後続のBuchsbaum証明全体を今回再検証したという意味ではない。 |
| 有効上界・232最小生成 | 上のKの深さ + 23零錐式・正則列 → `odd:effective-module-bound` → 偶奇の全生成認証 → 関係上界168 | 原稿に証明・証明書あり。今回の算術は上界135/165等を再現したが、大規模な全生成証明書と全後続証明は再実行・再監査していない。 |
| 周期・係数比較 | small cone → Weierstrass回復 → 標識変更群とH2/H6 → 両方向のHartogs → `per:ring-comparison` | AE v4のCorollary4.8/Theorem4.22を照合。判別形式のgluingと正重みHartogsを独立補題化。AからBへの証明依存なし。 |
| 全域hと内在的Proj | 定性的周期比較・incidence正規性 → `curve:global-candidate`・`e8global:qfactorialization` → `e7bd:canonical` → `canonmodel:graph-canonical-proj` | 新しい一般命題と適用条件を点検。Kの全jでの正値29,29/3,29/2から相対ample性を使う。incidenceのp=0成分の除去、Yu–Zhengの有限延長、全非最小E8上のbasepoint-freenessと有限商を重点点検。全局所恒等式の完全再展開やE7非Q-factorial性の全証明の再監査は未実施。 |
| Hodge cohomology・Serre pairing | graded Čech + 既存cohomology → punctured coneのCM性 → ω_𝒜=𝒜(12)の降下 → tame stackのSerre双対性 | `can:hodge-deficiency`、`can:hodge-serre-duality`を独立点検。粗空間で可逆とは限らない次数付き層、stack上では可逆なHodge twistを区別。 |

**短い追加命題の位置付け。** W2の全反射的標準環による表示と一意性は `canonmodel:graph-canonical-proj`、全mの押出し・乗法・有限生成の証明は一般命題 `canonmodel:small-divisorial-proj` に置く。任意の十分可除なVeroneseだけでなく、全次数の環の有限生成を証明している。一般原理を新定理として主張せず、W2のcanonical singularityは未確認とする。Stacks Projectの [0EBJ](https://stacks.math.columbia.edu/tag/0EBJ)、[0B5T](https://stacks.math.columbia.edu/tag/0B5T)、[01Q1](https://stacks.math.columbia.edu/tag/01Q1)、[0B5J](https://stacks.math.columbia.edu/tag/0B5J)を確認した。

Hodge stackの中間cohomologyはP(R)でH¹(O(3))、P(𝒜)でH¹(O(3))とH¹¹(O(9))の一次元だけで、後二者は標準次数12のSerre pairingで双対になる。代表c/(uv)をProj上の座標式とは呼ばず、主束上のČech類として指定する。用いる一般定理はD. Levchenko, *Serre duality for tame Deligne–Mumford stacks*, Res. Math. Sci. 9 (2022), article 67, Proposition 3（[DOI](https://doi.org/10.1007/s40687-022-00367-7)）。

鏡比1:27・1:57と標準類13・28の関係は `canonmodel:mirror-canonical-ratios` に置く。Gritsenko–Hulek, *Uniruledness of orthogonal modular varieties*, J. Algebraic Geom. 23 (2014), 711–725, DOI 10.1090/S1056-3911-2014-00632-9、[著者arXiv版p.4式(2)](https://arxiv.org/pdf/1202.3361)を内部へ制限したK=nλ−B/2と、局所的にQ-Cartierなλの類が零となることを使う。一般一次元cuspの局所因子類群での等式であり、大域的線形同値ではない。

今回の数学的点検、有限整数計算、組版、GitHub保存、公表承認を別々に記録する。新規性の確定、形式証明器による検証、人間の最終確認は完了していない。

## 2. 有限表示の計算戦略

本文の `a_i,b_j,c` に対し、`b_8=c²` とする。係数環は

\[
R_k=\ker(D:B_{k,0}\to B_{k,1}),\quad
D a_i=(i+1)a_{i+1},\quad D b_j=(j+1)b_{j+1},\quad D b_7=8c^2.
\]

コードでは本文の二番目の重みを2倍して整数のsl2重みと照合する。
各重さで核の基底を取り、既得生成元の全単項式積が張る部分を除く。
この方法は指定した有限重さまで完全であり、ランダム特殊化や浮動小数近似を使わない。
重さ58までのRの非分解元は232個、最小関係は11973個である。重さ28の初期関係は

\[
F_{13}F_{15}=F_{14}^{(2)}F_{14}^{(3)}
\]

であり、両辺が `c²a5HJ` に等しい。低次9元の完全な式は `inv:first-even`--`inv:first-odd` にある。
各次数の関係空間次元と最小関係数は区別する。現行コードは全関係空間I_kを求めた後、Σ X_i I_(k−deg X_i)の階数を有理数上で計算してI/(P_+I)の基底も出力する。重さ40では全関係空間189次元に対し最小関係数171である。

明示的な生成族を構成する別の方法として、二元五次式と八次式の共変式の既知生成系から、Gordanの整数半群の非分解解の因子数を27以下と評価した。出力order≤25、対角重み−729≤ell≤11なので、零和単項式の因子数は740以下、保型重さは27750以下となる。
`inv:effective-bound` は最高重み射影、因子数27以下のtransvectant、因子数740以下の零和積によって全係数を指定した有限族を与える。外部表の係数規格化には依存しない。巨大な族の全展開は未実行で、二重次数を保つHilbert basisと共変式の既知関係を候補の構成に利用できる。
この冗長な族をそのまま変数に取る場合、Dubé1990 Corollary8.3を15係数変数とm生成元変数のグラフイデアルへ適用すると、全関係にも重さ27750D_m、D_m=2(42790500)^(2^(m+14))という上界を得る（`inv:relations-effective-bound`）。構造からの停止保証は136/272であり、確定した232元による表示では最大重さ51・全関係上界168となる。関係の上界は具体的な全関係の算出とは区別する。
Sakai2026の二元四次式・六次式の194生成元は別の環であり転用できないが、Roberts同型と探索方法は参考になる。
単に重さを増やして新生成元がしばらく出ないことは停止証明にならない。
全Hilbert級数は `inv:hilbert-rational` の三項有理式で決定済みである。指定した232変数の表示写像S→Rは全射と分かったので、源で消える候補関係I′⊂I=ker(S→R)についてS/I′のHilbert級数が全Rと一致すればI′=Iである。さらにIは168以下で生成されるため、全k≤168でI′_k=I_kと示せば十分である。候補関係の消失だけでは全核性は従わない。

Rは次元13で、Hilbert有理式の無限遠の多項式部分が正の `t³` である。奇数次元のCM環が斉次パラメータ多項式環上で有限自由なら、無限遠の最高係数は負になるため、RはCMではない。偶数部分は正則多項式環のSL2×Gm不変式環としてCMである。この部分の標準加群のHilbert級数は `−H_even(t⁻¹)`、初項は `t^156+t^158+2t^160+3t^162` なので、a不変量は−156であり、偶数部分はGorensteinではない。標準加群の同定と境界加群の計算から、typeの下界は321となる。全環にHironaka自由分解を仮定する計算方針を採らない。

GHS2007の体積公式を係数環と独立に適用すると、Γの体積は `691/10329880264704000` で、次元漸近の `k^12/12!` の係数は `691/5164940132352000` となる。Hilbert有理式から求める係数と厳密に一致するが、低次元・関係式・周期同定をこれだけで決定できるわけではない。

### 行列式表示の評価と検算

正本は `inv:source-border-determinants` と `odd:source-module-determinants`。実装は `scripts/source_determinants.py`。二重次数を `(d,s)` とし、`s=2 sum_j exp(b_j)+exp(c)`、保型重さは `4d+3s`。`--catalog` は全行列式の添字数を返し、`--block` は指定成分で非零列を原始整数係数へ展開できる。

選択成分で可換な表示単項式の元の源係数行列を P、各語の順列数の対角行列を W とする。本文の G は PWPᵀ、V の係数行列は PW。行列式を det(H) で割った差は、掛けた語の係数列を W⁻¹ 内積で ker(P) へ直交射影したものになる。実際、核への射影の補空間は im(WPᵀ) で、本文の切断の像と一致する。実装は元の整数係数で PZ=0 と核の次元を確かめてから、この小さい語空間で射影する。源基底150個以下では元の導分行列を組み直し、二つの射影の一致も有理数で検査する。下の次数の核の変数倍を合わせて得る階数を、元の源係数行列の核の次元と照合する。

重さ1〜40の全成分の核次元の和は675。重さ62の (14,2) では129語・像86・核43、重さ63の (15,1) では24語・像16・核8となった。重さ168の (42,0) は164語が独立で核は零。選択計算の範囲と全次数の証明を区別する。全域の最小関係表とdet被覆の最小表示・絶対規格化は残る。

### 全生成の有限認証と全関係構成の規模

重さ58以下の232非分解元の生成環B58は全Rに等しい。C*の50指定元は重さ48以下なのでB58に属し、元23零錐式も含まれる。二chartと有限性に基づく固定colonの同値判定から、(nB58:q5)=nB58とB58/q5B58の被約性も従う。より小さいC*や有限基礎環からの反復を全実行したこととは区別する。

中間環のcolon不足を重さ59以上で源から探索する方法では、nfとq5fの分子に重さ83と72以上の積空間が現れる。C*の24以下の検算が約4秒だったことから、高次数の検査も軽いとは推論しない。既知関係による積空間の圧縮、二重次数、23零錐式上の有限加群が必要になる。B58については全生成が確定しており、この探索を完成判定として追加実行する必要はない。

全Hilbert有理式から、次の同次元を得る。136以下については独立なsl2指標展開とも一致した。

| 重さk | dim R_k（偶数kではdim A_k） |
| --- | ---: |
| 58 | 2369 |
| 100 | 108393 |
| 136 | 1273059 |
| 272 | 677051227 |

偶数重さ0〜136の次元和は10160790である。これらは全環のベクトル空間次元で、最小生成元数や最小関係数ではない。再現は scripts/verify_hilbert_rational.py の rational_coefficients(272) と scripts/verify_hilbert.py の hilbert_coefficients(136) を使う。生成136・関係272は有限停止の保証として有用だが、全同次基底を逐一保存する実装方針にはしない。

全核の証明には、候補関係式が源で消えることだけでは不十分である。指定232元によるS→Rの全射性は確定しているので、候補関係イデアルI⊂ker(S→R)についてS/Iの全Hilbert級数がRと一致すれば、各有限次元成分の全射性からI=ker(S→R)が従う。この全級数の一致、または完全な加群関係と積表の組立を完成証明書にする。B58の偶数部分には奇数生成元同士の積も必要であり、Rの偶数非分解元だけから作る環とは区別する。

### 七式・十一式商による有限判定の実装

証明の正本は `papers/sections/two_charts.tex` の `inv:coefficient-total-module-bound`, `inv:compressed-even-generation` と `papers/sections/quotients.tex`。`E58=C[⊕_{k≤58}A_k]` は既知153個のA候補の環で、Rの232元のうち偶数のもの129個だけの生成環とは区別する。残る103個は奇数候補である。

七式Q2,J10,Q3,G12,J14,J16,T22は二重次数(2,0),(1,1),(3,0),(0,2),(2,1),(1,2),(1,3)を持つ。既存八正則元を並べ替えてT22を七番目に取れる。残る16変数の最小10・9総次数和は43・38なので、AとLの加群生成/一次関係の総次数上界は29/34となる。

| 判定・構築の範囲 | 格子点または最大ブロック | 商の次元和 |
| --- | ---: | ---: |
| 七式商、4d+6e≤136かつd+e≤29 | 395点、最大2094（d=2,e=21） | 87128 |
| 十一式商、k≤136 | 最大680（k=136） | 16958 |
| 七式商をk≤136で全て構築する場合 | 420点、同じ重さの合計は最大6633 | 89765 |
| 四式商の実基底、k≤96 | 定数以外216ブロック | 51895 |
| 七式商の実基底、k≤96 | 定数以外216ブロック | 15507 |
| 十一式商の実基底、k≤96 | 各重さで四つの乗法階数を確認 | 6107 |

上三行は理論的な全判定領域で、下三行は実際に基底を構成した範囲である。四式商から残り三式の積空間36388次元を除き、各ブロックで理想・商の双方の有限体階数が理論値へ到達した。

源B0の商とD核の交換は、A/Iの正深さと、Cartan重み h=2ell+3d+4e の非負側でDが全射であることにより、本件では正当化できる（`can:source-quotient-exact`）。単射はReynolds射影、w≠0の二つのSL2 section、頂点局所コホモロジーの消失を用い、被約化せずイデアル所属を扱う。商の核から実不変式への明示右逆は `eq:source-raising-right-inverse`。

実装は四式Q2,J10,Q3,G12のQQ grevlex Gröbner基底11本・60項・最大総次数6を用いる。全55 S対と、各基底の四式への所属をQQで検証した。分母LCM630を割らない32003で正規形を還元し、候補列の非零小行列式を確認するので、成功はQQでの独立性の証明になる。153候補をcの源で掛けてからc²=b8へ変換する別経路、15指数tupleによる正規形、NumPy消去で、保存51894語と全216ブロックの小行列式を独立に検証した。候補の最大重さは54で、96以下には新たな偶数生成元を要しない。

`compute_seven_quotient.py` は各二重次数で四式商の保存済みpivot行だけへ射影してから消去する。全四式基底の再生でその小行列式が非零と分かるので、射影は不変式空間上で単射である。積の源正規形は保持し、射影座標だけを直接掛ける操作はしない。88以下の全基底語・理想積は全源座標での計算と一致した。

`compute_eleven_quotient.py` は四式商の消去行に七式商の座標を添え、L18,L30,M36,F48の積をその座標へ写す。 消去前に、保存済みの理想基底と商代表を合わせた小行列式の行だけへ射影する。全選択列の再検算によりこの射影はA4の当該成分上で忠実であり、全pivotを残すので以前と同じpivot列を再現する。問い合わせの積にも同じ射影を使う。四式の二重次数支持は (0,3)/(3,1)、(0,5)/(6,1)、(0,6)/(9,0)、(0,8)/(6,4)/(9,2)。各和の相対的な係数は論文の固定規格化を保つ。同じkの隣接二重次数の刻みは(3,−2)で、結合は高々三ステップである。全段階の階数が正則列のHilbert理論値に一致し、選択した十一式商の基底も実際の候補単項式で表す。72までの全乗法列・基底語・pivotはPythonとC++、さらに全源座標と小行列式への射影でも一致した。十一式経路ではk≤136の七式商を全て作り、t≤29で切った領域だけからは構成しない。

七式を固定したまま二重斉次な八番目の正則元を追加することはできない（`inv:bigraded-seven-extension-obstruction`）。f=0の純八次成分と、f=αx⁵+βx+γ,g=b3x³+b2x²+b1x+b0の六次元成分が、それぞれd>0とd=0,e>0の全形式を消す。従って係数二重次数を混ぜるL18などを使う。別の七元列まで排除した主張ではない。

全七式の源Gröbner基底を一度に作る方法は四式より重く、現行実装では四式正規形と不変式内の積空間に分ける。四式商の重さ136だけでも49030次元、最大二重次数ブロック11279となり、この段階を全て展開してから商を取る方法の規模が残る課題である。七式商なら同じ重さで6633次元に縮むため、商の還元をより早い段階で保持する価値がある。源の七式商には冪零構造があり得るため、被約な成分の点での評価だけを忠実な座標と仮定しない。

再現可能な正規形・階数の主要実装は一つに保ち、`compute_even_quotient.py --resume` で既得証明書の全語を再計算してから延長する。C++17の任意選択の計算部分は `source_quotient_kernel.py/.cpp` に置き、`build/native` にだけバイナリを生成する。Python実装を正本の参照実装として保持し、入力・出力の語とpivotを比較する。現行の入力・基底語・pivotの証明書は `certificates/` の圧縮ファイルで保持し、実行用バイナリやその他の大量出力はGitに含めない。候補列のordered-wordによる絞り込みは成功時の証明に影響しないが、不足時は全候補積を調べたとは限らない。有限体での不足は標数零の不足とせず、別素数と全候補積で調べる。

`compute_odd_seven_quotient.py` は、奇数四式商の実基底から三式の積を除き、59以上の実際の七式商を構成する。係数の重さは最小37>27であり、低次数の源像と商の差を使用しない。59〜87では94ブロック、四式商24043次元、理想16104次元、七式商7939次元を得た。`verify_odd_seven_quotient.py` は元のc多項式・独立な文字DPとKoszul次元・Python正規形・NumPy消去によって全94個の拡大小行列式を検査し、全て非零だった。N4内の実際のイデアル商として計算するため、この証明自体はN7と源のD核の同型を追加の仮定としない。

`compute_odd_eleven_quotient.py` は59〜87の15重さで、七式商7939次元から追加理想4506次元を除き、十一式商3433次元を構成した。`verify_odd_eleven_quotient.py` は原c多項式から153偶数候補・103奇数候補を再構成し、全積を別のtuple正規形で計算する。各N4の理想列と商列からNumPy整数消去でN7座標を解き直し、94個のN4 minorと15個のN7 minorが非零であること、全60段階が独立の文字計数・Koszul補正による次元と一致することを827.158秒で確認した。四つの源式の相対係数もQQで照合済みである。67以下では全897乗法列を50.256秒で独立照合し、コードの読み取り監査もPASS。源式・QQ Gröbner基底生成は共有するが、全積・座標変換・消去はproducerと別実装である。残る89〜135の24重さは理論次元12083。

### 有限QQモデルによる七式商の直接生成と認証

源での正則性の障害は下記 `inv:regular-nullcone-eight` の記述と同じである。七式に a5=a4=b8=b7=b6=0 を代入すると全て零になり、10次元平面が入るので源イデアルの高さは5以下。独立な全微分式でも確認済みである。不変式環Aの正則性を、源B0の完全交叉性・平坦性へ移すことはできない。

一方、七式商A7は三つの源局所化へ単射に写る。源商でJ=(a5,b7,b8)と置くと、Q2とG12の式から a4²=(5/2)a3a5、b6²=(35b5b7−56b4b8)/15 なので a4,b6∈√J。K=(a4,a5,b6,b7,b8)とすればK³⊂Jである。正重さ・ell=0の単項式はKのどれかを含むため、A+の像が生成するイデアルの三乗はJに入る。三局所化で消える元はJの冪で、従ってA+の冪でも零となる。A7は6次元CMでH0=0だから、既存の忠実な源商比較と合わせて A7→(B0/I0)[a5^-1]×(B0/I0)[b7^-1]×(B0/I0)[b8^-1] は単射となる。

有限QQ代数への評価による判定は主稿 `inv:finite-fiber-certification`、候補積からの直接生成は `inv:finite-fiber-generation`, `odd:finite-fiber-generation`。各有限表現で源七式が零となり、実際の候補語の像の階数がh7(d,e)へ到達すれば、その成分のQQ基底を得る。切片族が源商全体を忠実に表すという仮定は不要である。被約化した点だけの評価には置き換えない。

再生成する三chartは次のとおり。a5=1,a4=0ではa3=a2=b5=0,b4=−(2/3)a1b8を消去し、a0,a1,b0,b1,b2,b3を特殊化する。b8=1,b7=0ではb0,b1,b2,b3,b5,b6を特殊化し、b4=−(15/56)b6²と三つの線形式でfの三係数を消去する。b7=1,b6=0ではa0,b0,…,b4を特殊化する。

| chart | 代表的な特殊化（指定順） | QQ代数の次元 | 認証法 |
| --- | --- | ---: | --- |
| a5 | (1,1,1,2,3,4) | 12 | モニック基底の全S対・源七式の消滅 |
| b8 | (1,2,3,4,1,1) | 12 | 同上 |
| b7 | (1,1,2,3,4,5) | 78 | QQ乗法行列の21可換子・78単項式の循環基底・七式の単位上消滅 |

`source_fiber_algebras.py` は全てを源の七式から再生成する。78次元のb7モデルでは大きなS対の計算を仮定せず、可換な有理行列と循環ベクトルから実際のQQ表現を認証する。全行列分母はp=32003で可逆で、QQ行列の還元と別の多項式還元による有限体行列も一致する。七式はb0を含まないため、同じ認証済みb7代数をb0の複数値で再利用できる。偶数の最終族はa5の64モデル・b8の144モデル・b7の12代数×6点、計280モデル・220 QQ代数・8112座標である。奇数はa5の64モデル・b8の128モデル・同じb7の72モデル、計264モデル・204 QQ代数・7920座標である。a5,b8の各モデルは12次元、b7の各モデルは78次元。再生成時は基本b8数64を維持してextra_b8を偶数80・奇数64とする。単にb8数を144/128へ変更するとRNG消費が変わり、b7のパラメータまで別の族になる。

`compute_fiber_quotient.py` は既知の七式商基底語を有限QQモデルで再評価する比較経路である。96以下の216成分・定数込み15507次元の認証と、207個の非空minorのFLINT再計算、9個の零次元成分の確認を行った。再現には同梱の `even-seven.json` を使えるため、専用の旧評価証明書は必須依存にしない。現行の直接生成証明書は候補語・選択行・特殊化パラメータを持ち、元c候補からの独立checkerで認証する。QQモデルの有理認証、既知語の再評価、候補積からの直接生成を区別する。

b0方向の評価点数には厳密な上界がある。源の二重次数(d,e)、ell=−ε（偶数ε=0、奇数ではcを除いてε=1）の単項式でb0指数をrとすると、ell(a_i)≤1、ell(b_j)≤2 (j>0)、ell(b0)=−6より −ε≤d+2e−8r。従ってr≤floor((d+2e+ε)/8)≤floor(k/24)。七式と他の係数の特殊化はb0に依存しないので、固定した有限代数Vでの各評価列はこの次数以下のV値多項式になる。Vandermonde補間により、mod32003で相異なる6点は全136/135のb0方向を回収する。例えば(4,18)や偶数136の(4,20)で観察された不足は、同じb7代数へb0点を加えても改善しない。他の係数を変えたモデルの追加は別であり、この補間は全方向の忠実性を意味しない。

任意依存はpython-flint 0.9.0で、導入は `python -m pip install python-flint==0.9.0`。SymPyだけの参照分岐もあり、小さいQQ行列表現で動作を確認したが、78次元全体を非FLINTで通した時間は未測定。大きな有理行列は再生成・認証できるので重複保存しない。

小さくするためb7上でa5^r=b8^r=0を加える方法には障害がある。r=3,4の追加商は12,15次元になるが、他の小さい切片と合わせても(d,e)=(4,3)、重さ34で11/12に留まった。full b7ではa5^78・b8^78の単位上の像がmod32003で非零なので、これらの変数は全代数上では冪零でない。追加商は支持成分も落とし得るため、「冪零次数だけの切断」とは呼ばない。高い次数ではb0以外の自由係数方向の情報も必要である。階数不足は生成元の不足の証明にはしない。

`compute_even_fiber_generation.py` と `compute_odd_fiber_generation.py` は、下次数の認証済み語と153偶数候補の積から次の基底を選び、奇数では103奇数候補も種にする。偶数は394非定数成分87127次元と定数、すなわち全395成分87128次元を認証した。奇数は高297成分80282次元と低評価像1211次元、全372行81493語を保持する。係数総次数29・28による切断とE23加群生成上界、七式による重さの帰納から、A=E58、M=T58、B58=Rが全次数で従う。七パラメータの所属はQQ恒等式または既知58以下の生成性で保証する。低像1211をN7≤58の1232次元の全基底とはしない。

`verify_fiber_generation.py` は元c多項式から候補を独立再構成し、保存QQモデルを再認証して保存語を直接評価し直す。producerの再帰画像や消去を使わず、NumPy整数消去で全保存pivotの小行列式を検査する。偶数の全395成分・87128次元は339.101秒、奇数の全372行・81493語は337.709秒でPASSし、全モデルhash、独立character次元、全minorが一致した。偶数の七パラメータのQQ所属恒等式も確認した。両証明書のglobal generation criterionはtrueであり、全次数への帰結は主稿の有限判定定理と既知58以下のQQ計算を用いる。低奇数は像の独立性を検査し、その像が実際の低N7全体であるとは仮定しない。任意の `--model-workers` はQQ再構築だけを並列化し、保存順序とhash検査を保つ。任意の `--basis-proposals` は旧語を現在の下位基底から再評価し、新minorが非零の場合だけ高次数基底に採用する。低奇数では旧像のspanningを仮定せず、全種と残る積を調べる。提案ファイルは独立検算の入力ではない。任意の `--exact-blas` は範囲と内積上界を確認したbinary64高速化であり、最終checkerの整数経路とは分ける。再現コマンドはREADMEにまとめた。

有限モデルの情報損失の具体例として、a5/b8各64・b7の12代数×6点の200モデルは、偶数124の(4,18)で1122/1124、奇数127の同じ二重次数で1205/1213に留まった。b8を128個にした264モデルでも、偶数136の(4,20)では全85984候補を尽くして1588/1590であった。最終の280モデルでは、この成分が1590/1590となり、新しい最初の二つのb8モデルの座標7931・7943が二本のpivotを補った。保存されたb8代数のf次数Hilbert関数は(1,3,4,3,1)で、d=4では各モデルが高々一次元、d≥5では零となる。この例はb8モデルの追加で回復できる方向を具体化する。確定したのは旧mod32003像の情報不足であり、旧QQ評価族自体の階数不足か、この素数での追加の低下かは区別しない。候補の標数零での非生成性を示すものでもない。

有限長部分については、低評価像1232−1211=21とlength H0(N7)=21が一致するだけで、評価核がH0と等しいとは結論しない。源イデアルK=(a5,a4,b8,b7,b6)の零点集合と、23零錐式の源での零点集合は異なる。例えばa5=b8=1、他係数0、すなわちf=x^5,g=x^8では全正次数のell=0源不変式が消えるがKは単位イデアルとなる。従ってa5・b8・b7のchartを選ぶことだけで23式の像が単位イデアルになるとはいえない。実際の有限モデルで正次数不変式の可逆性などを別に証明すればH0の消滅を示せるが、その追加検査は未実行である。七式の源比較核T7=H0も主張しない。

### 偶数環と一つの通常のcolonからの再構成

証明は主稿 `can:odd-colon-reconstruction`–`can:quadratic-order-conductor` に統合した。`q=q5, δ=q², V=V14, n=n24, P=p14` とすると

\[
J=\sqrt{\delta A}=qM=(\delta A:V)=(qPA:n),\qquad
R=A\oplus q^{-1}J.
\]

A=P0/K_Aの全表示が得られた後、Jの逆像は `(K_A+(δ)):V` という通常のcolonで計算できる。全J加群関係と積 `j_i j_j/δ` を取れば、奇数変数について一次以下へ還元してRの全表示を得る。Aの低重さの候補関係だけを入力として全核性を結論してはならない。

補助イデアルは `IH=(VA:n)=H(ker D)_(ell=1)`、`Ic=(δA:V²)`。Mの通常の平方と反射的平方は異なり、W22∈Icだが(M·M)22=0。同様にδW22は(J²)**に属してJ²に属さない。この違いを乗法の実装で保つ。

導手c=IH⊕qAに対して `End_(A[q])(c)=R`。IHとM*=IH(13)は最大CM、M自体の深さは2である。L=(ker D)_(ell=1)のE23加群生成/一次関係は重さ138/168、総次数29/34。IHでは148/178、総次数31/36。A加群の全関係上界はLが274、IHが284である。MやJの短い上界は、次節の局所コホモロジー・canonical dualを用いる独立の論証による。

### 奇数加群の欠損と全Rの有限停止

正本は `odd:small-deficiency-support`, `odd:full-local-cohomology`, `odd:effective-module-bound`。M0=(ker D)_(ell=−1)、M=cM0=M0(−3)、K=Hom_A(M,ωA)とする。頂点を台とする局所コホモロジーは

\[
H^i(M)=H^i(R)=
\begin{cases}\mathbb C(-3)&i=2,\\0&0\le i<13,\ i\ne2\end{cases}
\]

であり、K=(ker D)_(ell=27)(−75)は深さ12、H¹²(K)=C(3)、それより低い局所コホモロジーは零である。ωR=ωA⊕Kも深さ12となる。RとMをCMとはしていない。

Van den Berghの著者公開稿Theorem 5.2.1(16)、Lemmas 6.2–6.7を用い、i=ε+ε′+δ′−2dim(G/Q)−pを追う。BWBのε′を保持すると、χ′=det⁻¹のときi≤dλ、根を足し引きしたχ′のときi≤dλ−1となる。非半単純B加群は一次元商のfiltrationと同じε′の長完全列で扱う。係数トーラスHに対してT×HとU⊂Y(T)R×{0}を使えば二重次数が保たれる。λ=0ではs=1,d0=17,ε=16からi≥13であり、中間次数へは寄与しない。原典の構成から本件へ導いた帰結であり、Corollary 6.8だけの引用で済ませていない。

17変数の重みから26半直線と26開扇形を調べると30のIλ型、Weyl対称を除いて16型となる。零重みを含む境界も区別する。残る五単項式のうち1/(uv)は中央指標・dλ=2、他の四個はshifted指標・dλ=3なので、BWBの補正を合わせて全てi≤2となる。M0の保型重さは0または−2、係数総次数は0。既知のH²と正規性から全中間群が決まり、Hilbert相反式は独立な整合性の確認となる。16型・五候補・BWB四場合とQ=Gの算術は2026-11-29にPASS。外部spectral sequenceと双対性をコードで機械証明したものではない。

任意の13元hsopの多項式環P0上で双対複体はExt⁰=KとExt¹¹=C(3)だけを持ち、二重双対の区別三角からdepth K=12を得る。ここまでは具体的な23零錐式を必要としない。有効上界の段階で23変数Pへ移るとExt¹⁰=KとExt²¹=C(3)だけとなり、八正則元でのKのbase changeとhyper-Torの次数下限を用いる。保型重さの保証は次の通りである。

| 加群 | E23上の生成 | 最初のP線形関係 | 全A線形関係 |
| --- | ---: | ---: | ---: |
| M | 135 | 165 | 271 |
| J=q5M | 148 | 178 | 284 |

係数総次数では七つの二重斉次正則元をK0=Hom_A(M0,ωA)に使い、残る変数の最小10・9次数和43・38を用いる。M0の生成・最初のP関係は28・33、Jでは31・36である。保型重さの条件と同時に満たす生成系・関係系を選べる。Mの深さは2なので、七つの正則因子だけをHilbert級数へ掛けることはできない。必要なKoszul補正と源の核との比較は次項で決定した。

Pの変数重さをw1,…,w23（総和518）とすると、最小分解の尾部は11≤i≤21で

\[
F_i=\bigoplus_{|I|=21-i}P\left(-\left(521-\sum_{j\in I}w_j\right)\right)
\]

というKoszul尾部である。特にF21=P(−521)、rank F11=binom(23,10)=1144066。これは23零錐式を作用させた加群の分解で、既知232元を変数とする環のsyzygyとは異なる。全尾部の展開を有限表示の完成条件にはしない。

Aの生成136・全関係272、Mの全A関係271、奇数生成元二個の積の重さ270以下を合わせると、全Rの代数生成136・全関係272という構造上の停止保証を得る。七式商の全136/135の直接生成と独立整数検算が完了したため、実際の最小生成族については以下の小さい重さを使える。全関係・syzygyの明示計算は58以下であり、別経路の十一式商全域を構成したことでもない。

指定した最小生成族への上界の移し替えは `odd:polynomial-presentation-change`, `odd:minimal-generators-and-relation-bounds` に証明した。P23上のt0/t1はAで66/166、Mで117/165、Rで117/166。214個のA加群元と103個の奇数生成元の積がMをP23上で生成するため、Mのt0は66+51=117以下になる。Aのt0=66は214個の最小加群生成族の全域認証による。重さb以下の変数Zを加えた二重Koszul複体からt1^(P[Z])(L)≤max(t1^P(L),t0^P(L)+b)を得る。23式を候補の多項式F_i(Z)で表し、Y_i−F_i(Z)を消去するとS=C[Z]上にも上界が移る。P23から係数環への作用の単射性は不要である。確定したB58=R、E58=Aと重さ58以下の非分解商の計算により、R・A・Mの最小数232・153・103、最大重さ51・54・51が全次数で確定する。全関係の上界はR168・A166・M171・J184であり、Mの場合はS_A上の関係からA上の関係への全射を使う。これらの上界と、実際の全関係式の構成は区別する。

### 確定した生成族による全関係の組立

主稿 `odd:parity-presentation-assembly` に従う。Aの153元は、Rの129個の偶数元と、相異なる24個の奇数対の積からなる。Aの全関係を重さ166以下、Mの103元による全A関係を171以下で構成し、平方を含む5356個の積u_i u_j（i≤j）をAの多項式で表示する。各u_iの重さは51以下なので、積の重さは102以下で足りる。これらはA⊕Mの256変数表示を与える。24個の偶数変数を対応する奇数積で消去すれば、232変数の全表示になる。

この構成経路の初期関係上界171と、表示変更から得た上界168は区別する。完全な斉次関係族が得られた後には、重さ169〜171の関係を省いてよい。実際、イデアルの168以下の部分はその斉次生成族の168以下の部分だけから生成され、全イデアルがその重さ以下で生成されるためである。全5356個の具体的な積表示は完成した。混合係数を含むAとMの全関係は行列式で指定した。全項展開と最小化は残る。

計算量の障害は、232変数の単項式数が重さ58で11264、136で2472302470、168だけで215958656370に達することにある。重さによる整数DPを別々に照合した値で、168以下の累積数とは区別する。係数二重次数、七式商の実基底、23式上の加群構造と既知58以下の関係を使って必要な積・核を圧縮する。有限体で得た関係の係数はQQへ復元して源恒等式を検査し、商の関係はパラメータ倍の項まで持ち上げる。全単項式を一律に列挙する計算を完成条件にはしない。

232変数S上の最小自由分解は `odd:minimal-algebra-syzygy-tail` により射影次元230である。変数重さの和は6629で、0≤j≤10の尾部は

\[
F_{230-j}=\bigoplus_{|I|=j}S\left(-\left(6632-\sum_{i\in I}w_i\right)\right).
\]

特にF230=S(−6632)、rank F220=binom(232,10)=102259765646444560である。これは上のP23上の長さ21・最終項P(−521)とは別の分解であり、両者のシフトやsyzygy数を混ぜない。決定したのは尾部の次数と重複度で、全微分行列や全syzygyを展開したものではない。

### 奇数積の実係数と商からの関係持上げ

主稿 `odd:pure-octic-products-certified` に、純八次部分の奇数15元から作る平方込み120積の全表示を与えた。Aの153元のうち純八次の21元を使い、全11重さ42〜102で3527項の有理係数を持つ。最重のF51_1²は22項で、式 `eq:odd-weight102-square` に係数を明記した。生成元名は源多項式まで固定し、定数倍の自由を残さない。

`compute_pure_octic_products.py` は忠実なb7=0,c=1の係数行列を使う。mod32003は独立な列・行の選択だけに使い、Dixon法でQQの解を求め、分母を払った全源多項式恒等式をFLINTで確認する。最大重さ102では953単項式・425次元。120式の生成と元9変数の検査は2.173秒。独立な `verify_odd_products.py` は元15変数の入力からD不変性・次数・153元の順序と全120対を再構成し、chartや商、producerの階数を使わず整数恒等式を0.205秒で全検算した。純八次120積は全5356積表にも含まれる。A/Mの全関係の完成とは区別する。

保存積表は全103奇数元の5356対・101二重次数ブロック・1341512項を持つ。一式最大1748項、最大重さ102。現行入力のSHA256と名前付きdigestに一致する全係数表を回収し、保存証明書の `verify_odd_products.py` による検算では全5356対の期待集合、D・次数、元15変数ZZ恒等式を107.593秒で独立再検算した。生成処理と、保存済みの全係数に対する独立検算を区別する。再生成は [再現案内](../scripts/README.md) の `--max-weight 102` のコマンドで行え、旧ファイルを必須入力としない。

式eq:parity-source-HのHと固定入力の係数を直接比較し、F13_1=cH=q5/560を確認した。64以下の積表はF13_1と全103奇数元との積を含むので、J=q5M=√(q5²A)=(q5²A:V14)の全103最小生成多項式がA153変数で得られる。合計2838項、最大重さ64で、全行は元15変数の独立整数恒等式検査に含まれる。Aの全関係とMの全加群関係は行列式で指定済みだが、疎な全係数表は未展開である。主稿 `odd:J-generator-polynomials`。

七式は元23式のうちQ2,M1,Q3,K_2_0,M2,FG2,FGHの非零定数倍である。`seven_source_equations()` の原始式に対する `nullcone_equations()` の倍率は順に1/5,36,1/25,1/56,10080,5760,40320。QQの忠実T-chartで係数同一性を確認した。従って、残る16式によるA7の商は元23式上の加群非分解商A/P23_+Aである。mod pの余次元はQQ商次元の上界であって、正の余次元をそのまま新しい最小生成元数とはしない。0なら当該次数の新元不要を保証する。

主稿 `odd:parameter-relation-lifting` は、全P23加群生成系Hを前提に、A側では関係加群K_A/(Y1,…,Y7)K_AがA7の表示の核に一致することを証明する。M側にはH1(f;M)=C(-3)⊗Λ³V7が単射で入り、35次元・重さ33〜55の補正が必要である。これはH0(N7)の21次元とは異なり、35個の新たな最小関係があるという主張でもない。商の関係を実関係へ直すには、QQでパラメータ倍の補正を構成し源恒等式を検査する。既知58以下のR関係を利用する際にも、選択したP23自由表示への係数変換と35次元の像のspanningを別に確認する。

元23式上の全136/t29の395成分・87128次元を計算し、非定数の理想独立列86914＋残余213語、単位と全385非空minorを認証した。商のQQ次元は214、非零二重次数は38、最小加群生成元の最大重さは66、係数総次数は11である。58を越える商は純八次60の3次元・66の1次元だけであり、他は全て零。前者のQQ係数座標42・基底29・全32積のrank26、後者は55・38・全48積のrank37を別計算した。全理想積を消す有理汎関数3本・1本と、追加代表上の非零応答も保持する。代表は60でF18_1²F24_1、F18_1²F24_2、F18_1F21_1²、66でF18_1²F30_2。既存210代表に加えて214元の最小P23生成族となる。producerは369.927秒。コード・論理の別担当監査と60/66の追加QQ検査は実施済みで、全minorとQQ下界の独立checkerも383.902秒でPASSした。元c入力から全87127非定数列を再構成し、60/66では認証済みの下位augmented基底の全32/48積を有理汎関数が消すことを別実装で確認した。全加群関係と七式補正の係数は未構成である。

全214元のうち純八次部分の28元について、元八零錐式P8上の28×28全最小自由表示を構成した。28関係・8560項、最小関係重さ78〜120。producerを現行入力で実行し27.642秒、保存候補との全係数一致を確認した。独立checkerは元九変数b0,…,b8への全展開、八パラメータの導分核からの復元、形式行列式16861 mod32003、三留数からの全Hilbert恒等式を検査した。全核性は28元の全生成・行列の単射性・全Hilbert一致による。`inv:pure-octic-module-presentation` に全証明がある。

同じ行列を(0,0,0,0,0,0,1,1)で評価するとdet=9089 mod32003となる。従って六つの低パラメータとK7_11−K7_12はHSOPをなし、A_gはそのT7上で自由階数35となる。H28に K7_12·{1,F18_1,F24_1,F24_2,F30_2,F30_4,F18_1²} を加えた35語が自由基底である。商の係数次数13で3×3minor=17807 mod32003を検査した。最大自由基底重さ78、a(A_g)=−114。最終artifactの独立checkerは3.906秒で全源恒等式・全Hilbert・二つの28×28行列式・自由基底minorをPASSした。証明は `inv:pure-octic-seven-hsop`。

さらに21純八次偶数代数元について、P8上のt0=66,t1=120と最大変数54から全代数関係の上界120を得る。`compute_pure_octic_algebra.py` は13.081秒で105関係・5277項を構成した。独立checkerは7.407秒で全源ZZ恒等式と120以下の全kernel rank、全新関係11重さの旧関係倍のQQ階数をPASSした。従って最小関係数は105、最大重さ108。分布は48:2,54:4,60:10,66:14,72:20,78:19,84:17,90:10,96:6,102:2,108:1である。重さ120の2643単項式に対して理想rank1782、商次元861。完全性は停止上界120と有限検査を合わせた結論であり、計算だけからの外挿ではない。`inv:pure-octic-algebra-presentation` が証明の正本。

混合係数を含む全Aでは純八次の105式を既知の入力とし、五次係数次数正の関係ブロックを優先する。全Mの加群表示も残る。純八次の完全表示を全A/Rの完成とはしない。

### 純八次奇数加群と全環の完全表示

証明の正本は `odd:pure-octic-p8-presentation`, `odd:pure-octic-Ag-presentation`, `inv:pure-octic-full-ring`。M_gのP8最小生成元41個・最大69、最小関係76個・最大129を全20988項で構成した。生成の停止117は28個の純偶数P8生成元と15奇数元の積420語（相異なる410語）から得る。関係の停止165はP23のKoszul複体のd=0成分から得る。41元の最小性を先に仮定せず、Tor完全列で候補自由表示の核にも上界165を移す。独立checkerは27.309秒で全源ZZ恒等式、165以下の全核、関係が加わる13重さの旧関係倍のQQ階数を検査した。

15元のA_g加群表示では220関係・7105項、最大105を得る。P8上のt0=69,t1=129と純偶数変数の最大54からS_g上の関係上界129を得て、A_g係数の核へ全射する。独立checkerは62.100秒で元九変数の全係数基底と220恒等式を再構成し、129以下の全核を検査した。最終成分は4449列、像1126、核3323、関係倍9650本である。220の最小性は未主張。

105偶数関係・220線形関係・120奇数積で純八次全環の36変数445式表示を得る。四偶数変数を奇数積へ代入して消去し、7零式・3重複を除いた435式をQQで最小化すると、32最小元・342最小関係・最大102となる。全11130項を保存した。完全性の停止108は36変数の完全表示と斉次消去から得る。独立checkerは17.812秒で全342源恒等式、108以下の全核、18新関係重さのQQ旧関係階数を確認した。108では2731単項式、像545、核2186。102では核1380に対し旧関係rank1379なので、最高重さの一式が必要である。これらは現行入力から構成し、独立検算済みである。

### 混合一次部分の自由構造と次の関係構成

`inv:mixed-one-hilbert` は三留数の全有理恒等式から H_A1(q)=q/((1−q)^3(1−q²)(1−q³)(1−q⁴)(1−q⁵)) を証明する。七パラメータ分子は C1=q(1+…+q⁴)(1+…+q⁵)(1+…+q⁶) で、次数1〜16、係数和210。GL2の純源に安定点があることと、U*の全重さ・根部分和がstrongly criticalであることを直接確認し、Van den Bergh Theorem1.3(1)からA_1のMCM性を導く。この外部判定の双対の向きと安定点の条件を独立点検した。

全153代数元のd=1成分42元はA_1をA_g上最小生成する。既知H35との1470積はT7全生成系で、最高e=21・重さ130。ここから選んだ210語が全21成分で指標の次元に達することを源係数minorで認証した。成分次元和25189、最大5669のminorは16572 mod32003。全Hilbert一致と既知1470元の有限生成上界から、選んだ210語が全T7自由基底であることが従う。この証明にはCM判定を使う必要はなく、二つの経路で自由性を説明できる。T7階数を比較してA_g階数6、最小42生成ゆえA_g上非自由。

42元のA_g自由表示F0はT7自由1470である。その全核K1は分裂によりT7自由1260となり、全シフトは重さ130以下。選んだ210列以外の各列を210基底へ展開し、対応する形式列との差を取れば1260自由関係を構成できる。具体的な全係数はまだ保存していない。130はA_g上の全関係生成上界であり、A_g上の最小関係の最高重さが130とはしていない。

Q=A_1/T7,+A_1におけるz=K7_12の作用rankはe=8〜16で1,3,6,9,10,9,6,3,1。e=11,12,13は最大可能階数より小さいため、有限体の不足だけでは結論せず、源minor上のQQ方程式から作用行列を再構成した。P8=T7[z]上の全最小Betti数は162対162、t0=82・t1=142。最高関係142の存在はQ16≠0,Q23=0だけからも従う。S_g上の関係上界は142で、純A_gの定義関係を含むため、A_g係数の上界130と区別する。162×162の最小微分の全係数は未構成。

最終証明書の独立checkerは68.643秒で全PASS。21成分・25189次元の源minor、パラメータのQQ復元、九つの零ファイバー乗法を再構成し、非最大の三次数では源minorのQQ線形方程式とFractionによる独立消去の両方でrank9,10,9を得た。生成処理は220.252秒。独立確認は1260関係の全係数や最小微分行列の構成を意味しない。

混合二次A_2も最大CMであり、T7自由735・最高116、A_g階数21である。H_A2(q)=(1+q+2q²+2q³+q⁴)/((1−q)²(1−q²)²(1−q³)(1−q⁴)(1−q⁵)) は三極留数の全有理恒等式として求めた。七パラメータ分子は (1+q+2q²+2q³+q⁴)(1+…+q⁴)(1+q²+q⁴)(1+…+q⁶)。CM判定の重さは根補正後に(x,6−x), −3≤x≤9へ入り、端点(9,−3)=−(5/6)β_b8−(4/5)β_b7−(8/15)β_v とその対称形でstrongly criticalを確認する。各既約成分へVdBの定理を適用する。735具体的自由基底は未構成であり、証明の正本は `inv:mixed-two-hilbert`, `inv:mixed-two-cm`。

直近の計算は、1470積から除いた1260語をe≤21でQQ展開し、元の源で各恒等式を確認すること。得たT7自由関係をA_g上で最小化すれば混合一次の全関係ブロックを具体化できる。A_3では七分母を掛けたHilbert分子のe=22,23,24に−1,−3,−3が現れるので非CM・非自由であり、この方法を全dへ無条件に広げない。負係数は独立な整数character DPで確認し、有限係数から全Hilbert級数を推測する必要はない。全AがCMであることと、固定dのA_g加群がCMであることは異なる。

### 奇数商のKoszul補正・Buchsbaum性・源の例外次数

証明は `papers/sections/odd_quotients.tex` が正本である。A正則なs個の部分パラメータf_i（重さw_i）、V=⊕C(−w_i)について、正のKoszulホモロジーはs≤13で H_p(f;M)=C(−3)⊗Λ^(p+2)V となる。s≤11ではさらに H0(M/IM)=C(−3)⊗Λ²V、H1(M/IM)=C(−3)⊗V。局所コホモロジーを先に取るスペクトル系列はq=2,13の二行だけで、唯一可能なd12がこれらの範囲に影響しないことを確認した。Hilbert商は正則因子積に t³(e3−e4+e5−⋯) を加えたものになる。

同じ議論を任意の非斉次局所パラメータ系にも適用し、SerreのKoszul Euler重複度公式を用いると、Rの頂点局所環とMのパラメータ欠損は常にbinom(12,2)=66となる。したがって両者はBuchsbaumである。KとωRは唯一の中間局所コホモロジーがH12=C(3)なので、不変量は1となる。用語の一次資料はGoto–Yoshidaの著者提出版Definition2.1(1)、重複度公式はStacks Tag0AZZ。一般のスペクトル系列・局所化の証明と、二項係数の算術検算を区別する。

全Veroneseの判定は主稿 `odd:veronese-cm`。R^(r)=⊕R_(rj) を次数jに付け直すと、斉次生成元のr乗によるČech複体と次数の剰余類分解から局所コホモロジーが可換する。中間局所コホモロジーはr=1,3のH2=C(−3/r)だけなので、この二つの場合に限り非CM・Buchsbaum不変量66となる。他のrではCMであり、Proj R≅Proj R^(2)=Proj AもCMである。重み付き次数の欠落を含め、一般のrについて別担当でも論理点検した。

同じČechの議論を全指標環𝒜のH2=C(−3),H12=C(−9)（主稿 `can:det-cover-local-cohomology`）へ適用すると、𝒜^(r)がCMとなるのはr∉{1,3,9}のときに限る。r=1,3では深さ2、r=9では唯一の中間局所コホモロジーがH12=C(−1)となり、深さ12・Buchsbaum不変量1を得る。r=1,3では、内部次数3<9（Veroneseでは1<3）から欠損複体が加群の導来圏で分裂し、Buchsbaum不変量67となる（主稿 `can:graded-deficiency-splitting`, `can:det-cover-buchsbaum`）。接続射のある次数0の Ext^11_Gr𝒜(C(−9),C(−3)) は最小次数付き自由分解の次数から消える。次数を忘れて頂点で局所化した後もこの分裂を保ち、任意の非斉次パラメータ系へ適用する。通常の非次数付きExt全体の消滅や、中間局所コホモロジーを極大イデアルが零にすることだけからBuchsbaum性を結論したものではない。一般補題の新規性は主張しない。 さらに最高局所コホモロジーの次数付き双対とVeronese抽出が可換なので、ω_(𝒜^(r))=(ω_𝒜)^(r)を得る。r∣12なら𝒜^(r)(12/r)となり、既にCMであるr=2,4,6,12はGorensteinとなる。逆にr∤12では、Nの負次数消滅と𝒜の12以下のHilbert係数から標準加群の最小次数0部分が2次元となり、頂点で少なくとも2生成元を要する。従ってquasi-Gorensteinはr∣12、Gorensteinはr∈{2,4,6,12}とそれぞれ同値である。

源の商のell=−1のD核（重さ3を戻す）をK_Iとすると、0→T_I→M/IM→K_I→⊕C(−3−w_i)→0で、T_I⊂H0(M/IM)である。T_I=H0全体とは仮定しない。核の包含は半不変Reynolds射影と二つのSL2 chart、余核はDが定数以外のell=0成分へ全射であることと蛇補題による。源でのf_iの最小性は偶数商の忠実性に帰着する。

四式では `odd:four-source-kernel` により T4=H0(N4)=C(−3)Λ²V4 と等号まで証明した。QQ Gröbner基底の初期単項式から源イデアルの高さ4を示し、二つの短完全列のKoszul connectingを用いる。六つの代表は τij=c(fi Ffj/mj−fj Ffi/mi)、m=(6,7,9,8)、重さ21,23,23,25,25,27である。`verify_source_quotient.py` は初期単項式の最小変数coverとD閉性・次数・源での消失を検算するが、N4内の非零性・独立性は主稿のconnecting論証による。七式・十一式の一般比較核は引き続きH0内の部分加群として扱う。

| 商 | 核の支持上界 | 余核の支持上界 | 源の核との同型 |
| --- | ---: | ---: | --- |
| 四式 | 27 | 15 | k>27 |
| 七式 | 41 | 25 | k>41 |
| 十一式 | 87 | 51 | k>87 |

七式について59≤4d+6e+3≤135、d+e≤28の源核を既知候補が張ることは、E58·M≤58=Mと同値である。この領域は297ブロック・総次元80282、最大2076（d=3,e=20,k=135）。既知58以下を含む全領域は372格子点、365非零成分、81514次元である。十一式の奇数商は135以下16487次元、59以上15516次元、最大664（k=135）。十一式ではH0の55次元のうち12次元が58を越え、最高87なので、59〜87で源の核を実際の商全体と同一視しない。

十一式については `odd:eleven-actual-quotient` の実イデアル商の方法がある。k≥59の忠実なN4内で、追加七式の実際の積をh4(k)−h11(k)本、候補語をh11(k)本選び、全h4(k)次minorを非零にすればN11の実基底を得る。低係数の比較核はA+で消えるので源像からの積で情報を失わず、N11の59〜87の12 torsion classesも保持される。判定対象は39重さ・15516次元（59〜87は15重さ・3433次元）だが、直接の行列サイズはh4(k)である。七式商の実座標で四つの追加式を処理する段階法を優先し、低係数には四式源像の実語を用いる。135までの入力は総次数33までの全二重次数を保持し、生成上界28で切らない。

`compute_odd_quotient.py` は四式の小さいQQ基底で103個の奇数候補と153個の偶数候補の積を計算する。59以上では源の核との同型が成立し、四式のHilbert補正（最高45）も消えている。奇数59〜87の全94非零ブロック、24043次元で階数が理論値に到達した。既知R≤58と次数帰納からM生成87、偶数生成96と合わせて全R生成88を証明する。低重さは有限長の核を持ち得るため、保存列を商全体の基底とは呼ばない。独立検算は元のc変数で候補を掛け、tuple正規形とNumPy消去で169ブロック・26170列の小行列式を確認した。全関係を計算したという主張ではない。

### 全体導手と二種類の反復

主稿 `inv:explicit-two-conductor-elements` は、C*⊂B⊂Rかつ元の23零錐式の環E23⊂Bという仮定で

\[
n^{45}R\subset B,\quad q_5^{58}R\subset B,\quad
((n,q_5)B)^{89}R\subset B
\]

を与える。B58とC*[E23]は仮定を満たすが、C*単独がE23を含むとは仮定しない。q5Rは根基なので、B=RとB/q5Bが被約であることは同値。q5根基除算は58段以内、固定colonは89段以内で停止する。実行した段数ではなく、最適性も主張しない。

証明ではAとMのE23加群生成元に直接分母上界を使う。偶数元のr=2e、奇数元cM0のr=2e+1に対して、nの必要指数はr、qの必要指数はr+2dである。Aのk≤136,t≤29とMのk≤135,t≤28からn44A,n45M,q58A,q57M⊂Bを得る。I=(n,q)Bについては二指数の和から1を引いた値が高々89となる。E23の係数をBへ、イデアル冪の係数をBイデアルへ吸収するので、MをB加群と扱う必要はない。P=p14の保型重さは23であり、添字14を保型重さと読まない。

C*単独でも固定colonは89段、q5根基除算は58段以内で終わる（`inv:two-chart-completion-without-E23`）。前者は全Rの代数生成136と各二重次数の分母評価から、後者はA/MのE23加群生成元と23式自体を58段以内で回収することから従う。これは生成元ごとの回収であり、q58R⊂C*や((n,q)C*)89R⊂C*という全体の導手包含を主張しない。

### 核の自由座標と実装

自由座標補題と証明は `inv:kernel-free-coordinates` を正本とする。標数0、固定二重次数、源係数の指定した昇順辞書式順序では、D行列のRREF自由列はb7を含まない。従って対応するT-chart係数への射影は全D核の線形同型で、五次係数次数ごとにも使える。固定次数条件は不可欠であり、非斉次なc−1や正標数のb7のp乗には適用しない。

`compute_even_module.py` の `KernelCoordinates` はこの補題を実装する。積を全T単項式の係数行で保持せず、実際の核の自由座標で表し、不足分だけ源係数へ復元する。復元した元はD=0と次数を再検査する。有理数のGauss–Jordan消去を明示し、計算機の自動アルゴリズム選択に依存しない。

独立な実装監査では重さ0,18で従来の全nullspaceと同じ核、28で積階数31と補空間13、Aの分解可能部分の階数31、23式の積階数29を確認した。係数照合に用いた重さ40・44・46・50の入力間で、同名の全生成元の係数が一致することも照合した。重さ40の係数入力から0〜56の全R階数、A・23式上の加群商を再開なしで通し計算し、全232元の係数と全行の一致を確認した。出力のverification_scopeはmode=full、new_QQ_rank_weights=0..56、old_ranks_recomputed=trueである。

再開時は全生成元の名前・重さ・係数表をcanonical化したSHA256を比較する。項順・重複項の合算・有理数の同一表記は許すが、基底の線形変更や定数倍を同一視しない。D不変性・両重みを保つF14_1→F14_1+F14_2の変更も拒否する。digestなしの旧出力は再開に使わず、元の入力から再計算する。この受理・拒否を別実装でも点検した。

### 偶数部分の停止範囲と具体的な着手点

`inv:nullcone-roots` は、補助ベクトルwを持つ五次・八次式のnullconeを、w=0、wでの根重複(2,3)、ある共通根での重複(5,7)という三集合で記述する。`inv:nullcone-equations` ではこれを切る23不変式を完全指定する。五次式の平行移動正規形から4式、八次式の係数次数2〜7の核から8式、mixed transvectantから11式で、重さの総和518・最小8・最大42である。八次式の選択添字と二つのchartのGröbner基底は本文・再現コードを正本とする。第一chartでは補助8式の冪がイデアルに入ることを確認する。イデアルそのものの一致とはしていない。

23変数の重み付き多項式環P上でAは有限CM加群、最小自由分解の長さは10。Q2,J10,Q3,G12,J14に、J16=(f,g²)_5、L18=K_(3,1)+J18、T22=(f,g(g,g)_2)_5のwでの評価を加えた8式が正則列になる。J18は既存23式に含まれるのでK_(3,1)をL18に置き換えても零錐イデアルは変わらない。正則列で割った後は15変数、重さ総和406、商のa不変量−44、最小10・9変数の重さ和226・196であり、生成136・一次P加群関係166・環の全関係272を得る。各A_k、k≤136の全核基底を使う生成系にも同じ上界が適用できる。

`compute_even_module.py` は五次係数次数ごとの有理数計算でRの不足を補う。重さ41〜46の追加元数は1,4,2,1,3,1、47〜50は0、51は1、52〜58は0である。重さ51の核は874次元で、既存積の階数873との差を純八次式の共変式で埋める。重さ52・53・54の核は1201・1120・1509次元で全て既存生成元の積で張られる。具体的な八次核・transvectantと非分解商の代表は本文を正本とする。

Aの重さ52には新たに1元が必要で、代表はF21_1 F31_5である。23式上の重さ52の加群商は10次元。重さ54ではAの非分解元が1個、元の23式上の加群商が5次元である。重さ58までの累計は、Rの非分解元232個、Aの非分解元153個、元の23式上の加群非分解商210次元である。最小関係は58までで11973個、各重さの全関係空間の基底は合計47339本となる。重さ51・52の短い式は、h=(g,g)_2、t=(g,g)_4、b8=c²として

\[
J_{51}=c(g^2,h^3)_{11}(1,0),\qquad
J_{52}^{\mathrm{ev}}=c^2(g,h)_5(1,0)(f,ht)_4(1,0).
\]

重さ54の新しいAの非分解類には

\[
J_{54}^{\mathrm{ev}}=c^2(g,h)_5(1,0)(g,ht)_5(1,0)
\]

を取れる。純八次部分のA54は37次元で、分解元の階数36をこの式が37へ増やす。全低重さの純八次A_j基底どうしを直接掛けた62列でも同じ階数を確認した。計算用の基底ではF21_1 F33_3を代表とする。全源係数140項・T上27項を検算した。

無規格化transvectantを用い、式のD不変性・両次数と非分解性をQQで確認した。これらがコードの原始核基底と同じ元であるとは限らず、各非分解商の非零類を与えることを確認している。

first syzygy Zの各次数の全核と、Z/P_+Zの最小生成元を区別する。43〜50では1,2,8,20,37,73,126,211次元で全て最小。51・52は全核340・524、下位倍1・2、最小339・522である。53・54は全核772・1160、下位倍9・22、最小763・1138である。55・56では全核1605・2305、下位倍47・98、最小1558・2207であり、57・58では全核3126・4275、下位倍184・338、最小2942・3937となり、重さ58までの全基底14585本に対し最小代表は13884個となる。 58の次元は像と下位倍の独立な階数計算からも確定し、標準計算による全係数基底・下位像・最小商の直接再生成と恒等式検証も58まで完了した。

53・54の下位部分はX8 Z45⊕X10 Z43、X8 Z46⊕X10 Z44である。共通元があれば自由P加群内で互いに素なX8,X10によって割り戻せるが、得られる元の重さ35・36のZは零である。この直和の証明により、最小一次syzygyを基底とするF2→F1の核（二次syzygy）は重さ54以下で零と分かる。さらに55・56では下位一次syzygyの積47列・98列を逆順QQ消去で独立と確認し、二次syzygyは57以下で消失し、58で初めて一次元現れる。これは54以下の純代数的な証明と区別した有限の厳密計算である。正本は `inv:second-syzygy-vanishing`。一次syzygyの全核・最小商の次元とは区別する。

重さ55・56のRの次元は1421・1898、全積の列数6145・7920と階数1421・1898が一致し、新しいRの生成元はない。元の23式のイデアルはA56の全1898次元を張るのでq56=0である。23式の最大重さは42<56だから、全ての係数は正次数であり、この消失はA56の代数非分解商も零であることを含意する。実際にq58=5となる。dim A58=2369、元23式の階数2364で、商の五代表は全てA内で分解可能な既知生成元の三因子積である。従ってA58の代数非分解商は零であり、単一重さのq56=0から高次の商の消失は従わない。五代表とA内の二因子分解の正本は主原稿 `inv:even-module-computation`。

七式商と奇数のKoszul補正を用いた有限判定により全生成は確定した。今後は同じ商の基底を関係の構成・持ち上げに使う。非CMなMにAのCM評価を転用せず、全中間局所コホモロジーとcanonical dualから得た構造上界を使う。全関係168以下は行列式で指定した。全項の展開計算は未実施である。

15変数の源係数環全体では、deg f≤3、deg g≤5の10次元線形部分空間が零錐に入るため、6個の正次数不変式は正則列にならない。本文ではこの障害を保ったまま零錐外へ制限し、最初の5式のCM完全交差に埋め込まれた素イデアルがないことを使う。層は被約な台として記述する。J16、L18、T22の各段階で全ての最小素点上の非零性を確認してからReynolds降下するため、源係数環全体で8式が正則だとは主張しない。層と係数式の詳細は `inv:regular-nullcone-eight` にある。

九元目はL30=J30+K_(5,4)、J30=(f⁶,g)_8(w)で取れる。八式零点の被約台の六層で非零であり、零錐外でCM完全交差に埋め込まれた素点がないこととReynolds降下から正則性を得る。証明の正本は `inv:regular-nullcone-nine` である。

この固定した八元の後では、全Aの元を許しても重さ30未満の九元目は存在しない。商の5次元成分C0はf=αx⁵+βx+γ、g=b2x²+b1x+b0（α≠0）、C1はf=0、b8≠0、G12=K_(3,1)=0から得る。C0上の5独立制限とC1上の非零Jacobianにより、sourceの層が商で低次元へ潰れないことを確認する。C1で生き残る重さは6の倍数である。一方C0の単項式重さは半群〈16,20,22,26,30〉に属し、6,12,18,24は含まれない。従って重さ30未満の全斉次元はC0かC1上で消え、A/Iの零因子である。二つの商成分の存在がこの最小性の論証に不可欠である。

九元目30を加えた後の14変数の重さは16,16,18,20,22,24,26,26,28,30,30,36,42,42である。重さ総和376、商のa不変量−14、最小10・9変数の重さ和226・196となり、同じ双対性評価では136/166/272は改善しない。これは最初の八元を固定した手法の障害であり、別の八元、十元以上の正則列、別の次数評価を排除しない。

固定九元列の後の十元目にはM36=K_(6,8)+K_(6,9)+Q4 Q5を取れ、その最小可能重さは36である。九式零点の六つの被約層の既約性とM36の非零性を確認して正則性を降下する。C0の九式切断ではb0=0となり、商の4次元成分上の重さは半群〈16,20,22,26〉に属する。C1の九式切断にも4次元の像があり、そこで残る重さは6の倍数である。この二成分から6,12,18,24,30を含む全ての正重さ36未満の元が零因子と分かる。証明の正本は `inv:regular-nullcone-ten`。

十元列を23変数の表示内で扱うには、元のK_(6,9)をK_(6,8)+K_(6,9)に替えた代替23式を用いる。二つの八次chartのGröbner基底と冪所属により、代替族も同じ零錐を切る（`inv:nullcone-alternative`）。その後のQ4 Q5の加算は重み付き多項式環の変数変換である。ただし元の23式と代替23式の生成イデアルが同じとは主張しない。計算済みのq58=5・重さ58までの累計210は元の23式についての値であり、代替族へ移してはならない。両族の重さは同じであり、十元列の後でも最小10・9変数の重さ和は226・196なので、136/166/272の上界は変わらない。

**十一元目への障害（主原稿 `inv:eleventh-obstruction`、独立点検済み）。** 固定十元列のイデアルをI10とすると、全0<k<48のA_kはA/I10上の零因子である。新しく使う成分はf(x)=ξx、g(x)=x⁸+ηx³+ζ、c=1への制限で得られ、その全像は

\[
\mathbb C[\zeta,\xi^2,\xi\eta,\eta^2]
\simeq\mathbb C[U,V,W,Z]/(W^2-VZ),
\qquad \deg(U,V,W,Z)=(24,26,28,30).
\]

四つの原像をtransvectantで明示し、制限定数を別々の実装で一致させた。像は三次元整域であり、CM環A/I10の成分となる。この成分は42・44・46の全形式を消し、C0・C1から得る二成分が48未満の残る重さを排除する。証明と原像の完全な式は主原稿に置く。

**十一元目48の明示構成。** 主原稿 `inv:regular-nullcone-eleven` に固定した三項式F48=J22 J26+J24²+K_(4,3)²の完全な証明を置く。旧来の六候補の係数は(0,1,1,0,0,1)である。六つの源係数層で固定した和の全既約成分上の非消滅を確認した。第三層ではM36の分子の原始性、最高次数を保つ(t,z,r)=(0,1,1)への特殊化、mod11のBézout恒等式を使う。第五層では(K54,K43)の素性と、その上でM36が非零であることを次元評価へ結び付ける。完全交差とReynolds降下で全A/I10上の正則性を得る。最小重さ48の下界は別命題の成分による障害から従う。

新成分の48次部分はC·U²だけなので、正則元はここで非零のζ²へ制限される。Hilbert級数は(1−t^56)/((1−t^24)(1−t^26)(1−t^28)(1−t^30))である。


**固定十元列を保持したHSOP法の限界。** 主原稿 `inv:fixed-ten-hsop-obstruction` に証明を収めた。f=0の三次元成分のため、残り三元は全て6の倍数の重さを持つ。さらに重さ16,20,22,24,26,28,30,42の八軸を消すには、各軸の重さdについて、dが少なくとも一つの追加重さk_iを割り切る必要がある。k_i=6m_i、m_i≥8とすれば整除条件は8,10,11,13,14へ縮約される。三条件の最小公倍数は最低280なので、最小被覆は2+2+1へ帰着し、最小和はm1+m2+m3=171、すなわち追加重さ和1026となる。整数条件の最小候補は(78,420,528)だが、その重さでのHSOPの実現は未証明である。

固定十元の重さ和178とa(A)=−156から、全HSOP和≥1204、Artinian商の最高重さ≥1048となる。これはHSOP上の全自由基底をそのまま代数生成族として用いる方法への障害であり、最小代数生成元がその高重さを必要とするという意味ではない。主目標の上界136を改善するには、最初の列の変更、自由基底の代数的な冗長性の除去、最小分解に基づく別の評価を使う。方針は23式上の有限加群と関係の整理を優先する。

八元部分環の10関係とHilbert級数は `inv:scroll-subalgebra`、十元Plücker部分環の5関係とHilbert級数は `inv:plucker-subalgebra` に証明した。十元部分環は次元7であり、源係数のJacobian小行列式が非零なので一般のPlücker環から追加の関係は生じない。重さ48の第五関係は、形式単項式989個・既存関係の倍472本の行列で階数417を418へ増やす。重さ45のPlücker syzygyには重さ37の最小関係が現れるため、重さ34以下の関係だけを持つ八元部分環のsyzygyから独立である。

零錐方程式の削減には次の障害がある。mixed式 (f^n,g)_(n+2) を一つ削除すると、f=u⁵、g=u^(6−n)v^(n+2)、w=(1,0) が他の22式を零にするがnullcone外に残る（1≤n≤6）。八次式の条件が有限7重根だけでなくdeg g≤5も許すためである。この六つの反例は `verify_nullcone.py` で検算する。

また f=0、g=x⁸+x では、正重さ42未満のAの元は全て零である。生き残る単項式 b1^e1 b8^e8 は 2e8=5e1 を満たし、最小係数次数は7だからである。一方K_(7,11)の値は1なので、重さ42の偶数生成元は必要である。この評価をR全体に適用することはできず、奇数のF21_1は同じ点で784となる。

### 十三次元Plücker部分環から全環へ

具体的な二列を加えて、28元・70関係のS3≅C[cone Gr(2,8)]を構成した。全源式・Jacobian・二次復元・非有限性の証明は主原稿 `inv:plucker-eight`、局所的な環の完全表示は `inv:plucker-local-cover` を正本とする。一般のPlücker関係と標準単項式の理論は既知であり、本件の具体的埋込みと二次拡大の新規性は未確認である。整閉包の有限性は [Stacks, Tag 0335](https://stacks.math.columbia.edu/tag/0335)、局所化との可換性は [Tag 0307](https://stacks.math.columbia.edu/tag/0307) の仮定を一次資料で確認した。

全環の分数体と有理sliceの同定には、単に群の次元を数えるだけでは足りない。本件ではq5=560cHを逆にするとR[q5⁻¹]=T[q5⁻¹]となる。Tの十三座標はcの冪しか分母を持たず、q5の十分大きい冪を掛ければRの元になる。この局所化等式からFrac R=Frac Tを得る。

S3の関数体はq1,…,q7とui=−pi5/q5（i=1,2,3,4,6,7）の十三独立変数の有理関数体である。源係数とは区別してt6=b6−7b7²/(16c²)と置く。正規化sliceではt6=b6であり、五次係数a5,…,a2をu2によらず復元すると、t6が満たす二次式の判別式はu2に関して非定数一次となるので非平方である。残余座標は線形に復元でき、拡大次数は正確に二である。

h=q5 p14(2q1³−q4²)、重さ60、を逆にするとa5が単元になる。全slice座標の復元式はS3_h[t6]に入り、明示形F32=H²(16c²b6−7b7²)=q5² t6/19600を一つ加えたモニック二次方程式が全関係を与える。q1も逆にすれば重さ14の既知形式E14を使えるが、この追加局所化を落としてはならない。CをFrac R内のS3の整閉包とすると、Rの正規性からC⊂R、有限性と非有限ファイバーからC≠R、そして局所表示からC_h=R_hである。したがって追加生成元の問題はh=0上の差C⊊R⊂C_hに絞れる。Rではq5,P,nがさらに四つの境界素因子に分かれる。既知源形式を局所二次基底へ展開する算法と付値の公式を得たが、この二次基礎環を用いた大域関係の疎な係数表示は未構成である。

整閉包Cについては、主原稿 `inv:plucker-normalization` で全表示を得た。S3がUFDであることを標準単項式と [Nagataの判定法、Tag 0AFU](https://stacks.math.columbia.edu/tag/0AFU) から示し、二次判別式の平方類を既約な重さ134のG134へ整理した。G134の完全な式と源多項式Y67は主原稿を正本とする。C=S3⊕S3Y67、Y67²=15G134であり、トレースと素元の付値による補題で整閉包全体と証明する。ここにCM性の追加仮定は不要である。

Z54=Y67/q5は源多項式としてRに属するが、自由基底1,Y67とq5の非可逆性からCには属さない。S4=S3[Z54]はq5²Z54²=15G134と70のPlücker式で完全表示され、Frac S4=Frac R、C⊊S4⊊R、h上では全て一致する（`inv:plucker-birational-model`）。源式の因数分解によりZ54=30n24 T30であり、S5=S3[T30]はS4を真に含む。S5も29元・71式で完全表示されるが、全Rの生成元数が29個であるという主張ではない。

f=0,g=x⁸+λx²,c=1では全28小行列式が消えるが、明示したR18の形式P18は1568λとなる。評価R→C[λ]は全射なので、頂点上に閉じたA¹が入る。この反例を境界解析の検査例として保持する。局所二次式の判別式は、Borcherds形式と比較したWeierstrass判別式Δtとは別の対象であり、両者の同一視はしていない。

### 境界の完全表示と有限な正規化入力

源因子にはD16を用いる。既存の零錐方程式J16=(f,g²)_5とは別物であり、D16自身はell=-2の半不変式でRの元ではない。V14=a5H、W22=c²D16、T30=D16 M14、L26=D16(8c²a4−5a5b7)がRの元となる。源のh=70000c²a5³H D16²から得る四素因子と付値の証明は `inv:four-boundary-divisors` を正本とする。Spec Rの高さ一因子と、重み付き射影化したT模型での収縮を混同しない。

B14,22=S3[V14,W22]の追加三式は2×3行列の小行列式である。S3のCM性と(q5,n24,P)の高さ3から、この三元の多項式環上の平坦性を得て、抽象scrollの完全表示を基底変換できる。ただし正規性は基底変換では保存されず、本件でもq5≠0上に高さ一の非正則局所環がある。この部分環を正規化済みとして扱わない。

Pを逆にするとR_P=S_P=T_Pであり、n24 W22=P²からn24も可逆である。S3_(Pn)上のL26,Z54による二つの関係が全核を与えることは、P-big cellの独立座標で証明した（`inv:boundary-normalization-chart`）。q1Pnを逆にした場合は、適切な係数環D上でR=D⊕Dd、S4=S5=D⊕q5 Ddとなり、導手は(q5,d40)=q5Rである。Theta58=q1 n24 L26はS4/S5上整だが属さず、両者の非正規性を全球で示す。

q1を逆にしない領域では、P=1,n24=−1,q1=0,q4=1,q2=−42、q3=q5=d40=K37=Z54=0の点上のファイバーがA¹になる。これでR_PがS4_(Pn)=S5_(Pn)上非有限であると分かる。検算は全十三源座標の一変数多項式族も構成し、L26=−4tと全二十八小行列式・Z54の定数性を確認する。

この族はQ4=−3t/500、J14=−40320tで区別される。全P-chartではXi38=30q1T30−105q4L26、Upsilon42=30q4T30−210q1²L26を使う。P-big cellの座標を各列の(q_i,K_i)へ替えた11変数環B_PとD=B_P[q5,Xi38]に対し、R_P=D⊕D Upsilon42は単首二次式で完全表示される。q3の係数15n³が単元なので、q3を消去して正則性も直接確認できる。BQ=S3_(Pn)[Q4]=S3_(Pn)[J14]はD⊕q1q5D Upsilon42、導手はq1q5R_Pである。BQ[Z54]はD⊕(q4,q5)D Upsilon42となり、導手は(q4,q5)R_P。源の恒等式、基底変換、全核・導手の論証を分けて確認した（`inv:P-chart-finite-normalization`）。

Bredと元BfinはRの有限な基礎環であり、R_Pでnが単元になるため、既に各基礎環のP局所化でもnは単元である。追加形式をA_i+B_i Upsilon42と表せば、基礎環のP局所化はD⊕I Upsilon42、I=(q1q5,B_i)となり、導手はI R_Pである。Q5,J18,M16の線形係数をP,nの単元で払ったF5,F18,FMについて、FM+(95/99)F5+(20/99)F18−(n³/28)q1q5=(43120/99)P³nというBézout恒等式を得た。これでI=D、従ってR_P=S3_(Pn)[Q4,Q5,J18,M16]=Bred_P=Bfin_Pである（`inv:P-chart-four-existing-forms`）。定数項も含めた重さ135の大域復元式 `eq:P-chart-Upsilon-global-recovery` は、Upsilon42をQ5,J18,M16とS3の元からP,nだけを分母として回復する。源15変数での独立な全係数検算も済んだ。四形式という個数の最少性は未主張。

BQ[Z54]の非正規部分は導手J=(q4,q5)R_Pであり、商はD/(q4,q5)、高さ2である。高さ一では正規だが、Jでの深さは1でS2を満たさない。具体的にはq4で割った商の非零類q4 Upsilon42が極大イデアルで消える。従って高さ一の正規化の貼合せだけでは全環の回収を判定できず、境界の交差も扱う必要がある。証明は全P-chartの節に記す。

全環の回収にはBfin=S3[元の23零錐形式]を使える（`inv:finite-birational-base`）。Aが23式上有限、RがA上有限なのでRはBfin上有限。J14=2880q1 B+rhoによりFrac Bfin=Frac R、従って正規化はRとなる。4個の重複を除いた47候補のうち、さらにp57=175616q5 K_(4,3)を除け、元Bfinの最小代数生成元は46個である。

より小さいBredはS3に15形式を追加して定義する（`inv:finite-base-reduced`）。追加形式はQ4,Q5、J14,J18,J22,J26,J30、(f,g²)_5、(f,gH)_5、(f,H²)_5、K_(3,1),K_(4,3),K_(5,1)+K_(5,4),K_(6,9),K_(7,12)であり、H=(g,g)_2とする。このHは源の重さ10のHとは別の二元共変式で、本文では混同を避けてmathcal Hと書く。c≠0の八次chartで省略した3式の冪所属を確認し、c=0のchartでは三角的消去を使う。混合2式はq5と残る3混合式で代替できる。16個の省略反例が、元23式の部分集合だけを使う場合の16追加という下界を与える。重さ30の和への置換で15追加となり、p57除去後の全積のQQ階数計算からBred自体の最小代数生成元は正確に42個である。任意の別の基礎環まで許した最小個数は未決定であり、Rの生成元数42を意味しない。

Bredの全関係イデアルは `inv:finite-base-saturation` の式で指定した。J14=A0+(96q1/n²)Z54 を基準に他の14形式をJ14に関して一次化し、分母を払う。70Plücker式・14一次式・1二次式をq1q5Pnで飽和すると全核になる。p57とK_(4,3)用の一次式を消去すれば42変数・84入力式となる。これは飽和前の84式だけが全関係を生成するという主張ではない。全84入力を多項式として出力し、QQの逆代入、全重さ、二次式、G134の規格化を確認した。最大入力重さは580。飽和GBと正規化の全展開は未実行。重さ16の次元3<4からBred⊊Bfinであり、元23式上の加群商210をBredへ読み替えることはできない。

同重さの追加式をさらに和に替える余地は未検証であるが、現在は個数の削減よりもBredの正規化を優先する。全Rに少なくとも232生成元が必要という既知の下界は、上の基礎環の42元とは別の主張である。

重さ14の最初の不足は、E14=F14_1,U14=F14_2,V14=F14_3に対するJ14=5760E14+1440U14+2880V14、PU14=−K37/2、2800PV14=q5nで具体化できる。R14は三次元、Bred14は一次元なので、この二次元の商はPで消える。Bred[U14,V14]=Bred[E14,V14]は真の有限双有理中間環でR14を全回収する。全核は84入力へ変数U,Vと2PU+K37、2800PV−q5nを加えた44変数・86入力の同じDelta0飽和で指定できる。このC14はR1だが非正規である（`inv:two-weight14-R1`）。

C14の低重さ整関係は `inv:weight14-mixed-cubic` を正本とする。V14はBred[U14]とBred[E14]のどちらの上でも正確にモニック三次で、1,V14,V14²が最小加群生成系である。Bredの正次数倍を除いたC14の加群商は総U,V次数0〜5で1,2,3,3,3,1次元、合計最低13元を要する。次数5の商にはU14⁵だけが残る。V14⁵の直接行列は922列・3608行、階数752→753となる。これらから、R14のBred14にない全形式のモニック整次数は6以上と分かる。次数6以上の完全な判定は未実行である。

Bred_P=R_Pから、あるNについてP^N R⊂Bredが成り立つ。既知のGrauert–Remmert型の反復End(rad(PB))は有効だが、本件ではP=5ca5D16の平方因子がないため、PRが根基になる。従ってrad(PB)/P={F∈R:PF∈B}であり、B/PBの被約性が正規化の停止条件となる。新たに用いる反復B^[i+1]=B^[i][rad(PB^[i])/P]はN段以内に停止する。二つの反復を混同しない。初回にU14,V14は根基除算で入るがEnd(rad(PBred))には入らない。PU14²,PU14V14,PV14²の各非所属は47候補・階数43→44で確認した。

**第一段階の再現資産。** `compute_normalization_steps.py` は過去JSONに依存せず、各R_kのD核とBredの全積から第一根基除算環を重さ24まで厳密計算する。除法加群の47基底と環の25非分解元（24以下、基礎環の元も数える）を源式とP倍の所属証明書で出力する。全表と全階数を逆順QQ消去で照合し、別実装の15源変数D行列・全除法基底の積からも確認した。F15の重さでは初段は零なので全Rに等しくない。

**二段目の具体元。** 既存のF15=ca5I（I=3a3²−8a2a4+20a1a5）について、A16=25a5²I=500Q4+3q1²、W14=c²Iと書く。W14をU14−2V14−J14/3360と混同しない（後者は−4W14）。5nF15=PA16、5PF15=nW14、q5F15=560V14W14、25F15²=A16W14であり、C14上のモニック次数は正確に2。PF15はBredに入らない（12列、階数12→13）が、P²F15は本文の短い三項式でBredに入る。F15は第一段階に入らず、第二段階へ入る。C15=C14[F15]の差加群は(P,n,q5)で消え、1,F15が最小加群生成系。分数体は同じで、自由階数二ではない。C15の全核は45変数・87入力の飽和で指定できる。重さ16ではC15の次元3<Rの次元5なのでC15⊊R。導手の完全決定は未実行。

**C15の小さい加群表示。** e=E14−J14/10080とすると、V14²=−eV14+q5F15/560、V14F15=q5A16/14000、F15²=A16(e+V14)/25。従ってC15はBred[E14]上で1,V14,F15の最小三加群元を持つ。Bred[E14,F15]上ではV14は正確にモニック二次。全源の恒等式と低重さで最小性を証明した（`inv:c15-small-module`）。これらは乗法表であり、三式だけが全核を生成すると主張しない。C14のBred加群下界13をC15へ読み替えない。x=PF15=nW14/5はC14/PC14と第一根基除算環のP商に非零な平方零元を与え、一般点では消える境界の非被約部分を具体化する。

**全高さ一素点と残るS2障害。** G22=42q1E14−260q1V14+7q4q2。C14_(q1q5)=R_(q1q5)はa5=0,D16=0の一般点を、C14_(nq1G22)=R_(nq1G22)はc=0の一般点を覆う。全座標復元と有限差加群M=tM,t^N M=0から局所環の一致を証明した。有限生成整域間の有限整拡大による高さ保存を使い、C14以後の全中間環はR1と分かる。全Rはこの二局所化とC14_Pの交叉である。Z=V(P,q1q5,nq1G22)は余次元二以上である。現在は下記C*へ拡大し、より明瞭なV(n,q5)上の差加群を主対象とする。C14も第一根基除算環もF15を欠くのでS2を満たさない。

**残余二族。** c=1,b7=0でf=sx³y²+txy⁴,g=x⁸,t≠0とすると、C14_q5の像はC[t±,s²]、R_q5の像はC[t±,s]。A20=(f²,g²)_6が8302694400tsへ制限される。これは剰余上での二対一の識別不足で、評価像の同一関数体内正規化という主張ではない。次の族f=txy⁴,g=x⁸+λx⁶y²ではC14[A20]_q5の像はC[t±,λ²,λ³]。既存F32は12544t²λとなり、この尖点パラメータを回収する。F32追加後にも新たな識別不足が残る（`inv:q5-A20-F32-obstruction`）。この二族を次の候補元の検査に使う（`inv:q5-two-residual-families`）。

有限基礎環の再現には `python scripts/compute_finite_base_relations.py --output /tmp/finite-base.json --summary /tmp/finite-base-summary.json` を使う。源式から直接実行し、全84式約3.6 MBを約96秒で再生成した。A/Eの分母指数(q5,P,n)の成分最大は(11,6,14)、J14に関するr/sの(q1,q5,P,n)は(1,10,7,13)、単純な分母払いの十分な指数は(1,15,7,13)である。最後の値はPlücker関係による約分を省いた入力用の値で、最小の極次数とは区別する。重さ124で出力したQ4の式は、重さ85の短い源恒等式の−q5³/33600000倍と独立に確認した。整次数の再現は `--minimal-only --integrality14 5` で約142秒、C14加群商は `--minimal-only --module14 5` で約136秒。両方の現行コード通し実行と先行計算の全行・全還元係数の一致を確認した。U14の次数6は大きい疎行列の消去を完了しておらず未判定で、部分階数を結論に使わない。出力JSONは再生成可能なので追跡しない。

二次座標の再現は `compute_quadratic_coordinates.py` を使う。入力は `compute_even_module.py --generators-output` の源係数JSONであり、紙面のF_(k,j)はコードのF{k}_{j}と同じ規格化である。出力は元の項数に比べて大きくなるため追跡せず、必要な重さだけ再生成する。最初は `--max-weight 24` で69元・13座標復元・Dと重み・二次式・両基底の係数を確認できる。q5の付値はdelta=Σqi∂uiの次数公式から正確に求め、P,nについては多項式除算で約分する。全276係数のq5付値を独立なLaurent特殊化でも照合した。1,Y67から1,Z54への変更で線形係数の極が減っても、定数係数の極が共通分母を決める場合があり、全232元で共通q5分母は減らない。BからZ54への変更では213元で減少、18元で不変、F24_2だけ(1,0,2)から(3,0,4)へ増加する。

二次拡大Frac R/Frac S3の共役tauはC,S4,S5を保つが、Rを保たない（`inv:quadratic-involution-boundary`）。Tの正規化座標で25a5² Tr(E14) mod a5=−84a4⁴となるため、tau(E14)はa5=0で二位の極を持つ。全RをS3の二重被覆として対合付きで大域化する方針にはこの障害がある。BfinはS3と零錐形式から構成する別の有限双有理基礎環であり、この対合で不変という仮定は置かない。

### 二つの完全なchartと固定colonの現在の入力

全証明は `papers/sections/two_charts.tex`（主稿 `sec:two-chart-completion`、`sec:fixed-colon-completion`）。全q5-chartは13形式によるLaurent多項式環で、四極払い形式F32,X30,X46,Y48から全T座標を回収する。全n-chartも既存L26,T30とJの単位三角式で全S座標を回収し、13変数多項式環のn=2q1³−q4²による局所化になる。両表示の13形式は代数的独立である。A20,F32のみの案には新族の評価像C[λ²]が残り、B22=((f,g)_5,g²)_2=-1105920λが不足を検出する。

C*=C14[L26,T30,F32,X30,X46,Y48]は50指定元（最小性未主張）・最大重さ48。R=C*_n∩C*_q5、差の支持はV(n,q5)で余次元二以上である。以後のBに対しL_B=(nB:q5)/n、L_B/B=(R/B)[(n,q5)]、B=R⇔(nB:q5)=nB⇔(n,q5)正則列。固定colonの反復Bnext=B[L_B]は有限停止し、根基計算を要しない。L_B自体を環とは仮定しない。P根基反復とは入力も段階も異なる。

源の重さw、五次係数次数dに対しr=(w−4d)/3≥0ならn^rR_(w,d),q5^(r+2d)R_(w,d)⊂C*。この分母上界から各二重次数の空間を二つの有限次元分数空間の交叉で決定できる。r=0は既にC*に入り、r>0は固定colonの2r+2d−1段以内に入る。全Rの代数生成重さ136を入力すると全Rは高々89段、重さ58以下は37段以内。C*単独のq5根基除算58段も生成元ごとの回収から得る。これらは理論停止上界で、C*への全体の導手包含や全反復の実行を意味しない。

初回の実計算はw≤24でC*[F15]と一致する。差は重さ15と23の各一次元、後者はq1F15。重さ16の次元は3でRの5より小さい。全28二重次数ブロック・45源基底・90個のn/q5所属証明書を出力し、独立な二つの商射影・Fraction消去・源Dで照合した。次はX16,Y16,G17と18〜24の不足を入力へ加え、固定colonを進める。

### P根基除算の第二段階と重さ16

`inv:second-division-reduction` の縮約補題により、M=(Bred:_R P)を33まで構成すれば、第二段階のw≤24に必要な分子側の第一段階47までを全て扱える。P²f∈Bred+P·(Mの二・三因子積)という同値を使い、P²所属だけを第二段階所属の必要条件と誤読しない。

第二段階の15〜24の次元は1,4,2,4,0,4,3,8,4,12。全Rの同次元は1,5,3,7,4,11,7,15,10,22。w≤24ではB^[2]=B^[1][F15,G17]であり、G17=c·src(f,(f,g)_4)_1/3600=F17_2−q6/4。PX16=−K39/4とPG17の短式は主稿 `eq:P-X16-short`、`eq:P-G17-short`。新しい三方向はF15,G17,q1F15で、各々にP²所属証明書を持つ。この範囲ではB^[2]_w=(Bred:_R P²)_wも従うが、全次数の等式ではない。

X16=F16_1,Y16=F16_2はC15の重さ16で不足する二方向。X16は初段に入るが、Y16は二段目にも入らないため最低三段階、P導手指数N≥3である。C15[X16,Y16]の加群商の総追加次数0〜3は1,2,3,4で、最小加群数≥10、C15外の任意の重さ16形式のモニック整次数≥4。全整関係と正確な次数は未決定。源式と証明は `inv:weight16-extension` に置き、ここへ複製しない。

再現は `python scripts/compute_normalization_steps.py --second-step --max-weight 24 --output /tmp/second-step.json`。約36秒で第二段階の全表・全源基底・P²証明書、重さ16拡張を再生成する。第一段階の既定挙動を保持した。別D核によるM25〜33の全次元、別積列挙と逆順QQで第二段階の全表を独立照合した。約218秒の独立監査もPASS。大量の係数出力は再生成できるため追跡しない。

### 境界極の加群と具体的なdet形式

本文の `W3,W4,W6` と `D_W(t)=∏(1−t^d)` を使うと

\[
H_N(t)=D_{W3}(t)^{-1}-t^{28}D_{W4}(t)^{-1}+t^{86}D_{W6}(t)^{-1},
\qquad t^{156}H_N(t)=-H_R(t^{-1})+t^{-3}.
\]

`N=c^-27(ker D)_{ell=27}` は有限生成R加群であり、核計算をell=27へ変えることで次数別に計算できる。
重さ0〜27ではNとTが一致するが、全Tを使えるわけではない。
元係数を `a5=A,b7=8B,c=1`、他は零にしてから平行移動すると、Tの評価像は `C[A,AB,B²,B³]` となる。Rの正次数元は全て零に評価される。S側の評価 `z=A⁻¹,s2=B/A` より、Nの像は `A^i B^j, i+j≤27` からBだけを除いた405次元空間である。`X=t1,Y=−t4/5,Z=−t6/28,W=t9/112` による全liftは本文 `inv:boundary-explicit-family` に記す。これらはN/R_+Nで独立、Φ168倍は重さ168+i+3j、H6消失次数27−i−jの保型形式である。

重さ48までの非分解商を有理数上で計算すると、R上の次元の和558、二次元退化面への評価像303からμ_R(N)≥405+558−303=660を得る。偶数環A上では、偶数重さの非分解商276・評価像151、奇数重さの非分解商297・評価像152であり、全評価像の偶数・奇数部分196・209を補ってμ_A(N_even)≥321、μ_A(N_odd)≥354となる。全生成元数の決定ではない。Φ168 Z^12 Wの重さ249は必須で、H6の一般点で非零となる。全指標環の代数生成元数には、Rの232元とdet部分の660元から892の下界を得る。

41〜44ではdimN=1075,1212,1370,1537、R/A両積の階数1060,1198,1355,1524、非分解商15,14,15,13である。この計算には、compute_even_module.pyが出力する少なくとも重さ44までの全R生成元が必要である。45・46ではdimN=1727,1939、dimT=1764,1991、R/A両積の階数1713,1926、非分解商14,13、評価像7,6である。47・48ではdimN=2171,2424、dimT=2223,2496、R/A両積の階数2158,2412、非分解商13,12、評価像6,6である。READMEでは重さ58の全生成元JSONを入力する順序にした。
重さ28からN_kとT_kの次元が異なる。実装では源係数の二重次数(k+81,27)のD核を取り、c^27で割ってT-chartへ移す。Dの行き先は二重次数(k+81,28)である。固定ellで使う正の換算重さは、a_iに16−3i、b_jに24−3jを与える。自由核基底の全元についてD=0・両次数・Hilbert次元・chartの単射を確認し、積には実際のN_(k−w)の基底を用いる。28〜35の積はk−w≤27なので従来のT基底による独立計算と一致し、36以降ではこの単純化を使わない。非分解代表のT係数と、28以上ではc^27倍の源係数を再生成できる。

独立監査ではb7の冪とT単項式から源単項式を別に列挙し、逆列順のQQ消去で核を構成した。最小生成元ではなく全R_wの斉次基底を使って積を作り、28〜46のR/A商・全代表の係数と所属が一致した。45〜48は全Nの逆順核と全R_wの斉次基底を使う大きな積行列で独立に再計算した。47・48の階数2158・2412と非分解商13・12を確認し、全三種類の下界も一致した。Tとの取り違えを示す具体例はt1^28∉N28とF8_1 t1^28∉N36である。t1=a5/cなのでc^27 t1^28=a5^28/cは多項式でなく、cを因子に持たないF8_1を掛けても改善しない。後者をN36の基底に加えるQQ階数は574から575に増える。従って36以降の積でT28をN28として使うことはできない。

評価核の二十七の非分解類は、V10=YZ−XW、V13=YW−XZ²を用いて短く書ける（`inv:boundary-extra-explicit`）。重さ45〜48においてX^a Z^b V_d、a+6b+d=k、a+2b+p_d≤27（p10=2,p13=3）を満たすものを取ると、順に7,7,7,6類となる。全8族の指数範囲と消失次数は主原稿の表を正本とする。405元は評価像で独立であり、これら二十七類はその核を補う。Φ168倍で重さ213〜215のdet形式を各七つ、216の形式を六つ得る。

S上でV10=s6 s2/(56z²)−s10/112、V13=s6 s2²/(56z³)+(7s10 s2−s6²)/(784z)となり、極次数は2と3である。X^a Z^b V_dの正確な極次数はa+2b+p_d、Φ168倍のH6消失次数は27−a−2b−p_d。重さ213のΦ168 X²⁰Z²V13と重さ215のΦ168 X¹⁹Z³V10は、H6の一般点で非零な非分解形式である。最低重さを主張するものではない。

`M_*(Γ,det)=Φ168N`、全指標環のHilbert級数は `H_R+t^168 H_N` である。
H2ではdet形式が全重さで少なくとも1次消えるが、H6では
`h(−u)=(-1)^(k+1)h(u)` なので、奇数重さは0次消失も許される。
NのS表示ではz以外が偶数重さなので、この偶奇は自動で入る。
二次正規化の積は `Δt·N²⊂R` であり、Φ168一個だけのR加群ではない。
さらに `d²=Q(f,g)`、`deg(d)=(87,−27)`、`D(d)=0` とすると、元の係数上の二次拡大のGa⋊Gm不変式がこの正規化を与える。`Φ168=c^27 d` に規格化すれば、t1冪の部分族は `d a5^j c^(27−j)` と書ける。

全Nの具体的な有限族も指定できる。Gordan源係数q_iとcのell重さ27の単項式から零和部分を取り除き、補助重さ−27を加えると、区間[−729,11]の原始零和列になる。したがって元の因子数は739以下、c^-27倍の保型重さは27550以下で足りる。det部分は27718以下、全指標環も27750以下で生成される。係数平方根を含むグラフ消去にDubéを適用した全関係の停止上界は `bor:full-relations-effective` に記す。いずれも全係数を展開したことは意味しない。

偶数部分では `ω_A=N_even(-156)` と最小分解の双対から、N_evenのA加群生成136・関係272、det部分の生成304・関係440、全指標環の偶数部分の代数生成304・関係608を得る（`can:even-effective`）。この短い範囲をdet部分の実際の核・積計算にも用いる。

全重さについては主稿 `bor:short-cover-tor` と `bor:source-full-cover` に有限表示がある。det 部分 L=ω_R(−12) の深さ12により、八つの部分パラメータで割っても最小分解のシフトを保つ。商の次元5、局所コホモロジーの最高重さ124、残る変数の上位五つ・六つの和180・210から、P23上の生成304・一次関係334、232変数上の一次関係355を得る。全指標環では源の平方根の積をQ₀で戻すので全関係608で足りる。`scripts/determinant_generators.py` は全添字219,087,253個を数え、指定した源単項式から生成元を有理係数で展開する。重さ168〜195の全2473列について、各ブロックで射影の冪等性、元の導分核との次元一致（累計1061次元）を確認した。

### 標準加群・深さと、二chartだけを使う方法の障害

主原稿 `can:section` で、reductive模型の有効群GL2の大きな自由閉軌道部分を構成した。sourceと商の両側で補集合が余次元2以上であることを直接評価し、主束上の微分形式を反射的に延長する。標準形式の(k,lambda)は偶数側(78,−52)、全環側(75,−54)であり、Roberts同型によって `ω_A=N_even(-156)`、`ω_R=N(-156)` を得る。Nは階数1反射的加群となる。

sourceの一意分解性と主束の降下から `Cl(A)=Z`、`Cl(R)=Z`、標準類はそれぞれ−26・−27である。次数付きNakayamaを使うと、頂点でのQ-Cartier性も否定できる。偶数部分のtypeは少なくとも321、標準加群に重さ234の必須生成元がある。全環の標準加群には最低660生成元、重さ237の必須生成元があるが、非CM環の「CM type」とは呼ばない。

深さの計算にはsourceの `X°={u,vが同時には0でない}` を用いる。自由閉軌道部分の補集合はX°内で余次元3以上なのでH¹が変わらない。Čech類のlambda重さ零部分は `c/(uv)` だけで、k重さ3である。主束に沿った不変式と台の合成のspectral sequenceにより `H²_(R_+)(R)=C(-3)`、depth=2を得る。さらに1PSの欠損支持にBWBの次数を保持してi≤2を得ることから、i<13の他の局所コホモロジーは全て零と決まり、ωRの深さは12となる。Hilbert相反式は独立な整合性の確認である。証明の依存と加群上界は「奇数加群の欠損と全Rの有限停止」にまとめた。

det被覆𝒜=R⊕N(−168)=R⊕ωR(−12)では、0≤i<13の非零局所コホモロジーはH²(𝒜)=C(−3)とH¹²(𝒜)=C(−9)だけである（`can:det-cover-local-cohomology`）。有限双対 `Hom_R(𝒜,ωR)=𝒜(12)` によるquasi-Gorenstein性と、深さ2は両立する。この局所コホモロジーの帰結は、RとωRの直和および次数移動から従う。

二つのslice chartだけを貼った滑らかな空間Yでは、Jacobianは符号を除き `5z^27`、T座標の重さの和は156であり、同じ標準加群のシフトを予測する。しかしYのH¹を頂点の局所コホモロジーと同一視してはならない。Čech表示 `H¹(Y,O)=S[z^-1]/(S+T)` には重さ5の非零類 `s2²/z` があり、`T5=⟨z^-5,−5s2z^-3⟩` では消せない。正しい深さの証明は上記の大きな主束部分を用いる。

### 特殊化と正規化の候補

`a5=c=0, b7≠0` のU⊕E8境界は、Hashimoto–Ueda2022とSakaiの新稿 arXiv:2609.10669 の比較先になる。
後者の対象はsignature (2,10)であり、逆周期写像との一致はSakai自身の§7では予想である。Clingher–Malmendier–Williamsの著者公開稿Proposition 2.5はHashimoto–Ueda係数との規格化を固定した比較により共通稠密開上の一致を示している。外部原稿の主張と証明の流れを確認したが、その全係数の独立再検算はしていない。対象格子は本件と異なり、この結果を本件の全表示の証明とは扱わない。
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
順方向BB6⇢Wの不定集合は正確にBB8であり、BB6自体からの射へは延長しない。逆方向W⇢BB6は二段階変更W2上で射となる（`e8global:global-indeterminacy`、`e8global:projective-resolution`）。

領域の次元は12であり、商スタックの標準束は通常の規約でHodge重さ12とdet characterを持つ。
t-chartの正重みの和156と係数判別式の重さ336は `−156+336/2=12` を満たす。
これは整合性の確認であり、全分岐因子や正規化の証明を代用しない。

### modular stack・全グラフ・境界の現在の入力

一般の代数化とroot/canonical再構成は既知理論の帰結であり、本格子の具体的な結論は本文に証明する。新規性は未確認。主稿の [stack比較](../papers/sections/modular_stacks.tex)、[E7/E8部分](../papers/sections/modular_strata.tex)、[全内部と射影的解消](../papers/sections/e8_global_modification.tex)、[端点](../papers/sections/curve_endpoint_models.tex)、[cuspと境界](../papers/sections/boundary_modifications.tex) を正本とする。

- **群とframe。** X6はeffective、X7・X8は中心−1を含む。dual frame (λ∨)×の粗空間をGmで割るとYjとなる。kernelは点で変わるため一定群のgerbeのrigidificationとは呼ばない。全直交群とstable群、Hodge重さと半分の粗次数を区別する。
- **E8の局所式と交点。** Q6=N⊕A2(−1)、normalizerはΓ8×S3、法束はλ8∨⊗Std。Hodge kernelのS3商は(u,v)=(e2,e3)、μ2は(u,v)↦(u,−v)。H2は4u³+27v²=0、H6はv=0。同じ判別類に向けたH6法線のGramは3J−9Iで、三本は和0、四本は不可能。相異なるE8 flatsは内部で交わらず、Z8=X8×BS3は実際の閉stackである。
- **一様なplinth。** 最小E7/E8模型には正次数不変式F≠0が存在する。Hilbert–Mumfordでnullconeならf=Aℓ⁵,g=ℓ⁷mかつℓ(p)≠0となり、有限非最小点が生じる。Fを偶数化してpure-bidegree成分を取り、sl2 lowering Lからp_F=LF/((3a+4b)F)、Dp_F=1を得る。Lはb8=c²の拡大へ延長せず、B0内だけで使う。centerした負ell重さの係数とb7（E7ではa5）を用い、実際の自由なGa⋊Gm商を確保する。E8のb7=1,b6=0は行列式7、E7のa5=1,a4=0は5のétale slice。
- **全内部のgraph。** Y8⊂Y7⊂Y6のflagに対しI_m=(α^iγ^j:2i+3j≥m)。そのrepresentableなnormalized relative Projの粗空間が全M6上の正規化graphとなる。特殊E8のHodge安定化群は法線に重み−2,−3で作用するため、粗P(2,3)方向には自明。例外因子はM8×C、M7のstrict transformはM7そのもので、pへ収縮する。
- **全射影graphの二因子。** 有限なgraph正規化と標的の正規性から、上の因子の被約閉包はEbar=BB8×C、Dbar7=BB7×pである。被約交叉はBB8×p。両方向の不定集合は順方向BB8、逆方向Cである。大域的hの構成後には、W側の全被約fiberもpでBB7、Cの他の点でBB8、C外で一点と分かる。これはBB6側のcusp fiberやschemeの厚みの分類とは別である。
- **二段階の射影的W2。** pをE7半重み(1,3,4,5,6,7,8,9,10,11,13,15)で変更し、C1のprimitive valuation filtrationをE8半重み(2,5,6,8,9,11,12,14,15,18,21)で取る。t1≠0ではétale座標V_d、qではμ3同変chartを使う。bounded-weight jetsが曲線方向にtorsion-freeなのでvaluation idealが貼り合い、Rees代数は局所有限生成。W2は全例外fiberのBB8を含み、有限商特異点・Q-factorial性を持つ。
- **射の全域延長。** N=2lを十分高く可除にし、L_N=ρ2*O_W(N)(−lΔ7−lΔ8)を取る。p側のF(U)/(λ^lε^l)=κ^(−l)F_E(ε,ε³b,e)、q側のF(U)/ε^l=F_E(εA,ε³,e)は全係数で正則。第一例外因子に残る唯一のbasepointはC1との交点、高いVeroneseのR_N→R8_Nは全射なので第二例外因子全体でもbasepoint-free。従ってμ:W2→BB6とproper birational h:W2→全graphを得る。Δ8→BB8×Cは同型、Δ7→BB7はproper birational。
- **p・qとschemeの厚み。** pではfiber次元が10から11へ跳ぶため、一様なcurve weighted blowup一回では全graphにならない。qの粗germはA⁶×(A⁶/μ3)、Cのidealは高さ11に対して61最小生成元。一般E8でe4≠0の横断fiberは、C一般点で(ε²)、qでC[y,z]/(y,z)²となり長さ2・3。pの一般D7∩D8近傍ではideal(b)になる。被約fiberの記述とscheme fiberを区別する。
- **内部と境界のCartier性。** 一般E8ではD2とD6が三次接触する。μ4周期点ではA⁵×(A⁷/±1)⊃A⁵×(A⁶/±1)⊃A⁵×(A⁵/±1)、指数2・13生成元となる。BB6の一般cuspではQ2=30q_E8+3q_A2、Q6=q_A2なのでQ-Cartier比は1:27。BB7ではA1方向の三つの非零2-torsion translatesを数え、Q7,1=30q_E8+3q_A1/2、Q7,2=q_A1/2から1:57。BB6/7は非Q-factorial、BB8は全域でQ-factorial。
- **境界収縮の全例外集合と標準因子。** E7非最小曲面はF=(x−r)^4(x+4r), G=(x−r)^6(B(x−r)+b)で、正規化N7=P(1,2,3)。z=b−7Brによる像の環はC[B,z,r²,r³,zr]で、oの外で正規。Δ7内のstrict transform S7はNor Bl_(r³,b²)N7として既に正規である。これがhの全非同型部分で、BB境界×pへ全被約fiber P¹を収縮する。K_W2∼Q−156H+91Δ7+120Δ8、一般FでΔ7·F=−1,Δ8·F=1よりK_W2·F=29。K_Δ7·F=28はpositive phaseの負の九線束の次数和30とも一致する。S7のfiber cycles3F0,2F1728,Fjから特殊次数29/3,29/2を得る。K_W2はh-ampleで、全グラフの非Q-Gorenstein locusは正確にBB境界×p。証明は `e7bd:normal-transform`, `e7bd:exceptional-locus`, `e7bd:canonical`。
- **有理型模型の境界。** W内の有限(4,6) locus B14の正規化はN14=P(1,3,4,6)。f=A(x−r)⁵+a(x−r)⁴、g=(x−r)⁸+8r(x−r)⁷+b(x−r)⁶。rは56r³+6t6r+t9=0を満たすので有限。a=b=0がCへ同型に写り、その外で正規化は同型。逆周期写像のBB境界の逆像はB14\C、境界座標は[a:b]、j=1728·4a³/(4a³+27b²)。B14自体はCの一般点で非正規である。
- **実際の境界逆像と全cusp fiberの正規化。** Z∂=(π⁻¹BB境界)_redは既約三次元多様体で、J14=Nor Bl_(a³,b²)N14→Z∂は有限双有理かつ幾何学的点上で全単射。Cの外で同型であり、被約例外因子はBB境界×Cへ同型に写る。全fiberの被約台は既約曲面で、その正規化はj∉{0,1728}（∞を含む）でP(1,2,3)、j0でP(1,3,6)≅P(1,1,2)、j1728でP(1,3,4)。J14→P¹上の多重度は3,2、それ以外は被約である。`cusp:boundary-normality` によりnは全域で同型、全被約fiberも正規である。一般semitoric fiber (E⊗A2)/S3/±1=P(1,1,2)から(1,3)変更と一本の収縮でP(1,2,3)を得る既存の曲面比較は保持する。証明は `cusp:boundary-normalization`, `cusp:fibers`, `cusp:multiplicities` と `bdry:cusp-surfaces`。
- **Luna局所商と有限慣性。** F8=2a4²−5a3a5、F12=15b6²−35b5b7+56b4b8は閉軌道代表q(a,b)で少なくとも一方が非零となる正次数不変式を与える。p=(1,0), b5=0,b6=bのslice（b0ならa3=0,a4=a）を使う。法表現は零方向1、負の九重み−(1,2,2,3,3,4,4,5,6)、正方向3。E7でc0、E8でさらにa50を課す。Hodge残余群は一般μ2、j0でμ6、j1728でμ4。一般μ2はcのみ反転するので、粗E6の正重みは(1,1,2)、E7は(1,1)、E8は(1)。局所Q因子類でK_BB6=13[BB7]、K_BB7=28[BB8]は非零で、特殊点へも非Q-Gorenstein性が続く。係数模型はj∞も含むが、算術境界stackの構成を代用しない。
- **Δ7のscheme fiber。** marked-minimal条件(a5,b7)≠0の係数商はΔ7と一致し、Lunaのpositive phaseで記述できる。ab≠0では境界方向を除いてTot(⊕O_P¹(−d_i))なのでfiberは被約P¹。j0ではμ3不変単項式から一般横断Artin環K[z,y]/(z³,zy,y²)（長さ4）、j1728ではK[z]/(z²)（長さ2）を得る。Kは一般点剰余体の有限分離拡大。j0のyはS7に横断的であり、y0を課すと曲面上の多重度3に戻る。hのfiber一般点ではv2=λがΔ7を切るため同じArtin環となる。一般j（∞を含む）の全閉点は `phase:graph-local-consequences` で被約と決定した。残る追加構造は特殊二値の閉点とπのscheme fiberである。証明は `csl:positive-phase`, `csl:scheme-fiber`, `csl:h-generic-fiber`。
- **再開時の区別。** 共通BB境界P¹とCは別の曲線。stacky P(2,3)→P(1,3)のroot2、積へのkernel inertiaは粗graphには残らない。incidence環のstacky Projの境界ではCartier flagが破れるが、全保型形式環のcompactified stackの比較は独立の問題。E6→E7の全重さrestriction全射性はe7ring節で別に証明し、E7→E8の唯一の余核はC(−4)と決定した。E8制限像S8の頂点の非正規性と、正規化済みグラフの境界Z∂の性質を区別する。Z∂の導手は単位idealで、正規化欠損は零と確定した。次は境界を含む既知模型との比較を優先し、必要な範囲でweight-one座標が零になる閉点のambient fiber idealを求める。

### 補助例：Cartier指数7の周期点

主稿の指数2の例に加え、Hashimoto–Ueda模型のt42だけが非零となるK3曲面 `z²=y³+x⁷+1` は別の障害例を与える。有限ファイバーは最小、無限遠はII*で、(x,y,z)↦(ζ7x,ζ3y,−z)は位数42、dx∧dy/zへの作用は原始42乗根である。φ(42)=12とNS⊃U⊕E8からrank T=12、NS=U⊕E8を得る。N内の有理(1,1)ベクトルは零なので、Hodge characterを固定する等長変換gはim(g−1)⊂N_Q∩ω^⊥=0となり、安定化群のHodge characterは単射である。従って有限安定化群は可換で、位数42の作用のcentralizer Q(ζ42)に入る。その体のroots of unityはμ42なので全安定化群もμ42である。

S3商の法線(u,v)における重みは−2,−3。中心μ2を除いてw=v²とすると、残るμ21は法線(u,w)に重み−1,−3、十の接方向に重み(2,5,6,8,9,11,12,14,15,18)で作用する。余次元一に分岐はない。w=0の像のCartier指数は7である。実際、n倍の局所方程式を被覆へ戻すと単元×w^nでなければならず、原点でのcharacterから21が3nを割る必要がある。w^7は不変なので7で十分である。

E8 idealにはu^(21−3b)w^b (b=0,…,7)という八つの独立な最小生成元が残る。法線の重み付き次数21は最小の正の不変次数なのでこれらは分解できず、接変数を持つ項からpure normal monomialは作れない。従ってこちらもcodim2 regular immersionではない。この補助論証は主稿へ重複収録しておらず、今後の局所Cartier指数の分類に使える入力として保持する。形式証明器による検証と人間の最終確認は未実施。

## 4. 一次資料の使い方

| 一次資料 | 実際に用いる箇所・範囲 |
| --- | --- |
| Dolgachev1996、Alexeev–Engel2025v4 | 前者の格子偏極定義は修正後の定義と併読。後者の固定v4のDefinition4.1–4.2（p.6）、Theorem4.7/Corollary4.8（pp.6–8）、Definition4.9（p.8）、Proposition4.14（p.9）・4.17（p.10）、Theorem4.22（p.11）、Definition5.1/Theorem5.5（pp.12–13）、Definition5.8/Corollary5.10（p.14）を本稿の適用仮定と照合。原稿内の有理big nef類の存在とfixed small coneへの適合を分ける。 |
| Gritsenko–Hulek–Sankaran2013, Handbook of Moduli I, pp.459–526 | 著者公開の刊行本文でTheorem5.11（pp.487–488）のBB境界と、Section6.1・Definition6.4及び続く説明（pp.495–496）のKoecherを照合。Qの有理Witt指数2<12と有限指数Γを用い、整数重さの偶奇を制限しない。arXiv v2では境界定理は5.5であり、刊行版の番号と混ぜない。書誌・URLは `GHS2013Handbook`。 |
| Schütt–Shioda2010 | 楕円曲面のWeierstrass模型、Kodairaファイバー、最小性。 |
| Hashimoto–Ueda2022 | U⊕E8の場合の環、近接する係数模型。DOI10.1090/proc/15667。 |
| Nagano–Ueda2022 | *Hiroshima Math. J.* 52(1) (2022), 43–51、[DOI10.32917/h2021012](https://doi.org/10.32917/h2021012)、[arXiv:2102.09224v1](https://arxiv.org/abs/2102.09224v1)。公刊版pp.44–45の(1.6), Theorem1（arXiv版Theorem1.1）の一次本文を確認。U偏極・2U⊕2E8(−1)に対し、Sym8⊕Sym12のSL2不変式環から重さ132の元と重さ264の二次関係で全指標環を回復する。Weierstrass係数不変式と余次元一のorbifold比較は直接関連する先行手法。本稿のU⊕E6(−1)偏極、奇偶の非CM欠損、232元の最小生成族の決定とは対象・結論を区別する。具体的成果の新規性は引き続き未確認である。 |
| Gritsenko–Hulek–Sankaran2009 | Proposition3.3(i)のEichler criterion。2Uを含むこと、normと判別類を固定することが必要。指標にはTheorem1.7/Corollary1.8を用い、rank₂=14、rank₃=13とKneser条件を確認。 |
| Borcherds1998 | Theorem13.3。入力の重さ、指標、divisor、無限積。 |
| Ma2019 | Theorem1.1、Example3.13。unimodular周囲格子でtheta contractionがΘ_Kとの積になる。 |
| Baily–Borel1966 / Milne1990 | [BB出版者](https://annals.math.princeton.edu/1966/84-3/p11)、[Milne著者修正版](https://www.jmilne.org/math/xnotes/AA.pdf) Chapter II Theorem1.1・Chapter III Sections2–5。neat算術商・level作用とautomorphic bundleの代数性。一般定理の帰結として扱う。 |
| Geraschenko–Satriano2017 | [著者PDF](https://www.math.uwaterloo.ca/~msatrian/papers/bottom-up.pdf) Theorem1、printed p.6470。targetがstackの場合も含むrelative coarse射のroot/canonical分解。smooth separated tame・trivial generic inertiaの仮定をX6で確認。 |
| Abramovich–Hassett2011 / Stacks0EBJ | [AH著者PDF](https://www.math.brown.edu/bhassett/papers/projective/slcmodEMS2.pdf) Proposition2.3.10・Corollary2.4.4のuniformizing line。 [Tag0EBJ](https://stacks.math.columbia.edu/tag/0EBJ)でnormal BBの大開からのreflexive延長を確認。 |
| YuZheng2020 | [arXiv:1806.04873v2](https://arxiv.org/pdf/1806.04873v2) p.19のProposition A.5（一般有理部分空間とfull stabilizer）、A.6の有限BB延長、Appendix A.4, pp.22–23のTheorem A.10・Remark A.11の有限semitoric延長を確認。A10の含有鏡の除外を境界で補い、追加条件A.3を無確認で援用せず、一般点単射を本件で示す。A.10刊行版の頁番号は本文再確認していない。 |
| Boutot1987 / Greb2011 | Boutotの書誌・DOIを確認したが原著本文は取得できなかった。Grebの[一次本文](https://numdam.org/item/ASNSP_2011_5_10_2_413_0.pdf) Theorem4.3とRemark2.1を確認し、smooth affine sourceのreductive good quotientがrational singularities・CMとなる適用を直接照合した。 |
| Elkies2019RootLattices | [著者講義ノート](https://people.math.harvard.edu/~elkies/M272.19/sep30.pdf) pp.3–5のrank8/16 even unimodular分類。cuspの補格子分類に使用。HU Corollary3.2の境界単項式を照合し、共通BB境界P¹の被約scheme構造を確認。 |
| Looijenga2003Arrangements | [著者PDF](https://webspace.science.uu.nl/~looij101/ivarrdmj2a.pdf) §§3/5のretraction・Cartier mirrors・Stein complement、Definition6.1/Example6.4/Notation6.5、Theorem6.7、Lemma7.1、Proposition7.3、Theorem7.4、Corollary10.1。semitoric=正の鏡Projを直接証明し、Cor7.5の一次元条件は援用しない。詳しいscopeと十三本例は第1節。 |
| HerzogSbarra2002Sequentially | [著者PDF](https://people.dm.unipi.it/sbarra/pdfs/Research/Sequentially.pdf) Definition1.1のCM濾過の定義を参照する。標準graded環の比較定理は証明入力にしない。2002年、TIFR Studies16、327–340という書誌はSbarraの論文一覧・CVを確認。 |
| LooijengaSwierstra2008 | [著者PDF](https://webspace.science.uu.nl/~looij101/periodmap5a.pdf) Appendix Theorem4.4、著者版p.21。type IVの二次元交叉条件を負定値Gramで検証。書誌は出版社でも確認。 |
| AlperHallRydh2020Slice | [刊行PDF](https://annals.math.princeton.edu/wp-content/uploads/annals-v191-n3-p01-s.pdf) Theorem1.2、p.676。smooth closed point、linearly reductive stabilizer、接表現との共通étale近傍。大域閉包の同定を与える定理ではない。 |
| Bruinier2014 | Theorem1.2、Theorem4.2(ii)。2Uを含む本格子でspecial divisorを持つ形式の逆定理とintegral principal part。 |
| Wang2021 | Theorem4.3および分類。rank(E8⊕A2)=10、rank(E8⊕A1)=9はいずれも上界8を超え、多項式環ではない。 |
| Wang2019Reflective | [arXiv:1801.09590v3](https://arxiv.org/pdf/1801.09590) Remark3.7(a), p.10にE8⊕A1の重さ195の積。式(3.4)–(3.6)で主部56と鏡位数57の違いを確認。刊行書誌はIMRN2021(3),2081–2107, DOI10.1093/imrn/rnz070。Ma2019 Theorem1.1/Example3.13でtheta入力と準引き戻しを比較する。 |
| Wang2024 | Theorems4.6/5.1/6.2(b)。Jacobi積のWeyl因子、準引き戻しの指標、Coxeter条件。 |
| Wang–Williams2024公刊版 | Theorem3.5、Notation3.8、Lemma5.11、(5.9)を加法liftに使用。Theorems1.4/6.8/6.13の非自由環の表示はE8成分を除外し、本件には適用しない。 |
| Sakai2026, arXiv:2410.12907 | Theorems4.4/4.17/4.18。四次・六次のcovariantsとE8 Jacobi環。対象は本件と異なる。 |
| Sakai2026, arXiv:2609.10669 | ``5–7、AppendixA。U⊕E8の場合の具体式。本人の稿では逆周期の一致は予想。後続CMW稿と併読。 |
| Clingher–Malmendier–Williams, 著者公開D8稿 | Proposition 2.5、`2.5、Appendix G。U⊕E8の11係数とSakaiの式を規格化して比較し、共通稠密開上の逆周期同定を述べる。`5のU⊕E8⊕A2は本件の偏極格子ではない。著者サイトの52頁版を2026-11-27に確認。版番号・arXiv版との同一性は未確認。 |
| Tsuyumine1985 | Introduction、`1 Proposition Aと系、Hilbert/Siegelの結果。非CM性とVeroneseのCM性の古典的比較。本件の深さ2を直接与える定理ではない。 |
| Tsuyumine1986I | [JMSJ 38 (1986), 147–162, DOI10.2969/jmsj/03810147](https://doi.org/10.2969/jmsj/03810147)。公式PDF p.149 Theorem2を確認。一般の有界対称領域Dとneat算術群に対し、最大境界D′の階数が一つ小さく、m=dimD−dimD′が奇数≥3、または偶数≥4かつ第二境界D″がdimD″≥dimD′−2を満たすと、Baily–Borel compactificationと全Veroneseが非CM。本件の領域はdimD=12,dimD′=1でm=11、neat部分群には適用される。現在の反射を含むΓはneatでなく、この定理からRの非CM性を直接結論しない。 |
| Tsuyumine1988II | [JMSJ 40 (1988), 369–381, DOI10.2969/jmsj/04030369](https://doi.org/10.2969/jmsj/04030369)。公式PDF p.380 `7の定理と直後の式を確認。種数3 SiegelのSatake compactificationと全Veroneseが非CMで、環の深さは5。頂点に集中する重さ3の欠損と、r=1,3だけ非CMとなる本件のVeronese判定とは対象・仮定が異なる。 |
| Cayley, Ninth Memoir, Collected Papers VII | Article462, Table87, p.341。五次式の23共変式の係数次数≤18、order≤9を原典画像で確認。 |
| Olive2015, arXiv:1403.2283v5 | `5の式(5.1)、Theorem5.7。`8.4とTable10 p.40で八次式の係数次数≤12、order≤18。生成上界の外部入力。 |
| Derksen2001 | Proposition3.1 p.957（nullcone方程式から有限加群）、Proposition4.2 p.960（任意の正次数CM環の加群次数界）。本稿では正則列でのbase changeと重み付きKoszul複体の評価から、さらに強い上界を導く。 |
| Dubé1990 | Corollary8.3 p.773。非斉次のグラフイデアルに適用するため、斉次版Theorem8.2と区別する。 |
| Luna1973 | [Numdam一次本文](https://www.numdam.org/article/MSMF_1973__33__81_0.pdf)、I §2 p.84の閉軌道安定化群の還元性、III §1 pp.97–98のslice定理と滑らかな源の法表現への強étale比較。2026-11-29に本文を再確認。境界代表の閉性・法表現・incidence部分との両立は本稿で証明し、j∞に判別式非零の仮定を課さない。 |
| Bate–Herpel–Martin–Röhrle2017 | Introductionと`2.4、非閉軌道に対するHilbert–Mumfordの1PS極限。 |
| Van den Bergh1991 | *Cohen–Macaulayness of modules of covariants*, Invent. Math.106 (1991),389–409, DOI10.1007/BF01243917。[著者公開稿](https://cantate.be/site/stanley.pdf)のstrongly critical定義、Theorem1.3(1)とstable pointの仮定をLおよび混合A_1,A_2のMCM性に使う。A_1,A_2では純源の安定点を1PS次元評価で確認し、双対指標U*と(Sym²U)*の重さを端点表示で検査した。M0の指標det⁻¹にはTheorem5.2.1、Lemmas6.2・6.4・6.6、Corollary6.8とその証明を使う。補助次数の保存・i≤dλと16符号型から全中間局所コホモロジーを決める部分は、本研究で構成を追った帰結。MのCM性を主張する適用ではない。 |
| Stacks Project | 034O・0AFU（Nagataの一意分解判定）、0335（有限型C環のNagata性）、0307（整閉包と局所化）、0AWE・0DW3（標準加群の反射性・双対化加群）、0AX0・0AX1（有限射の双対）、0AVY（深さと局所コホモロジー）、0952（台の合成）、090V（AB）、0AAK（局所双対；最終syzygyにはČech複体の次数付き形を使用）、0B5A・0AWS（CM双対複体の集中）、0621・062F（Koszul複体・正則列）、0BUS（CM加群に埋め込まれた素点がない）、00LD（零因子と随伴素点の和集合）。最後の二箇所も一次資料で確認した。 |

追加の一次入力は、Katz–Morrison1992 Theorem1とTables2–3（同変同時解消、E7の不変式次数、根曲線の変形超平面）、Looijenga1975 §4 Theorem4.3（ADEの局所周期同型）、Lehn–Namikawa–Sorger2012 Proposition6.1の証明とProposition7.1（ADEのperiod/Poisson変形の同型）である。Schütt–ShiodaのTheorem6.3、Lemma11.2、Proposition11.4を、H6上でMordell–WeilによるPicard跳躍があっても楕円反転がQ上で−s_vとなる証明に用いる。
GHS2007 Proposition1.2、Theorem3.1、式(10)–(11)を体積に、Hochster–Roberts1974 Main Theorem p.115を偶数部分のCM性に用いた。

境界での環の拡張は、Kaliman–Zaidenberg, *Transformation Groups* 4 (1999), 53–95, DOI [10.1007/BF01236662](https://doi.org/10.1007/BF01236662), [arXiv:math/9801076v2](https://arxiv.org/html/math/9801076v2) のDefinition 1.1で定義されるA[I/f]型のaffine modificationである。原文の定義と著者側機関の書誌を確認した。本稿では具体的な係数環での源形式・全関係・有限性の成立領域を求めており、一般のmodification理論を新規結果とはしない。S3のCM性に用いるHochster–Robertsは1974年論文p.115のMain Theoremで、複素数体上のSL2がlinearly reductive、一般2×8係数環が正則Noether環という仮定を満たす。

AOV, *Tame stacks in positive characteristic*, Ann. Inst. Fourier 58(4) (2008), 1057–1091, [DOI10.5802/aif.2378](https://doi.org/10.5802/aif.2378)、[刊行版PDF](https://www.numdam.org/article/AIF_2008__58_4_1057_0.pdf) pp.1077–1078のDefinition3.1・Theorem3.2・Corollary3.3を確認した。有限群不変式の完全性とcoarseへのideal/基底進位商の降下に用いる。[2014 corrigendum](https://www.numdam.org/article/AIF_2014__64_3_945_0.pdf) pp.945–946も確認し、非被約な群schemeのLie代数による証明の修正であることを区別する。本稿の複素数体上の有限μr商には影響しない。形式函数は [Stacks02OC](https://stacks.math.columbia.edu/tag/02OC)、Artin–Reesは [00IN](https://stacks.math.columbia.edu/tag/00IN) の一次本文を確認した。一般的な消滅・下降原理を新しい一般理論として主張しない。

[Stacks, Tag 031S](https://stacks.math.columbia.edu/tag/031S) のNoether環に対するSerre正規性判定と、[Tag 031T](https://stacks.math.columbia.edu/tag/031T) の正規Noether整域の高さ一局所環交叉表示を一次資料で確認した。C14がR1かつ非S2であること、三局所化の交叉がRになることへ適用する。

Greuel–Laplagne–Seelisch, *Normalization of rings*, Journal of Symbolic Computation 45 (2010), 887–901, DOI [10.1016/j.jsc.2010.04.002](https://doi.org/10.1016/j.jsc.2010.04.002), [arXiv:0904.3561v3](https://arxiv.org/abs/0904.3561) の原文を確認した。Proposition 2.2はNoether被約環と根基test idealのGrauert–Remmert判定、Definition 2.3はtest pair、Lemma 3.1はEnd(J)=p^-1(pJ:J)の同定である。本環では有限双有理性とBred_P=R_PによりJ=rad(PBred)、p=Pが三仮定を満たす。反復算法自体は既知であり、本稿で与えるのは具体的な入力環・境界の選択と適用の証明である。

標準因子のh-amplenessには、[Stacks 0B5V](https://stacks.math.columbia.edu/tag/0B5V)のfinite surjective射によるampleness判定と、[Stacks 0D2S](https://stacks.math.columbia.edu/tag/0D2S)のproper射のfiberwise amplenessを適用する。両一次本文を2026-11-29に確認した。

完全な書誌・識別子は [references.bib](../papers/references.bib)。外部論文PDFはrepoへ収録しない。

## 5. 計算・組版の確認範囲

確認日：2026-11-30。以下は現行入力に結び付いた検証範囲であり、作業履歴ではない。全ての計算を公表整理のたびに再実行しているわけではない。実行手順は [scripts/README.md](../scripts/README.md) に集約する。

### E7の全環・関係・det加群とE8制限の確認範囲

全重さの係数制限、還元群表示、BBの高Veronese制限から正規性による全次数回復を独立AI担当でも点検した。標準加群の証明では、有効GL2作用の自由閉軌道の主部分と余次元評価、微分形式の降下、MCM制限核J7の双対完全列、八元正則列、生成上界136、153変数から69変数へのgraph代入、全関係上界166、border行列式の全核性を本文に沿って独立に論理点検した。全det加群の正規化による同定とGorenstein性についても、別担当間で全次数の論証、積によるpairing、次数シフト83・72・11を照合した。有限checkerの数値出力をこれらの一般証明の代わりには用いていない。

`verify_e7_generators.py` による現行入力の確認では、129個の制限のD7不変性と重さ、46以下の全二重次数でのQQ階数と独立なsl2文字次元を照合し、69最小元を認証した。60省略恒等式と重さ28の最初の二関係（合計62恒等式）を厳密に再展開した。重さ28未満に関係がないことも文字次元と多項式環の単項式数の比較で確認した。入力は `certificates/inputs/generators.json.gz`（SHA256 `42d9f34f837306d778f4fdd8a36e69d5e74cf9d49ba1cd08652d6c4e69089604`）。全次数性はAの偶数153生成定理とCの制限定理を入力とし、奇数全生成を使わない。2026-11-30にもこの69元計算を再実行して全PASSした（約2秒）。既存の大規模全生成checkerの再実行ではない。

153族の内訳は `certificates/inputs/even-module.json.gz`（圧縮SHA256 `7af4c5ecd19f4d6e1064615abc3f74cf8e51047d304d34b86dc56bb19391ce43`）と上の源入力に結び付けて確認した。圧縮・展開hashをmanifestと照合し、`generator_table_binding` による232個の名前と係数の結合、153代表語の整数多項式への復元、D不変性・重さを検査した。単元語129個が源の偶数名と一対一に一致し、残24語は二奇数元の積で、b8=c²を因子に持つ。全生成を保証する395成分の階数証明書や214加群生成族の再実行とは区別する。

`compute_e7_relations.py --max-weight 54` の2026-11-30の再実行でも、各二重次数の全評価核、下位関係の積のQQ階数、最小商を計算した。合計735最小関係と全核基底2452本を得て、全2452本を源係数へ独立に再展開し、各評価像の次元をsl2文字公式と比較した。2026-11-29の独立再実行では全JSONの一致も確認している。既定の結果ファイルは `build/e7/relations-w54.json.gz`、今回の計測は約67秒・最大208.7MiBである。出力は重さ・二重次数・評価階数・核次元・下位倍の階数・最小数と全係数を含み、容易に再生成できるため追跡不要。54より上の評価行列や166までの行列式を全展開したという意味ではない。

2026-11-29に `compute_e7_semicharacter_relations.py` のC1・重さ56までを独立に二実行し、全JSONの一致を確認した（SHA256 `de1bea5bd833f0e459fb5a48461a3fd4a3c7c9b1bcdd8ba5942319ab1ae80855`）。最小116式、全核基底2312本の14係数変数への展開恒等式、各R7係数基底とC1評価像のsl2文字次元、下位倍のQQ階数を照合した。116式の線形部分には重さごと20個の非零整数minorがあり、別経路の最小性検算となる。最大自由成分931列、最大二重次数ブロック361列、約34秒・94MiB。出力は再生成可能なので非追跡とする。C28の係数重さ144までの直接QQ計算もK1のshift和の予測と一致したが、全3248式を個別に展開したわけではない。

全次数の116列の全核性・m/m²による最小性、K_hのsplit完全列と直和分解、C_+の117相対関係、13次元正規CM模型、det3248最小関係、全指標環の三部分表示・1653積の最小性・sharp510を本文に証明し、別のAI担当間でも独立に論理点検した。47個の制限零元が制限核idealを生成するという不要な仮定を使わず、R[u]での変数消去により全核を求める。source69変数の全表示を係数から回復できる理論と、未実施の1653積の疎な全展開を区別する。形式証明器・人間の最終監査・新規性の確定は未実施である。

2026-11-29に改訂した `verify_e7_determinant.py` を実行しPASSした。分母消去用Hと正ell形式Kの導分不変性・二重重さ、全57個の係数多項式、K²恒等式、二次零の評価商の57×57小行列式7^28、係数/det/canonicalの重さ、det重さ195〜225の16個のHilbert係数を厳密に検算した。最低195・197の各一次元性も独立な単項式計数で確認した。全生成数57は本文の全h完全列と最小性による。type57、N7の126生成、a(R7)=−184、a(N7)=11は既証の標準加群・双対性・69生成定理を追加入力とし、数値出力を独立な機械証明とは扱わない。

同日に `verify_e7_e8_restriction.py` を実行しPASSした。11個のslice座標の多項式性・D8不変性・Hodge重さ・ell重さ・slice評価を確認し、重さ100以下の全234二重次数で制限の次元差と自由多項式環のHilbert係数を照合した。唯一の余核は重さ4・二重次数(1,0)の一次元である。22生成元の半群原子性と、121関係の各細分次数に互いに素な二単項式だけがあることも列挙検算した。全次数の上昇作用素による持ち上げ、局所slice生成元の大域性、正規性による全保型形式環との同定、一意正規形による全核性、導手・depth・Projの議論は独立担当でも論理点検した。100以下の一致から全次数を推測したものではない。

同日に `verify_e8_discriminant_tower.py` を独立に実行しPASSした。普遍次数を保持したSylvester determinantの符号、実際の次数(5,7)→(4,7)の3例で−729b7、b7²の正確な次数と先頭係数、E8根240本・theta定数504・入力のq係数73764を確認した。h=1,…,28の半不変Hilbert再帰を係数重さ196まで独立に照合し、57元の準引き戻し重さ252/256も検算した。全hの持ち上げ完全列・2h+1最小性・二次零商・Hilbert公式は独立AI担当間で論理点検した。形式証明器は用いていない。

補助的に、係数重さ160以下の169二重次数では、直接D核のQQ計算と平行移動sliceによるQQ計算を照合し、核次元・分解可能部分の階数・最小数が一致した。直接法は2513本のD恒等式と2466本の分解恒等式を検算し、この範囲の最小類は47個であった。全57生成の証明はこの有限範囲の外挿に依存せず、現行の再現資産には短い明示検算器を残す。

`verify_e7_discriminant.py` による既存の確認範囲も保持する。E8根240本のE7/E6への射影、126/72/56、重さ195・鏡位数57・Weyl座標31/30を標準ライブラリの厳密整数・有理数演算で確認し、Sylvester determinantと座標交換で普遍判別式の次数低下を二例、E8増強上の非消失を一例で確認した。多項式の割切れ・既約性、全関係ideal、Borcherds積・周期比較の一般証明は本文にあり、有限例の検算と区別する。新規性の確定、人間の最終確認、形式証明、公表承認は未実施。

### modular stack・粗空間・双有理模型の確認範囲

有限neat levelによる代数化、dual frameとsection ringの比較、E7/E8のnormalizer・三鏡交差のGram証明、tame invariantsを使う内部閉埋め込みを論理点検した。root/canonical定理の仮定とLooijengaの一次本文を照合した。`verify_modular_strata.py` と `verify_modular_blowup.py` は実行して全項目PASS。十二座標の恒等式、群の位数12/6、鏡3本、基本不変式とJacobi重みを確認した。代数化・Torelli・大域コンパクト化をスクリプトで確認したものではない。全稿の人間による最終確認・形式証明器による検証は未実施である。

BB閉像の正規性、有限延長の適用、μ4周期点の存在、Cartier指数・ideal生成数、Hilbert–Mumfordの両方向、q1 sliceと二方向のweighted blowupを論理点検し、BBと局所商・E8 graphの証明を別担当でも照合した。`verify_variety_local_models.py` はE8整数基底・Gram保存・J²=−I・character・7/6/13単項式を検算してPASS。`verify_e8_birational.py` は13標的多項式、二つのtorus characters、例外方向、11個の逆側法線式、Dp=1、行列式7を検算してPASS。既存の `verify_modular_strata.py` と `verify_modular_blowup.py` も再実行してPASSした。これらはperiod理論・GIT・graphの正規性を機械的に証明するものではない。

全E8のHilbert–Mumford非消失とplinth自由商、valuation idealの貼り合わせ、二段階W2上の正則形式の例外次数、全例外fiberでのbasepoint-freeness、正規化graphへの因子化は本文を点検し、別担当でも相互照合した。Looijenga Proposition 3.4の一次本文を確認し、比27/57とprimitive線形形式の正規化を照合した。`verify_curve_endpoints.py` と `verify_boundary_cartier.py` はv0.37の入力を独立に実行して全項目PASSした。前者は二段階の厳密恒等式・qの61生成元とfiber ideal、後者は根の二乗和・E7 parity類・境界三次式とtoric linkを検算する。一般定理・代数化・グラフの正規性の形式証明ではない。

E7非最小曲面の正規化、二つのRees chartによるstrict transformの正規性、全収縮fiber、標準因子の次数を論理点検した。全境界逆像の有限正規化と二torus表示、特殊fiberの正規化・多重度、Luna閉軌道・法表現・positive phase・Artin長さ4/2は別担当でも照合した。Luna III §1 pp.97–98、HU Proposition3.1/Corollary3.2、Stacks0B5V/0D2Sの一次本文を確認した。`verify_e7_boundary_contraction.py` と `verify_cusp_local_models.py` は2026-11-29に独立実行してPASSした。前者は係数・filtered chart・重み和、後者は不変式・法表現の重み・有限群の不変単項式を検算する。幾何学的なLuna適用・全グラフの像の正規性を計算だけで証明するものではない。

既存四本の局所checkerのPASSはv0.36時のものである。以下の大規模な全生成checker、18入力hash、既存係数環の検算状態はv0.33で確認された現行資産の保証であり、今回の分割時に全て再実行したとはしない。

周期比較はAlexeev–Engel arXiv v4のsmall cone・一意性・標識変更群と、Katz–Morrison・Looijenga・Lehn–Namikawa–Sorgerの適用箇所を照合した。全境界比較ではYu–Zheng arXiv v2のProposition A.6とHU arXiv v2のIntroduction・§3を確認した。これらの版を用いた確認を、刊行版本文の再確認まで実施したという意味にはしない。

境界正規性の証明では、p以外の二つのRees chartに加え、p上の二段階lift、余接空間、properな標的縮小、nested regular immersion、特殊jの有限群、canonical stackの貼合せ、二つのHodge gauge、scheme theoretic zero sectionを重点点検し、別担当でも独立照合した。graded kernelと対称積filtration、Artin–Rees、tameなideal/進位商の降下、通常の形式函数定理までの新しい依存鎖を確認した。全jの入力から構造層の高次像を消して全グラフの有理特異点を得る追加証明は、W2全域の有限商chartとhの全fiberの既存記述を確認した上で、消滅からLerayによる有理特異点性まで別担当でも独立に点検した。既存h・Luna・J14の全証明を最初から再証明したとは扱わない。

`verify_cusp_local_models.py` の統合版を2026-11-29に実行し、10項目全てPASSした。係数の全重み下界、p以外のcotangent定数84・−10/3、p上のRees定数5/196、特殊点のJacobian、stabilizer gcd、零切断の厳密式、Hodge gaugeをQQ上で確認する。形式函数・tame下降・全域の正規性や有理特異点の形式検証ではない。Greb2011、AOV2008と2014訂正、GS2017のcanonical stack、Stacks00IN/02OC/02V7は一次本文を確認した。内部arrangement比較も原典の有限level・領域側blowup・収縮と、不変Rees代数の貼合せを照合した。

### 新しい境界模型とHKL比較の確認範囲

2026-11-29に `verify_boundary_canonical_models.py` と `verify_hkl_transverse_models.py` を実行し、全exact assertionが通過した。前者は三gauge、Cox support・wall、因子類・有限characters、正のE6/E7模型の全非自明な群元のageを確認する。後者は埋込変形の有理数行列と独立なJacobian基底の二経路で接表現を求め、完全自己同型群・明示部分族・端点μ3を照合する。SymPyは1.14.0。これらは有限な代数計算で、Luna・Torelli・AHRや大域正規化の形式証明ではない。

canonical modificationsの証明と原典GHS Cor2.16・Morrison–Stevens Theorem2.3(iii)、semitoricのsupport次元・誘導closure・Stein性・相対ample性、全arrangement同定の三鏡ideal・次元上界・有限商下降・valuation Proj、HKLの変形範疇・完全群・接表現・正規化graphの有限性を別担当AIでも点検した。semitoricの有限性では既約fiber、Hodge冪の共通指数、有限pullbackの支配成分を明記した。人間の最終査読、形式証明器、全稿の全証明の再監査は未実施である。

### 既存の係数環・公表準備部分の確認範囲

| 区分 | 実施した確認 | 限界 |
| --- | --- | --- |
| 記号・数学的論理 | stable/full、H2/H6、small coneからの周期比較、Borcherds主部、局所コホモロジーの添字、双対性、Buchsbaum・Veronese、行列式の切断と全核性を重点点検 | 全原稿を形式証明器で検証したものではない |
| 一次文献 | Alexeev–Engelのsmall cone、GHSの指標条件、Bruinierの整数主部、Van den Berghのスペクトル系列、Wang・Tsuyumine・Nagano–Ueda・CMW等の適用範囲を確認 | 全引用文献の全証明や全係数を独立再計算してはいない |
| 入力の整合性 | 18圧縮入力の展開前後SHA256、41入力参照、18生成元bindingが一致 | hash一致は数学的な階数証明と異なる |
| 全生成の独立checker | 偶数は定数込み395成分87128次元、奇数は高297成分80282次元。全QQモデルを再構築し、保存語と整数minorを全域で再検算してPASS | 低奇数1211語は実商1232次元の全基底ではない。最小性には既存58以下のQQ非分解性を併用 |
| 構造の算術 | Borcherds、H6局所模型、体積、canonical shift、奇数上界、商の補正、Hilbert40以下、三留数の全有理恒等式を再検算してPASS | 一般の解析・GIT・局所双対性の証明は原稿による |
| 行列式表示 | 添字数41,885,662,469、det候補219,087,253を再計算。重さ28の(4,4)ブロックで28単項式・階数27・核1と源射影をQQで検算 | 168以下の全式の展開ではない。全核性は原稿の帰納法と次数上界による |

偶数の再検算は280モデル・220個のQQ代数・8112座標、奇数は264モデル・204個のQQ代数・7920座標を用いた。所要時間はこの環境でそれぞれ約438秒・426秒。Python 3.12.14、SymPy 1.14.0、NumPy 2.5.5、python-flint 0.9.0を使用した。checkerの有理モデル構築は生成器と共有するが、保存された有理認証も再検査し、語・minorの最終検算は整数で行う。

全5356奇数積、P23の214最小加群生成族、純八次の全表示、混合一次の210自由基底の各個別checkerは、この公表整理では再実行していない。これらはv0.33で入力hashの整合性を確認し、下記の既存の検証状態を保持した。`source_determinants --verify-through 40` と `determinant_generators --verify-through 195` も今回は未再実行である。

分割前のinvariants本文は、空白・コメントを除く連結内容の一致を確認し、144ラベル・67証明を全て保持した。主原稿の冗長な結果紹介を序論の三つの主定理へ置き換え、証明本文と具体例は各節へ残した。

### 保存済み計算資産の検証状態

全中間局所コホモロジーの決定に使うVan den Berghの原文を確認し、1PSスペクトル系列の補助次数・コホモロジー指数と16符号型の整数条件を独立に点検した。canonical dualの深さ12、二重双対三角、hyper-Torの次数、Koszul尾部、M135/165/271とR136/272、導手45/58/89とC*単独の反復58/89も相互点検した。主稿の証明、整数算術の検算、形式証明器による証明は別であり、形式証明器は未使用である。

直接生成の全有限判定と独立整数検算は完了した。偶数は全395成分87128次元、奇数は高297成分80282次元と低像1211語を含む全372行81493語を検査し、全モデルhash・独立character次元・全minorが一致した。偶数の七式QQ所属も確認した。別経路では偶数四式96の216ブロック・51894語、奇数四式87の169ブロック・26170語、偶数七式96の15507次元・理想36388次元、奇数七式59〜87の7939次元を独立検算済み。偶数十一式96の6107次元は生成処理内で全段階を確認し、奇数十一式59〜87の3433次元は全94 source minor・15 quotient minor・60段階を独立検算済みである。全Rに対する各重さの全関係・syzygyの明示計算は58以下に限る。全5356奇数積のQQ表示と元15変数の独立整数恒等式検査、純八次全環の全代数表示は完了した。混合一次の具体的自由基底・全最小Betti数と全関係の生成上界130も得た。数学的論証、コード監査、生成処理内の検算、独立実装の確認を区別する。

- `scripts/compute_invariants.py --max-weight 40`：有理数上の全核、積空間、関係空間。重さ40までの219生成元と、関係空間を低次関係の変数倍で割った644最小関係を確認。
- `scripts/verify_hilbert.py`：sl2文字による独立の次数別次元確認。核のコードを再利用しない。
- `scripts/verify_hilbert_rational.py`：三留数の簡約、既約分子分母の次数290/287、13位極、無限遠の多項式部分、独立文字計算との重さ40までの一致を厳密確認。標準加群の初項とNの有理式相反恒等式も検算する。
- `scripts/verify_volume.py`：行列式3、mod 2/mod 3の階数、mod 2二次形式の非分裂型、一般化Bernoulli数、Hirzebruch–Mumford体積とHilbert主要項の一致を厳密確認。
- `scripts/verify_parity_completion.py`：源恒等式・D不変性・互いに素性、23式二重次数、136/138/29/34と45/58/89、七式商395次数・総次元87128、十一式商16958を再計算。独立単項式DPとHilbert有理式を照合。過去の係数JSONは不要。
- `scripts/verify_odd_bounds.py`：17変数の重みから26半直線・30非零符号型・Weyl対称を除く16型を再列挙し、境界の零重みを含む指数条件、残る5単項式候補、BWB四場合の補正とQ=Gでのi≤2、M/Jと全Rの次数上界、rank F11=1144066を整数で検算した。2026-11-29のv0.39で全検査PASS。独立した一時実装でも同じ符号型と五候補を確認し、恒久資産は既存checker一つに統合した。外部スペクトル系列の適用、補助次数・コホモロジー指数の保存、双対三角とhyper-Torは本文の論証を独立に点検しており、スクリプトだけで機械証明したものではない。
- `scripts/verify_source_quotient.py`：七式の全微分定義、四式QQ Gröbner基底11本の所属証明書と全55 S対、mod32003比較、明示D右逆の六例を入力JSONなしで検算。四式の源正則性には初期単項式の最小変数coverを調べ、六つのτijのD閉性・次数・源正規形での消失も確認した。τijのN4内の非零性と基底性は主稿の二つのKoszul connecting写像の論証による。約5.3秒、全PASS。
- `scripts/compute_even_quotient.py` と `scripts/verify_even_quotient.py`：重さ96までの四式商を153候補の語で構成し、全216非定数ブロック・51894列のQQ独立性を有限体小行列式で証明した。保存済み全語の再生を含むnative計算は約2208秒、別のtuple正規形とNumPyによる全小行列式の独立検算は約523秒。
- `scripts/compute_seven_quotient.py`：四式商からJ14,J16,T22の積を除く。96以下で理想次元36388、定数込み商次元15507の全216ブロックの階数が理論値に達した。保存済み四式pivotへの忠実な射影を用いるnative実装で約723秒。88以下では全源座標による基底語・理想積との一致も確認した。`verify_seven_quotient.py` はPython正規形とNumPy消去で、理想基底と商代表を合わせた小行列式を別に検査する。96以下の全216拡大小行列式が非零であり、独立検算は約621秒で完了した。現行の基底語・pivotと不可欠な入力だけを `certificates/` に保持し、その他の再生成可能な係数出力は追跡しない。
- `scripts/compute_eleven_quotient.py`：96以下の全七式商基底・理想行を再計算し、四つの乗法を正確な有限体座標に移した。全段階の階数が理論値に達し、十一式商の次元は6107。射影を用いたnative実装で約409秒。72以下では全乗法列・理想積・基底語・pivotがPython実装と一致した。96全体の別checkerによる再検査は未実行である。
- `scripts/compute_odd_quotient.py` と `scripts/verify_odd_quotient.py`：87以下の169ブロック・26170列を生成し、元のc源からの候補再構成・別のtuple正規形・NumPy小行列式で全列を独立に検証した。59〜87の全94非零ブロック・24043次元で理論値に達した。全語再生を含むnative生成約1623秒、独立検算約178秒。
- `scripts/verify_odd_quotient_dimensions.py`：単項式DP、Gaussian二項係数、既知の有理Hilbert級数を比較し、Koszul補正、奇数七式商・十一式商、Buchsbaum不変量66・1・67の全整数計算を確認した。
- `scripts/verify_charts.py`：13個の変換係数、重さ、逆変換を記号的に確認。判別式変換は理論の指数120/22/54と一つの有理特殊化を確認。遷移Jacobian `5z^27`、I2/型IIの例の平方因子の不在、局所型II判別式の重複3も確認。普遍判別式の全係数展開は行っていない。
- `scripts/verify_borcherds.py`：E8の240根と射影数72、6、6×27、A2 theta/Serre微分の初期係数、積のWeyl指数31/30を厳密計算。
- `scripts/verify_small_cone.py`：以下のGram行列・内積・正錐内部点を有理数で確認。
- `scripts/verify_h6_local.py`：Jacobian加群の行列式と[t^4]非零の代数、E7/E6の行列式・原始補格子・指数3・根126本・normalizer・重みを厳密確認。解析的同時解消や局所周期定理を機械証明したものではない。
- `scripts/verify_boundary_fiber.py`：二次元評価のchart恒等式、全405単項式liftと極次数・偶奇を確認。
- `scripts/compute_boundary_module.py`：使用するR生成元のD・次数・使用範囲での全生成を再検証し、重さ48までのNの非分解商をQQで計算した。28以降のD核全基底の所属と積、T係数・源係数の代表を確認した。45〜48の評価核二十七類をQQの基底変換、rho=0、S上の極次数とc^27倍の多項式性で確認した。別列挙・全R_wの斉次基底の積による独立確認も48まで終了し、47・48の階数2158・2412、商13・12と、全三種類の生成元下界660・321・354が一致した。
- `scripts/verify_bounded_presentation.py`：別のT-chart上で、重さ40までの全積の階数と675個の全関係空間基底の恒等式・全核性、644個の最小関係の補空間性を再検証した。
- `scripts/verify_nullcone.py`：八次8元の選択、二chartのGröbner基底、冪の所属、mixed式の特殊化と六つの反例、八式の四つの先行層と九式・十式の六層の制限式、C0の独立制限、C1のJacobian、低重さ半群の障害をQQで再検算。代替23式の二chartのGröbner基底と冪所属、新しい三次元成分の四原像・係数・両次数、42・44・46の消失も確認する。全検査が成功し、出力は131項目である。十一元目の三項固定式の全六層制限、第三層の原始性・次数を保つ特殊化・分母とmod11のBézout恒等式、第五層の素イデアル上の非零評価も再現する。23式・重さ和518、八元・九元・十元の正則列による136/166/272の数値を再現する。零点集合・CM・最小分解の論証は本文で別に行う。
- `scripts/verify_finite_base.py`：縮小した零錐式の二chartのGröbner基底・冪所属、混合式の正常形、16個の省略反例、全源係数でのp57恒等式をQQで確認する。Bredの有限性は本文の零錐論証と合わせて使う。
- `scripts/compute_finite_base_relations.py`：Bred/Bfinの42/46最小元を全下位積のQQ階数で決め、逆順の疎消去でも照合する。元23式と重さ30の和の二次座標、Bredの15形式のJ14に関する一次係数を再生成する。全84多項式の出力・逆代入・斉次重さとG134の規格化をQQで確認する。optional `--integrality14 5 --module14 5` は重さ14の恒等式、モニック整次数の下界と二元拡大の加群商を検証する。入力に重い58次核JSONは不要。出力は再生成可能なのでGitでは追跡しない。別の全候補列挙・係数次数で分割しない行列でも全25重さの階数差42/46を照合した。
- `scripts/compute_even_module.py`：0〜56の全R核・積、全偶数重さのAと元23式上の加群商は再開なしの通し計算を確認済み。57・58は同じ全232生成元表に結び付けて再開し、R232・A153・加群商210次元を得た。全232源係数は不変。新二重さの全10ブロックを、別列挙・独立D・逆順QQ核で照合した。q58の次数1ブロックを全T係数263行で別に確認し、全積342列の階数176、イデアル290列の階数171、五代表を加えた階数176を得た。五代表のA内の分解も確認した。関係は別コードで計算する。
- `scripts/extend_presentation.py`：40以下の入力関係・最小性を全て再検証し、41〜58の全関係と最小関係を再構成した。58までの全関係47339本、最小11973個。57・58では全関係7055・8895、下位階数6129・7983、最小926・912となる。一次syzygyの全係数基底・下位倍の像・最小商は標準順で58まで直接再生成し、全係数の恒等式・復元を確認した。58の全核次元4275は12258列と像の階数7983の差から確定し、独立な下位倍の339列・階数338から最小数3937を得る。57の全核は3126、下位184、最小2942であり、全58までの累計は全核14585・最小13884となる。56までの標準順・逆順QQ全核照合に加え、58までの通し出力と既存56までの係数表をstream比較した。全232生成元・31389全関係・10135最小関係・7184全一次syzygy・7005最小代表が、実行時間を除く全係数・順序で一致した。全係数JSONの逐次書出しと完成ファイルへの置換まで正常終了した。入力SHAと実際の再検証範囲を出力する。
- `scripts/verify_scroll.py`：八元のD不変性・重み、Jacobian、10小行列式のGröbner基底、初期単項式イデアルからのHilbert級数、三syzygyを厳密検算。八元部分環の43〜46のsyzygyはQQ係数行列で1,2,3,4次元と確認し、全Rの1,2,8,20と区別する。核全体の表示は本文の標準形の証明による。
- `scripts/verify_canonical.py`：全1PSの有限重みchamber、有限巡回固定群の次元、標準指標と次数シフトを有理数で検算した。GITの外部定理や局所コホモロジー論証の機械証明ではない。
- `scripts/verify_normalization_charts.py`：q1q5上の13座標とA5=0の12座標、c境界の三角復元、二残余族の全28+15形式、F15の短い恒等式をQQで検算する。全ての入力はrepo内源式から再構成。局所一致とR1・交叉の幾何学的証明は本文を正本とする。
- `scripts/compute_normalization_steps.py`：第一根基除算環を既定で重さ24まで再構成し、P倍証明書と源D核、全階数の独立な逆順消去を照合する。初回End(J0)との違い、PF15の非所属とP²F15の所属も確認。約4秒。全根基生成系や全正規化を計算したものではない。
- `scripts/verify_plucker.py`：十元・十五元・二十八元のD不変性・重み・全Plücker恒等式とJacobian、低次のsyzygy・最小性を検算する。二十八元では全slice復元、正確な二次拡大、重さ60のh上のF32による表示、q1も逆にしたE14表示、非有限性の族を確認する。大域的にはG134の平方類・contentとmod nの既約性証明書、q5=0での非零点、Y67/Z54の源式・D・次数・slice恒等式、S4の非有限族を確認した。通常実行と `--invariants` の両経路で全PASSし、追加前の全ネストキー・値を保持した。一般の標準単項式・UFD・整閉包の証明は主原稿を正本とする。`--invariants` 経路の低次関係の完全性は既検証の重さ40の入力に依存し、全てを再計算するとはしていない。
- `scripts/verify_boundary_models.py`：源の因数分解、V14/W22/T30/L26のDと重み・恒等式、scrollの三式、局所二式、Theta58の単首式、J14の二次係数を検算する。全P-chartのD上の単首二次式、Q4/J14のXi38式、係数イデアル、四形式のBézout恒等式とUpsilon42の大域復元式もQQで確認する。旧キーはscopeの確定状態の更新を除き保持した。S-sliceでの導出とは別に元15源変数で大域式を検算した。全核・正規化・導手・有限性の証明は本文に記す。
- `scripts/compute_quadratic_coordinates.py`：重さ24以下69元の全源式、復元13座標、D・両次数、1,Bと1,Z54の係数をQQで検算。源生成元の出力と付値のプロフィールを分け、全係数は再生成する。同じ算術本体で全232元を処理し、復元・重さ・基底変更を確認した。全入力のDと二重次数、実装本体のAST一致を別に確認し、69元の全係数も一致した。全232元のうちK内は18元、最大分子はF46_1のZ54定数係数5639項である。実行約18.3分、全係数約18 MB。この二次座標計算自体は全Rの生成性の証明ではない。
- 数学的証明は主原稿と下節に記載。周期比較は解析・代数幾何の論証として点検した。標準加群・類群・深さ・det被覆の双対性、共変式の明示族、零錐の根重複・23式と最小分解による偶数上界、全中間局所コホモロジーとcanonical dualによる全Rの136/272は別担当でも点検した。有限計算が全周期比較や全有限表示を機械証明したわけではない。
- 関係・一次syzygyの全係数出力は重さ58で約2.6 GiBになる。既存の通し計算では約74分、最大常駐メモリは約7.6 GiBを要した。重さ58の再現では重さ40の小さい入力から通して計算し、全核を再構成することを推奨する。コードは再計算前に入力の不要なsyzygy基底を解放し、出力全体の文字列を作らずjson.dumpで逐次書出し、完了後に指定先へ置き換える。大きなJSONの読込自体と並行するQQ消去にはメモリを要する。約10 GBの環境では大きな核計算の同時実行を避ける。大量出力は追跡せず、再現コード・次数・確定した次元表を正本に置く。
- Python 3.12.14、SymPy 1.14.0で上記計算を実行した。使用バージョンは `requirements.txt` とREADMEに記載。
- 現行18圧縮入力・証明書を別ディレクトリへ復元し、18組の圧縮・展開SHA256、41個の現行入力参照、18個の名前付き生成元結合が全PASSした。新規8本の生成・独立検算コードはPython構文検査を通過した。A_2の留数分子、全有理恒等式、七パラメータ分子の全係数も別の厳密記号計算で照合した。

### 現行稿の編集・検証状態

現行稿はA v0.44・B v0.54・C v0.7で、全ての著者欄とPDF著者メタデータ、本シリーズ草稿引用の著者欄を空白にしている。Aの有効な補論、Bの全境界、Cの元E7本文の証明は保持する。各稿は相手のauxなしで組版し、固定版の外部定理番号を照合する。Bでは閉像の二つの標準開集合の交叉、鏡に沿う収縮ファイバーと誘導配置との交叉を本文で補った。以下の公表準備の限定点検と既存の確認を区別し、全稿の独立監査・形式証明・人間の最終確認・新規性認定へ格上げしない。

**公表準備の重点点検。** Aの周期比較の入口、Cの全重さ制限・有限表示、標準解消から負のdepthへの鎖を、本文・明記した一次資料・限定計算に分けて点検した。読んだ範囲で結論を変える誤り・循環・次数ずれは見つからなかったが、入口の全結果を独立に再証明したことや、全稿監査の完了は意味しない。

| 対象 | 確認した推論・本文の補強 | 今回独立には確認していない入力 |
| --- | --- | --- |
| Aのsmall cone→相対回復→Hartogs | 根のP射影のノルム−2・−4/3、同一small coneの半直線からfがnefとなる推論、E6双対格子の最短長を使う切断の既約性を確認。Picard=Pを仮定しない相対Weierstrass回復、各側の閉じた余次元2集合とHartogs、正重みによる多項式化を点検した。有理big nef類と固定small coneを区別し、固定埋め込み型について局所族から非空で連結な係数開集合へ移る段階とKoecherの引用を補った。定理4.23では二つの経路に沿う標識の差がPを点ごとに固定し、向きを保つことを示した。 | 腕のラベルから安定直交群の商への降下を含む人間による通読。 |
| AのH6における法線と反転（4.10–4.17） | [Looijenga §4, (4.1)–(4.3)](https://www.numdam.org/item/CM_1975__30_3_299_0/) の周期商同型を正規化で標識被覆へ持ち上げ、コンパクトな消滅サイクルを重み付き作用で縮めて残差形式の単元倍の一次項を求めた。[Katz–Morrison, Tables 2–3, Theorem 1](https://arxiv.org/abs/alg-geom/9202002) の座標重み・変形項・同変同時解消と、[Lehn–Namikawa–Sorger, Propositions 6.1, 7.1](https://arxiv.org/abs/1002.4107) の周期微分の仮定を照合。中央の分岐曲線を平面座標で正規化し、単元の平方根で二重被覆の同値を持ち上げた。局所式の恒等式、既存の `verify_h6_local.py` の根系と重さも検算した。 | 原典の証明の独立な再証明と人間による最終確認。 |
| BのBB閉像→Cの全重さ制限 | Aの比較がB/Cを使わないこと、Bがincidenceの正次数局所化で正規性を得ること、有限延長・一般単射・像の正規性から閉埋め込みにすることを確認。Cの `e7_foundations` では、共通Veroneseからの整性と重さ8・10を使う分数体への所属を分離し、正規性とVeroneseだけでは不十分な例C[x²]⊊C[x]を示した。 | Bの全境界への延長・正規性・相対amplenessの包括的監査。 |
| Bの正の鏡と相対ampleness | [Looijenga著者版](https://webspace.science.uu.nl/~looij101/ivarrdmj2a.pdf) Lemma 3.1、Propositions 5.3, 7.3、Lemma 7.1と本文を突き合わせた。各鏡の切断による写像で収縮される成分を取り、それを含む鏡をすべて交叉させる。真の誘導鏡との交叉を除いてから、有限な正規化を介してStein空間内の正次元compact成分を排除する。BBへの有限延長は[Yu–Zheng刊行版](https://msp.org/ant/2020/14-10/ant-v14-n10-p03-s.pdf) Proposition A.6で確認した。 | 補題16.2の両種のcuspと、命題16.3の有限群商への降下の人間による通読。 |
| Cの69最小生成・735関係・全関係上界166 | Aの偶数153→c=0の129→69という依存を確認し、奇数全生成を入力から外した。153族の内訳129＋24を保存入力に結合し、69元・62恒等式と重さ54以下の735最小関係・2452核恒等式を再実行した。166の証明では正則列に対応する変数の再番号付け、214加群生成族によるt0=66、表示変更max{166,66+54}=166を明記した。有限border行列式の全核性は本文の次数上界と帰納による。 | 166までの全関係の展開・最小化。 |
| Cの標準解消→押出し・高次消滅→Ext双対性 | `e7cone:smooth-canonical`、`e7cone:duality-deficiency` の二chart、smallness、標準ねじれ28とHodge shift −72を確認。全整数hの押出しを(ker D7)[a⁻¹]∩(ker D7)[b⁻¹]=ker D7の交叉計算で直接補強した。非負twist消滅と両側の次元12のshift相殺を区別した。命題6.10では69変数上のČech複体と環変更から次数付き局所双対性を導き、系7.16で双対化後のHodge移動の符号を明記した。 | 基底環のCM性、全整数の押出し、高次消滅と双対性の数学的推論の人間による確認。 |
| Cの欠損→負のdepth | `e7def:torsion-cm-quotient`、`e7def:negative-depth-classification` の使用を追い、m≥1に対しE_(28+m)、s=m−1を照合。h=−1はdepth2、h=−2,−3,−4はdepth4、h≤−5はdepth2となる境界と双対の符号を確認。 | 全sに対する文字計算と有限長部分の分類の全面再検証。 |
| CM先行研究との比較 | VdB1994/1999の基礎環・指標・座標と双対の規約を照合。Condition(*)の不成立は座標と双対の符号・根incidenceから複数のAI担当が独立に点検し、Cの注意と序論へ証明付きで統合した。 | Broer1994本文、同値な表示を含む網羅的な先行性。 |

**保持している数学的点検。** CM商のannihilatorの逆包含・primary性・一般点での鋭さ、生成次数とNakayamaによる局所非分裂、最初のHodge重さの全範囲を独立に点検した。全nの証明と有限検算を区別し、非零拡大類の完全分類は主張しない。既存のCのČech完全列、有限長性、分母の有限濾過、二変数多項式部分環P上の自由性、CM商、一般点長さ、全sの最低重さ証人、bidualityによる負のC_hのdepthを三つの独立したAI担当が限定して点検した。Hodge shift −72と双対後の+72、n=s+1、m=h−28を照合し、既存のC_−1のH²=Cとも一致した。従来のquartic式による非lift系も保持し、負制限余核と全H⁰の違いを確認した。Bのquartic配置のproper restriction、normalizerの二段gluing、含有鏡を除く両種cuspのface・support一致を、格子担当と境界担当が独立に点検した。Yu–Zheng A5/A10とLooijengaの一般有理部分空間の記述を確認し、有限正規化射・Hodge収縮のStein因子まで論証した。Bbar→BB6の既存の正次元fiberから、hと最後のHodge収縮の直接同一視を除外した。既存の鏡交叉のstabilizer・有限延長・全fiberを含む局所Stein模型・有限群商によるampleness下降の確認も保持する。これらは限定した数学的論証の点検である。

**一次資料の確認状態。** Alexeev–Engelの [固定v4](https://arxiv.org/html/2505.22557v4) の適用箇所を第4節のページ表に従って照合した。small cone内の正平方長類のnef性から等方境界のfへは、本文側の閉性の議論を使う。Theorem5.5を裸のWeierstrass模型へ直接適用せず、Definition5.8/Corollary5.10の同時部分解消を区別する。GHS2013の [著者公開刊行本文](https://people.bath.ac.uk/masgks/Papers/handbook.pdf) ではKoecherの適用仮定とBB境界の次元を照合した。Koecherの古典的原証明や各原典の全証明を今回再検証した意味ではない。既存の確認ではNakayamaの補題（Stacks Tag00DV）を2026-11-30に照合した。既存のČech計算はStacks Lemma30.2.6（Tag01XD）とLemma47.9.1（Section Tag0952）、depthはLemma47.11.1（Tag0AVZ）、bidualityはLemma47.15.3（Tag0A7C）、局所双対性はSection47.18（Tag0A81）を確認した。次数付き式を局所環の完備化付きの印刷式と取り違えず、Hodge成分の双対として用いる。Herzog–Sbarraの逐次CMは定義を参照する。Bedratyuk2010の§§1–2を確認し、既知の文字計算と本稿の加群同定をCの序論で分けた。Looijenga2003 §5A pp.22–23・§7のrestriction、Lemma7.1直後p.32の一般有理部分空間、Proposition7.2・7.3、Lemma3.1・Proposition5.3と、Yu–Zheng arXiv v2 Proposition A.5及びTheorem A.10の証明を確認した。Bの最後のchamberではADL Theorems1.1(3)・1.2(1)とLO2019 arXiv v1 (5.2.23)を一次資料で照合した。VdB1991の既知CM十分範囲・有理証人を保持する。公表準備の重点照合ではVdB1994 Theorem1.1とVdB1999著者版pp.5–7の定義・Condition(*)・Theorem2.1を確認し、本件で(*)が成立しないことを具体的重みから導出した。1999論文の刊行年と著者公開PDFの日付2010-04-17を区別する。Yu–Zheng arXiv v2 Proposition A.6では有限延長とcondition A.3付きのnormalization結論を区別して再確認した。Broer1994は刊行書誌と[登録抄録](https://doi.org/10.1090/S0002-9939-1994-1189743-X)で、Stanleyの関数等式による共変式の分類という比較対象を確認した。本文の個別定理との照合は残る。LS2008とADLの既知HKL解決との区別を維持する。

**Aの有限認証。** 圧縮・展開した18組の証明書のハッシュ、41個の入力参照、18個の名前付き生成元との対応を照合した。命題9.9と定理9.10で使う二つの検算を独立に実行し、それぞれ280個の有理数上の模型と七つの恒等式を源係数から復元した。偶数部分の153元について、定数を除く394個の二重次数・87,127個の基底語で、保存した小行列式の非消滅を素数32003で確認した。23パラメータ上の加群生成では、86,914個のイデアル列を使う拡大小行列式がすべて非零となり、単位を含む上界214を確認した。重さ60・66の純八次形式の商次元は有理数上でそれぞれ3・1となる。低重さの商については、232個の源多項式を入力に `compute_even_module.py --max-weight 58` を再開オプションなしで実行した。重さ0から58までの30個の偶数重さで、23式が張るイデアルの階数を有理数上で再計算し、商の合計次元210を得た。各重さの商次元・理想階数・代表語は保存表と全て一致した。従って低重さの下界210と重さ60・66の四つの類を合わせ、最小数214、最大重さ66が得られる。低重さ表と有限生成証明書は[別々のコマンド](../scripts/README.md#元23式上の最小214加群生成族)で再現できる。

**Aの奇数部分。** `verify_fiber_generation.py` で奇数103生成に使う264個の有理模型、372行・81,493語を再検算し、保存された小行列式の非消滅を確認した。重さ58以下には前段の源係数計算を使い、59以上135以下の判定と本文の有限帰着を組み合わせる。別に `verify_odd_products.py` で平方を含む全5,356積（最大重さ102、右辺の総項数1,341,512）を元の15変数の整数多項式恒等式として確認した。

**Cの標準解消とBの境界。** Cの69生成元と $C_1$ の116関係を源係数から作り直し、`verify_e7_canonical_resolution.py` を全項目実行した。二つのchartの遷移・標準ねじれ、116関係から作る580個の関係の像、例外集合の貼合せが一致した。`verify_e7_e8_restriction.py` は重さ100までの制限次元と121関係の細分次数を検算した。Cの命題6.10では、11変数のČech複体の最上項から、標準加群を係数とする一次ExtのHodge次数のずれ −242 を導いた。Bでは `verify_boundary_canonical_models.py` により正のE6/E7模型の有限商のageを、`verify_hkl_transverse_models.py` により三壁の接表現と明示部分族を再検算した。

**保持している厳密計算。** `verify_e7_deficiency_annihilator.py --max-n 12` の2026-11-30の独立実行では、四不変式の恒等式・二重次数、I進位数1、n=2,…,12のČech証人・鋭い消滅、各nの11不変式によるannihilator検出が全PASSした。`verify_e7_deficiency_torsion.py --s 5 7 11` も46負制限ブロック・41Čechブロックで全PASS。最初のHodge重さはshift後82,82,86、全Čech余核の次元は1,6,64であった。全範囲の非分裂と最初の重さは本文の証明による。既存の2026-11-29には `verify_e7_deficiency_torsion.py` を独立に実行し、s=0,…,10の全102負制限ブロックと91Čechブロック、a0,b0,G5,G7のlowering恒等式・非image・交換子を有理数上で照合した。全PASS、約21.0秒・最大25.1MiB。範囲外の消失は本文の上昇作用素の定理による。全sの分類は有限範囲の外挿ではない。既存の69生成元・62恒等式、116最小式・2312源恒等式、標準解消checkerの二chart・580関係像・例外集合の貼合せの成功状態を保持する。Cの負の重さについても、s=0,…,6で34個の制限ブロックと29個のČechブロックを有理数上で再計算した。

**組版と表示。** 三稿をLuaLaTeX・latexmkで組版し、A v0.44は209頁、B v0.54は125頁、C v0.7は70頁となった。各PDFの著者メタデータと表紙の版、SyncTeXの生成を確認した。未解決の引用・参照、ラベル重複、文字欠け、Overfull、空白頁はいずれも零。Aの1・27・28頁、Bの1・103・104頁、Cの1・40・41・58頁の画像で、表紙と証明の配置を目視した。Aの446、Bの224、Cの215ラベルのうち、原稿間の固定参照先を含む34件の番号を現在のauxと照合した。主な参照先はAの4.9・4.17・4.23・9.9・9.10・10.22、Bの6.6・6.8・7.1・10.3、Cの3.4・6.10・7.1・7.2である。見出しの種別と本文中の参照を照合し、定理・命題・補題・系・注意の名称が一致していなかった10箇所を訂正した。シリーズ内の固定文献ラベルは各稿の文献表で[A26]・[B26]・[C26]を使う。PDF内リンクはAの722件、Bの681件、Cの349件について、リンク先が各文書内の実在するページに解決することを確認した。組版ログに残る警告はrsfs書体の4.5ptから5ptへの代替である。環境に不足した日本語TeX資産は一時ディレクトリに展開した。PDFとSyncTeXはbuild/に生成し、Gitの追跡対象から外している。

**公表判断のための通読箇所。** Aでは4.13–4.23の局所周期から大域的な標識の貼合せへの移行と9.9–9.10の有限帰着、Bでは定理6.6と補題16.2・命題16.3の両種のcuspへの適用、Cでは定理3.4の入力と、命題6.10・定理7.1から系7.16に至る次数・指標の規約を優先する。Broerの本文との定理単位の比較と、人間による最終通読・公表判断は未了である。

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

Sakai, *F-theory on K3 surfaces and orthogonal modular forms*, arXiv:2609.10669v1（2026-09-09）, https://arxiv.org/abs/2609.10669 。本文17頁の確認記録を保持する。対象は $U\perp E_8(-1)$、直交格子は $2U\perp E_8(-1)$、signature $(2,10)$ である。第5節とAppendix Aは11個のWeierstrass係数をorthogonal Eisenstein級数の多項式で明示し、本人の第7節では逆周期写像との一致は予想としている。

Clingher–Malmendier–Williams, *Some applications of the moduli space of U⊕D8(−1)-polarized K3 surfaces* の[著者公開PDF](https://btw-47.github.io/d8.pdf)（52頁、2026-11-27確認）のProposition 2.5は、SakaiとHashimoto–Uedaの係数を規格化を揃えて同定し、共通稠密開上の逆周期写像を扱う。第2.5節の証明の流れとAppendix Gの所在を確認したが、全係数の独立再計算とarXiv版の同定は未実施。Sakai本人の予想としての記述と後続稿の定理を区別する。本研究ではU⊕E8への特殊化での規格化比較に使い、全Rの有限表示を与える文献とはしない。

同稿Theorem 5.2の偏極格子は $\check P=U\perp E_8(-1)\perp A_2(-1)$、直交格子は $2U\perp E_6(-1)$ である。本件の $Q=U\perp\check P$ という分解から、選んだ双曲平面に関するDolgachev型の鏡偏極として比較できる（格子分解からの本研究側の推論）。両モジュライの次元と保型形式環は異なり、鏡側の自由生成定理を本件へ転用しない。これはcuspとWeierstrass模型を比較する後続課題で、全表示の完成条件ではない。

