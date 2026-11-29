# U⊕E6 偏極K3曲面の保型形式環：研究方針

2026-11-29 / v1.47

## 1. 研究固有の目標と公表方針

`P=U⊕E6(-1)`、`Q=P^⊥=2U⊕E8(-1)⊕A2(-1)`、`Γ=Õ⁺(Q)` とする。自明指標環 `R=A(Γ)`、偶数部分 `A`、奇数部分 `M`、determinant指標を含む全環 `𝒜` を区別する。目標は、この具体例を通して、保型形式環の構造と周期空間のコンパクト化の関係を、再利用できる定理と検証可能な構成で明らかにすることである。

**二本の独立した公表稿へ分割した。** A「保型形式環とCohen–Macaulay欠損」の主原稿は [papers/e14.tex](papers/e14.tex)、B「modular stacksとコンパクト化」は [papers/e14-compactifications.tex](papers/e14-compactifications.tex) で、Aはv0.40、Bはv0.48である。各稿に本文、abstract、序論、残る問題、AI statement、文献を備える。長い証明を重複させず、Aの共通基礎をBの短い準備節で仮定・記法・定理番号付きで引用する。各稿を単独で組版でき、相手のauxファイルを必要としない。

分割の理由は、環の次数付き欠損と最小生成、全境界でのsmall収縮と慣性が異なる中心問題を持つことである。Aの本文は周期比較、係数環、欠損、生成の認証、判別形式、有限表示を中心にし、Plücker模型・境界の導手・純八次・固定係数次数の有効な証明は査読対象の数学的補論として保持する。Bの大域幾何とE7の構造定理は定性的な係数表示から進み、E7の69最小生成にはAの232生成定理、全関係上界166にはAの偶数環の有限表示・八元正則列を追加で使う。E7の全関係を全展開する大規模計算は使わない。Aの証明はBを使わず、Aの序論でBを紹介する文献参照は証明の依存ではない。

元の有限表示目標は232最小生成・全核を指定する有限行列式・判別式の非零定数倍までの同定として原稿に保持した。幾何では全内部グラフと被約境界の正規性を得た上で、Looijengaの全semitoric模型を正の鏡因子環の相対Proj、さらにBB6のcanonical modificationと同定した。正規化した全arrangement模型もW2と同定し、両射との整合からhをLooijengaの標準射として回復した。一般cuspでの非有限性も確定した。quartic HKLでは三つの壁の完全接表現と二つの明示部分族の局所Rees模型を決定した。残る大域HKL閉包、特殊二値の全scheme fiber、全境界stackは、現在の正確な定理の公表を一律には止めない。

周期比較と全境界への射の延長の主要依存を重点点検し、標識変更群、正重みHartogs、有限BB延長と像の正規性、全非最小係数での高Veroneseのbasepoint-freenessを明示した。これは全稿の全証明の再監査・形式検証を意味しない。現時点では、**先行研究との差分の確定、残る核心入力の確認と二稿の読みやすさ**を優先する。境界正規性の証明では、具体的なRees座標・正則埋込み・tameな形式函数の各入力を監査する。

著者は Kenji Hashimoto、Kazushi Ueda。具体的成果の先行性・人間による最終チェック・共著者の公表承認は未確定である。現在のproof/checkerの存在を、その完了と読み替えない。公開範囲や著者表示は維持する。

### E7の保型形式環・制限と判別式

証明の正本はBの [E7節](papers/sections/e7_restriction.tex)。自明指標の制限 `R6→R7` は全重さで全射で、`R7=C[V5⊕V7⊕V1]^(SL2×Gm)`、可換トーラス重さは `(-3,-5,1)` である。従ってR7は12次元の正規Cohen–Macaulay環。核は `b8 C_(ell=-2) ⊕ c C_(ell=-1)` であり、c自身は保型形式でない。全射性は上昇作用素の余核消滅と、既存BB閉埋め込み・高Veronese全射性・正規性から証明する。

既存232生成元のうち偶数129元が制限後の全生成系を与え、厳密QQ計算により69個の最小生成元（最大重さ46）へ簡約した。全二重次数の文字次元、分解可能部分の階数、60個の省略恒等式を照合した。最初の関係は重さ28で二次元である。重さ54以下の全評価核をQQ上で求め、下位関係の積を除いて735個の最小関係を認証した。全2452核基底恒等式を独立な積順で再展開し、別実行の全JSON一致も確認した。関係idealの高さ57より、完全交叉ではない。全関係は重さ166以下で生成され、有限なborder行列式で全核を指定する。これは理論による全表示であり、重さ56以上の最小関係表の展開・最小化は未実施。

既知のWangのBorcherds積Φ195は `Theta_(E8⊕E7)/Delta` を入力とし、二つの根鏡で位数1と57を持つ。Φ168から27次の消失を除いて準引き戻すと得られる。係数側では `D390=a5^57 disc15(4f^3+27g^2)/Res_(5,7)(f,g)^3`、`Q6|c=0=16 a5^3 Q7` を証明し、`D390=C Phi195^2` と同定した。Φ195の存在は既知である。全det指標加群は `M7det=ξ C7,28`、`ξ²=a5 Q7`、`deg ξ=(83,-28)` と同定し、全環は `R7[Φ195]` の正規化となる。重さ197の `Φ195 b7/a5` はこの未正規化環に属さず、det加群は非一元生成である。det加群の最小生成元は、`K=7a4b7−5a5b6` として `ξa5^(28−j)b7^j`（0≤j≤28）と `ξK a5^(27−j)b7^j`（0≤j≤27）の57個と決定した。最大重さは255、全指標環の最小代数生成数は126である。

標準加群は `ωR7=C7,28(-72)`、`a(R7)=-184`、typeは57なのでR7は非Gorensteinである。一方、det指標を含む全環N7はCMかつGorensteinで、`ωN7=N7(11)`。標準加群は大きなGL2主束開部分で計算し、全環の双対性は積のdet成分への完全pairingによる。これをE6偶数環の八元正則列と組み合わせ、制限核の生成上界136から関係上界166を得る。

E7→E8の制限の余核は正確に `C(-4)` である。既知の多項式環 `R8=C[u,x1,...,x10]`、`deg u=4` に対し、像 `S8=C[u²,u³,xi,u xi]` は22最小生成元・121最小二項関係（最大重さ92）を持つ。正規化はR8、導手はS8の正次数idealで、Projは同型だが錐の頂点でdepth 1となる。全h≥1で `0→C7,h−1(−4)→C7,h→R8(−6h)→0` を得る。R8のR7加群生成元1,uのliftを帰納すると、全h≥0のC7,hの最小生成数は2h+1となる。最小性は `(a4,b6)^2=0` とする評価商で証明し、有限次数の外挿は使わない。

E8係数の商判別式 `Q8=disc14(4f³+27g²)/Res_(4,7)(f,g)³` はb7²を因子に持ち、`P8=Q8/b7²` は既約である。`Q7|a5=0=−729 b7 Q8`、`D504=b7^60 P8`、既知の `Phi252=Borch(E4²/Delta)` への57次準引き戻しを比較した。57生成元は、係数法線 `t²=a5/b7` でPhi252の29本とuPhi252の28本へ写る。Phi252・E8全指標環の一元添加自体は既知であり、これらの具体的制限・最小表示・標準加群・係数比較の新規性は未確認。

### 二つの論文の中心定理

| 論文単位 | 中心に置く三群の結果 | 支える結果・資料 |
| --- | --- | --- |
| A：保型形式環とその欠損 | 係数環との同定と232最小生成／全中間局所コホモロジー・Buchsbaum性・全Veronese分類／係数判別式とBorcherds積の同定 | 有限帰着と認証、関係上界168と行列式表示、必要な標準加群・導手の証明。小さい明示例は本文、独立に価値ある部分環・純八次・固定係数次数は数学的補論へ配置する |
| B：modular stacksと二つのコンパクト化 | semitoric模型の正の鏡因子環・canonical modificationによる特徴付け／二段階変更とsmall収縮・全境界局所環／orbifold・Hodge stack・粗空間の相違とquartic HKL接表現 | 既知の一般構成と具体的な全域同定を区別する。大域幾何・E7構造はAの定性的入力による。69最小生成と全関係上界166にはAの生成・有限表示・八元正則列を追加使用する。E7の全最小関係表は展開していない |

Aの有限表示は零式・重複を含む41,885,662,469個の行列式添字を指定する。これは完全性の理論であり、実用的な最小関係表を全展開したという主張ではない。全展開は公表計画から外し、主定理の価値を正確な構造・最小生成・再現可能性で説明する。

**全半不変加群の最小関係と全指標環の表示。** C1の三元a5,b7,Kには116本の全最小関係があり、重さは18〜56である。その関係核K1に対し、C_hの関係核は `K_h=⊕_(j=0)^(h−1) K1(−4(h−1)−2j)` と分解する。従って全hの最小関係数は116h、det57元の最小加群関係は3248本・重さ209〜301である。非負半不変式代数は三元に対する116一次式とK²の一二次式、計117最小相対関係で表示できる。全指標環の最小関係は自明指標環の最小関係、3248加群関係、1653積関係の三部分に分かれ、最高重さは510ちょうど、最小関係総数は `μ(I_R7)+4901` である。116基本式は既存69生成元でQQ展開・検算済み。1653積は係数判別式による三族の公式で指定し、69生成元による全係数展開は未実施である。証明はBの `e7pres:*` と `e7full:*`。

**因子類群・CM範囲と直既約関係核。** R7の大域と頂点の因子類群は `Z[C1]`、標準類は28倍で、`ω_R7^[m]=C_(28m)(−72m)` の最小数は56m+1。従って頂点は非Q-Gorensteinである。全整数hについてC_hがMCMとなる条件はちょうど0≤h≤28であり、正のh≥29ではdepth 11。最初の欠損は `H¹¹(C29)=C(72)`（重さ−72）で、E8制限の余核C(−4)を有限双対性で移したものである。頂点の階数1 MCM加群は29種類、基本関係核K1は階数2の直既約MCM加群となる。C_+は標準成分 `(ω_C+)_(k,h)=(C_(h+28))_(k−72)`（h≥1）を持ち、type59・a=−188。正ell ideal Pは通常冪とsymbolic powerが等しく、類群は大域・頂点ともZ[P]、標準類は29倍。頂点の階数1 MCM加群はP^0,…,P^29の30種類で、こちらも非Q-Gorensteinである。証明はBの `e7plus:*`、`e7cm:*`、`e7pos:*`。これらは主束・双対性による証明であり、有限Hilbert係数だけからの推定ではない。

**標準解消と全高次欠損。** `X7+=Proj_R7 C_+` は二つのA¹²で覆われる滑らかなprojective small解消で、`ω_X=O_X(28)(−72)`。R7の反射的標準環の相対Projでもあり、canonical次数1の57元で生成する。頂点のscheme fiberはP²内の二重直線で、被約P¹の法束も決定した。頂点fiberを除いたHodge粗商は既存のΔ7であり、Hodge twistを保持すると `K_Δ7=28E−184λ` を回復する。C_+の正ell ideal Pのblowupも `Tot_X O_X(−1)` という滑らかなsmall canonical modificationとなる。

**欠損加群の全表示。** `E_h=Ext¹_R7(C_h,ω_R7)` はh=28+n≥29に対し、116基本式から作る `(2n−1)×116(2n+1)` 行列の余核で完全に指定でき、最小生成数は2h−57である。行列の列を全て最小関係と主張しない。E29=C(−72)に続き `E30=C[u,v](−62)`（重さu=4,v=6）をR7作用も含めて同定した。h≥30の全台は `Spec Q0`、`Q0=C⊕(u,v)² C[u,v]` で次元2。E30はCMだがh≥31のCM性・台上の厚みは未決定。負の制限には有限長の障害があり、s=4のquartic invariantが非lift例となる。証明はBの `e7cone:*`、`e7def:*`、`e7proj:*`。

**被約例外集合。** 全例外集合は二次元境界Spec Q0の被約逆像であり、その正規化はP¹×A²。正規化余核は頂点の被約曲線F≅P¹上のO_F(1)で、頂点以外では同型となる。これはambientな頂点fiberの二重直線のnilradical O_F(−1)と異なる。二chartの像環 `C[w,z,r²,r³,zr]` と `C[α,t,r²,r³,tr]`、正規化の厳密な貼合せを `e7proj:exceptional-normalization` に記す。全例外集合であることはE29・E30によるfiberのcohomologyとStein連結性から証明する。

### 公表可能と判断する条件

- 各論文の中心定理と仮定が独立して読め、既知結果との差分を一次資料の具体的な定理・版と比較できる。
- 周期比較、局所コホモロジーからの有限帰着、全境界への大域化の三本の依存鎖に未処理の論理的穴がない。
- 理論の有限停止・QQ上の恒等式・有限体小行列式・入力hash・組版を区別し、必要な証明書を新しい作業ディレクトリから検算できる。
- 残る問題を必要としない正確な主定理・表題・abstractとし、被約化・正規化・scheme fiber・stackの射の範囲を固定する。
- 人間と共著者の確認対象を具体化し、その確認状況を記録する。原稿を整えたことから公表承認を推定しない。

## 2. 到達点と保証の種類

詳細な主張・依存の台帳は [研究ノート第1節](notes/research_notes.md#1-主張の依存と次の作業)、証明の正本はA/B各稿に置く。以下の「証明」は数学的な論証を指し、形式証明器による確認を意味しない。

| 対象 | 現在の結論 | 主稿の定理・命題ラベル |
| --- | --- | --- |
| 周期orbifoldとstacky Proj | [D/Γ]をneat levelから滑らかなseparated DM stackとして代数化。modular interior上のqはdual Hodge frameの相対coarse射で、Hodge characterのkernelを除く。H2のμ2は消え、H6のμ2は残る。rootとcanonical stackで回復できる。 | `stk:algebraicity`, `stk:relative-coarse`, `stk:reconstruction` |
| E7/E8部分stack | orbifold上H6の正規化はX7、Sing_red(H6)=X8×BS3は滑らかな余次元2の閉stack。X8からの射は次数6、X7上の逆像はX8×Bμ2で次数3。相対coarse後はY8⊂Y7⊂Y6がCartier因子の列で、合成は余次元2 regular immersion。境界は含まない。 | `stk:e-strata-theorem`, `stk:e-normal-bundle`, `stk:enhancement-closed` |
| 有理型環とweighted blowup | H6に極を許す環はLooijengaの既知の13変数多項式環T。t1 chartの一点pのstacky weighted blowup（重み2,6,8,10,12,14,16,18,20,22,26,30）の開部分を、Rのstacky Projのn≠0部分と同定。正則環への線形系にはP(1,3)型の基底曲線がある。 | `loo:polynomial-ring`, `loo:weighted-blowup`, `loo:base-curve` |
| 粗空間とBBコンパクト化 | 内部M8⊂M7⊂M6はLO2019の既知結果で、現行稿ではBB境界までの閉埋め込みを別に証明。還元群のincidence商の正規性とYu–Zhengの有限延長を使用。三者は有理・有理特異点を持ち、被約境界は共通のP¹。内部はQ-factorialだがμ4周期点ではCartier指数2、codim2 idealは13最小生成元。 | `coarse:bb-closed`, `coarse:cusps`, `var:rational-singularities`, `var:mu4-counterexample` |
| E7の有限表示と判別式 | 全重さ制限R6→R7は全射、69最小生成・最大46。全関係は166以下の有限行列式、最小関係は54以下735個をQQ認証。非完全交叉。Phi195の鏡位数1/57、D390=a5^57 Q7=C Phi195²。 | `e7ring:modular-surjection`, `e7ring:minimal-generators`, `e7ring:low-minimal-relations`, `e7can:relations-166`, `e7can:border-determinants`, `e7d:discriminant` |
| E7の全det環と標準加群 | 全det加群ξC7,28、全環はR7[Phi195]の正規化。det57最小生成・最大255、全指標環126最小生成。ωR7=C7,28(-72)、a=-184、type=57。全det環はGorensteinでa=11。 | `e7semi:minimal-generators`, `e7det:minimal-generators`, `e7can:canonical`, `e7can:type57`, `e7can:all-character-gorenstein` |
| E7の全最小加群関係と全指標環の関係 | C1は116最小関係、C_hは116h。det57元は3248最小関係・209〜301。C_+は117最小相対関係。N7は自明指標関係・3248加群関係・1653積関係で全表示、最高510は鋭い。 | `e7pres:c1-relations`, `e7pres:all-module-relations`, `e7pres:positive-algebra`, `e7full:sharp510` |
| E7の因子類群とMCM加群 | R7の大域・頂点のClはZ、標準類28、全標準反射冪の最小数56m+1で非Q-Gorenstein。C_hは0≤h≤28でのみMCM、頂点の階数1 MCMは29種類。K1は階数2の直既約MCM加群。 | `e7plus:r7-class-group`, `e7cm:window`, `e7cm:rank-one-and-indecomposable` |
| 非負半不変式環の標準類 | C_+は13次元正規CM、type59・a=−188。標準成分C_(h+28)(−72)、Cl=Z[P]・標準類29、通常冪=symbolic power。階数1 MCMはP^0,…,P^29の30種類。全標準反射冪の最小数58m+1で頂点は非Q-Gorenstein。 | `e7plus:canonical`, `e7plus:class-group`, `e7pos:mcm-classes` |
| E7→E8の制限像 | 余核はC(-4)のみ。像は22最小生成・121最小二項関係、最大関係重さ92。正規化の欠損は頂点だけ、導手は正次数ideal、depth 1、Projは同型。 | `e7e8:restriction`, `e7e8:image-relations`, `e7e8:conductor` |
| 全内部と射影的な双有理グラフ | pure-bidegree invariantのloweringから全最小E8を覆うplinth sliceを構成。内部グラフはCartier flagの(2,3) filtrationの変更の粗空間であり、通常orbifold arrangement blowupの粗空間にも一致する。両方向の不定集合はBB8とC。全グラフの二因子はBB7とBB8×C。W側の全被約fiberはpでBB7、Cの他の点でBB8、C外で一点。 | `e8global:interior-graph`, `loo:interior-arrangement`, `e8global:compactified-divisors`, `e8global:global-indeterminacy` |
| 二段階の大域的解消射と例外曲面 | pのE7重みとC1のE8重みの二段階変更W2から、全グラフへのprojective small Q-factorialization hを構成。例外集合はS7=Nor Bl_(r³,b²)P(1,2,3)で、全境界点へ被約P¹を収縮する。一般収縮曲線でK_W2·F=29、全グラフは有理特異点を持ちCMだが非Q-Gorenstein。R^i h_*O_W2=0 (i>0)。K_W2のh-amplenessからW2は全反射的標準環の相対Projで、この性質を持つsmall Q-Gorenstein模型として一意。 | `e8global:projective-resolution`, `e8global:qfactorialization`, `e7bd:section`, `cusp:graph-rational-singularities` |
| 端点とscheme fiber | qの粗局所模型はA⁶×(A⁶/μ3)、Cのidealは61最小生成元。内部graphの被約fiberはpでM7、他でM8。一般E8上の横断scheme fiberの長さはC一般点で2、qで3。p近傍は二段階の厳密多項式座標で記述。 | `curve:q-ideal`, `curve:two-step`, `curve:fiber-thickness` |
| 被約境界と全cusp fiber | 鏡のQ-Cartier比はE6で1:27、E7で1:57。全グラフの被約境界は正規でZ∂≅J14=Nor Bl_(a³,b²)P(1,3,4,6)。全被約cusp fiberも正規で、一般およびj∞ではP(1,2,3)、j0ではP(1,1,2)、j1728ではP(1,3,4)。H¹(O)=H²(O)=0。境界射の多重度は3・2。 | `bdry:qcartier-ratio`, `bdry:e7-nonqfactorial`, `cusp:boundary-normalization`, `cusp:fibers`, `cusp:multiplicities`, `cusp:normal-away-p`, `cusp:boundary-normality` |
| 境界の局所商とscheme fiber | 閉軌道とLuna sliceから負重み(1,2,2,3,3,4,4,5,6)、E6/E7/E8の正方向3/2/1を求める。BB6・BB7は境界で非Q-Gorenstein。Δ7→BB7とhのj0 fiberは一般横断長さ4、j1728では2であり、S7上の多重度3とは区別する。 | `csl:section` |
| Semitoric模型とLooijenga収縮 | 境界次元≤3、正の鏡の相対amplenessからX^Σ=BB6⁺。収縮標的はW14。正規化arrangement模型Z=W2、標準射はh。一般cuspでP¹を収縮。W2は−Dbar7の反射的因子環の相対Projでもある。 | `loosemi:positive-proj`, `loosemi:hat-proj`, `looglobal:arrangement-is-w2`, `looglobal:negative-mirror-proj` |
| Quartic HKLの局所比較 | 三壁の完全自己同型群と20次元接表現、明示部分族の重み(−1;w)と(−1,−3;n)、q端点のμ3を決定。粗Rees模型は一致し、一般μ2のためstackは直接同型でない。大域閉包は未同定。 | `hkl:tangent-representation`, `hkl:restricted-models`, `hkl:our-rees-comparison` |
| Hodge線束の欠損と双対性 | P(R)の中間Hodge cohomologyはH¹(O(3))=Cのみ。P(𝒜)ではH¹(O(3))とH¹¹(O(9))が各Cで、ω=O(12)のSerre pairingにより双対。粗空間では次数付き層として読む。 | `can:hodge-deficiency`, `can:hodge-serre-duality` |
| 周期比較 | 適合small cone、相対Weierstrass回復、H2/H6の同変比較、Hartogs延長によって `R≅A(Γ)`。stable/fullとHodge lineを区別する。 | `per:ring-comparison`, `bor:projective-groups` |
| 生成元と全有限表示 | Rは232元・最大51、Aは153元・最大54、MはA上103元・最大51で最小生成。全関係上界はR168、A166、M171、J=q5Mでは184。整数行列式で全核を指定する。 | `odd:minimal-generators-and-relation-bounds`, `inv:source-border-determinants`, `odd:source-module-determinants` |
| 全生成の計算的入力 | 偶数395成分87128次元、奇数297成分80282次元の全有限判定を保存証明書で認証。構造上界136/135と既知58以下の非分解性を合わせる。低奇数の評価像1211と実商1232次元は同一視しない。 | `inv:direct-even-generation-certified`, `odd:direct-generation-certified` |
| Borcherds判別式 | Φ168の零因子はH2+27H6、Δt=CΦ168²。H6は原始ノルム−6・divisibility3。重さ7の障害形式が比1:27を強制する。Cの値は未決定。 | `bor:explicit-product`, `bor:all-supported-products`, `bor:global-coefficient-discriminant`, `bor:det-module` |
| 環の構造 | AはCM。R・Mの中間局所コホモロジーはH²=C(−3)だけで、標準加群は深さ12。RはBuchsbaum不変量66。𝒜はH²=C(−3), H¹²=C(−9)、不変量67。全VeroneseのCM・Gorenstein性を決定する。 | `can:modules`, `odd:full-local-cohomology`, `odd:veronese-cm`, `can:det-cover-buchsbaum` |
| 奇偶被覆と境界 | `J=(q5²A:V14)=q5M` からRを回復する。A[q5]と導手はCM、その正規化Rは非CM。局所模型・有限基礎環・正規化の停止保証を保持する。 | `can:odd-colon-reconstruction`, `can:cm-order-noncm-normalization`, `inv:fixed-colon-effective-steps` |
| 具体的な小さい表示 | 全5356奇数積、Jの103生成式、AのP23最小214元、純八次全環32元342最小関係、偶数環の混合一次部分A_1の210自由基底を構成。A_2の735自由基底の存在・シフトは理論による。A_3は非CM。 | `odd:all-products-certified`, `inv:parameter-module-completion`, `inv:pure-octic-full-ring`, `inv:mixed-one-free-certified` |
| E6のdeterminant部分 | 全指標環にも生成重さ304・全関係608以下の冗長な有限表示がある。det部分の最小族は未決定。 | `bor:short-cover-tor`, `bor:source-full-cover` |

全次数の最小関係表・全syzygyを計算したという主張はしない。混合係数を含む全Rの重さ別の明示計算は58以下であり、全核を指定する行列式表示は別の数学的論証による。純八次全環には全最小表示がある。局所コホモロジーの論証、有限体小行列式によるQQ独立性、源の整数恒等式、保存入力のhash検査をそれぞれ区別する。


## 3. 公表価値を高める優先順位と着手方法

### 優先0：先行研究との差分と公表の中心を確定する

二稿の三群の主定理は、それぞれの序論と証明へ配置済みである。Bの [準備節](papers/sections/geometry_foundations.tex) はAの定性的入力、Hodge規約、最小性、下降作用素、二つのchartを再述する。参照番号はAのv0.40に固定し、Aの番号が変わる編集では照合する。原稿の独立組版と数学的独立性は別であり、Bは明示したAの周期・係数比較を入力とする。

**確認した核心。** 局所cohomologyのVdB/BWB次数に加え、`per:ring-comparison` のsmall cone、標識変更群、H2/H6のHodge比較、両方向のHartogs延長を点検した。`coarse:bb-closed` ではp=(u,v)=0の成分を正次数局所化が除くこと、Yu–Zheng A.6の有限延長と本稿で証明する像の正規性を区別した。`e8global:projective-resolution` では全非最小E8係数を含む高Veroneseのbasepoint-freenessと有限商への降下を点検し、境界の正規性への循環を除いた。標準的な二補題の明文化を新しい一般理論として扱わない。

**新規性の最優先比較。** 内部arrangement比較に加え、semitoric模型を全境界でBB6⁺と同定した。原典のsupport spaceから境界次元を直接評価し、Proposition 7.3の切断・誘導arrangementのStein性・small divisorial Proj一意性を用いる。2003年著者版Corollary 7.5の一次元交叉の条件は援用せず、2008年Looijenga–Swierstra Theorem 4.4の二次元条件も独立に検証した。HKLではADLの三壁の20次元接表現、有限群、明示部分族のRees代数まで一致した。全arrangement模型Z=W2も三鏡idealと唯一の例外付値によって確定した。次は指定された大域HKL閉包と最後のBB収縮の同定へ焦点を絞る。一般理論やquartic HKLの解決自体は既知であり、今回の具体的結論の先行性はなお調査対象である。

残る証明確認では、Aの有限帰着から認証への鎖とBのLuna適用・E7非Q-factorial性の依存を、必要な入力に限定して点検する。大規模な生成・関係計算を目的なく全再実行せず、必要な証明書と未検証の仮定を優先する。数学的な誤りが見つかれば依存先・要約を同時に訂正する。

### 達成した追加命題と公表上の役割

**境界の正負chamberとcanonical modifications。** `phase:global-qcartierizations` で鏡の両符号の反射的因子環を大域的に有限生成と証明した。正の模型とΔ7→BB7は全域でcanonical、全境界でterminalかつ相対K-ampleである。`phase:canonical-modifications` に相対canonical Projの同定を置く。`phase:w2-positive-factorization` は三つの係数gaugeによりW2を正の模型のE8中心の(1,3)変更へ同定する。`phase:graph-cox-local` はHodge類と全切断環により実際の正規化グラフをCox wallとして求める。一般j（∞を含む）のh scheme fiberは全閉点で被約P¹であり、残る全閉点の冪零構造は特殊二値である。この具体的構成を独立に証明した上で、`loosemi:positive-proj` でLooijengaのsemitoric模型へ同定した。


**W2の内在的特徴付け。** `canonmodel:graph-canonical-proj` は全m≥0で h_*ω_W2^[m]=ω_Bbar^[m] を乗法と両立させ、全反射的標準環の有限生成とW2≅relative Projを証明する。Veronese部分から各剰余次数の有限加群性も確認した。small・projective・正規Q-Gorenstein・K相対ampleという性質の中で一意であり、比較模型にQ-factorial性は不要。一般原理自体は標準的で、価値は具体的な全域模型がその仮定を満たす点にある。canonical singularityは未確認なのでcanonical modificationとは呼ばない。

**欠損のHodge cohomology。** `can:hodge-deficiency` と `can:hodge-serre-duality` は、P(R)のH¹(O(3))、det被覆のH¹(O(3))とH¹¹(O(9))、標準次数12による完全pairingを与える。既存のČech代表c/(uv)は主束上で読む。次数付き局所コホモロジーとProjの比較、Serre双対性自体は既知の一般論である。粗空間上のO(3)の可逆性を仮定せず、Veroneseにより粗Projが同型でもHodge stackが変わり得ることを保つ。

**鏡比と標準類。** `canonmodel:mirror-canonical-ratios` は、一般一次元cuspの局所因子類群で反射因子公式から13=(27−1)/2、28=(57−1)/2を導く。Luna sliceの独立な計算との整合性を説明するもので、大域的な因子同値へ拡張しない。

### 優先1：既知模型との残る大域比較を閉じる

Looijengaの全比較は、semitoric模型=BB6⁺、正規化arrangement模型=W2、収縮標的=W14として完成した。三鏡のreciprocal fractional idealからJ=(x,y)²を得て、全fiber次元≤1と境界次元≤3から新たな例外素因子を排除した。有限商の分岐指数を保持した相対ampleness下降と、共通valuationのProj一意性が最終入力である。今後はこの完成した比較を既知構成の具体的な同定として位置付け、独立した新しい一般理論とは扱わない。

HKLについては、E13/E12の明示部分族が指定された大域層のstrict transformの形式的閉包を与えるかを優先する。接表現や次元の一致では十分でない。次に図式標識・有限商・正規化の順序を揃え、最後のBB収縮のStein因子をBbarと比較する。既知の一般μ2とE6側の有効stackの相違を解消せずにstack同型を記さない。

境界正規性の証明は実際のRees座標・nested regular immersion・tameな形式函数を用いて完成している。今後の検証は比較に必要な入力へ集中する。B0と実際の環B=Cを区別する補助中間環の分類は [研究ノート](notes/boundary_intermediate_rings.md) に保持する。hの一般j（∞を含む）の全scheme fiberは被約P¹で、追加の冪零構造が残るのは特殊二値である。πの全scheme fiberと全境界stackは発展課題とする。

### 優先2：二本の公表稿の完成度と再現性を上げる

Aの主定理・有限帰着・認証原理を本文に、詳細な部分環と導手・純八次・固定係数次数を数学的補論に置いた。Bは短い準備節と独立した序論・証明を持つ。必要な証明を削らず、初出記号・相互参照・文献の適用範囲を整合させる。各稿の中心結果と読者が定まってから投稿先を選ぶ。

新しい境界の局所環計算は既存の `verify_cusp_local_models.py` に統合し、係数の重み下界と二つのRees chart、cotangentの係数84と−10/3を厳密に検算した。有限性・正規化・unramified性・有限商への降下の証明は本文にあり、checkerのPASSと区別する。既存の大規模全生成・関係証明書はこの分割時には再実行していない。組版・視認・参照の実際の確認範囲は研究ノート第5節を正本とする。

人間と共著者の確認対象は二稿の中心定理、外部定理の適用、再現資産の三つに分ける。AI statementを維持し、公表承認を編集・保存から推定しない。一方の追加研究が停滞しても他方の公表準備が進む構成とする。

### 発展課題と再開に必要な入力

E7の生成・関係・判別式という当初の目標は全次数の有限表示として解決し、全半不変加群の欠損も116基本式による有限表示として指定した。反射的標準環の相対Projは滑らかなsmall解消で、そのHodge粗商は既存Δ7と同定した。現在は、先行研究との差分、h≥31の二次元欠損加群のCM性と非被約な台の厚み、負の制限の有限長障害を優先する。具体的には `e7def:all-presentations` の小さいnの行列をQ0境界上で簡約し、研究ノートの有限文字計算で独立照合する。既存のHKL大域比較と特殊cuspのscheme構造は別の幾何課題として維持する。

- E7の57元の最小加群関係は3248本として解決し、全指標環の最小関係の最高重さ510も確定した。全hの関係核の直和分解により、必要な基本計算はC1の116式・重さ56までに帰着する。次は、この具体的な構成と先行研究の比較、自明指標の重さ56以上の最小関係のうち応用に必要な部分、1653積の効率的な69変数表示を優先する。積の三族の係数公式と全核性は既にあり、全展開や高次syzygyの一律列挙を公表の必須条件にしない。
- Looijengaの全粗模型の同定とquartic HKLの接表現・制限Rees模型は完成した。指定HKL閉包とBB収縮を比較した後に、weighted stable elliptic K3やKSBAとのmoduli的同定・全境界stackを検討する。
- 疎な関係は混合一次A_1の210自由基底から1260列を復元・検算する手法を保持する。純八次32元342関係と全5356奇数積を再利用する。全重さ168の215,958,656,370単項式の列挙は行わない。詳細は研究ノート第2節を正本とする。
- E6のdet部分の最小族とFourier–Jacobi絶対規格化は、特定の幾何・算術応用が必要とする時に優先度を上げる。現状の定数倍までの判別式定理や全指標環の構造の公表を止めない。

再開は本方針→研究ノートの公表比較→A/Bの序論と該当証明。`certificates/manifest.json` と `scripts/restore_certificates.py` により現行18入力を復元し、依存はrequirements.txt、任意の高速化だけC++17を使う。既存の重さ58全関係・syzygyの再生成には約2.6GiB出力・約7.6GiB最大メモリの計測があり、目的なく全再実行しない。旧会話や旧bundleを再開の前提にしない。2026-11-29にA v0.40を208頁、B v0.48を171頁としてLuaLaTeX・latexmkで再組版し、両稿の最終logに未解決参照・引用とOverfull boxがないことを確認した。Bの摘要・序論・標準解消・欠損・例外集合・Hodge商・文献の16頁、Aの文献1頁を画像確認した。全頁の目視や全証明の再監査とは区別する。個別の数学的確認範囲は研究ノート第5節を正本とする。

## 4. 一般原則・保存許可（研究固有の課題とは区別）

数学的重要性、新規性、理解の深化、応用、正確性、実現可能性を総合して目標を柔軟に改める。重要な変更では元の目標の解決部分と残存部分、現在の理由だけを記す。
証明済み・仮定付き・未完成・予想・計算を区別し、仮定、依存結果、証明箇所、未解決を明示する。原稿の存在、今回の論理点検、計算、形式証明は別状態とする。新規性を未確認のまま主張しない。
一次文献の実際の仮定と参照箇所を確認し、公表稿のIntroductionで既知結果と本研究の貢献を比較する。外部PDF・検索結果は大量収録しない。
現行研究一式は本方針・ノート・主稿と最小限の再現資産で構成し、日付・版・参照を整合させる。既存の有効な証明を軽量化の名目で捨てず、日誌・旧版・重複・生成物は蓄積しない。
本repoのmainを正本とし、通常コミット・mainへの保存は承認不要。長時間作業は15〜30分ごとを目安に保存する。他者の変更を保持し、force pushとActionsは使わない。PDFは非追跡、LuaLaTeX/latexmk/VS Code設定を維持する。
Libraryへの二重保存・ZIPは不要で、push不能時の緊急保存または明示依頼時だけ用いる。既存Libraryファイルを削除しない。
研究の区切りでは本repoを先に保存し、植田側でresearch-hubの該当項目を実際の到達点と資料確認日に更新する。詳細の二重管理は避け、保存とhub反映、論理点検・計算・組版の成否をそれぞれ報告する。


