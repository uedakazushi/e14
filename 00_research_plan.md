# U⊕E6 偏極K3曲面の保型形式環：研究方針

2026-11-29 / v1.41

## 1. 研究固有の目標と公表方針

`P=U⊕E6(-1)`、`Q=P^⊥=2U⊕E8(-1)⊕A2(-1)`、`Γ=Õ⁺(Q)` とする。自明指標環 `R=A(Γ)`、偶数部分 `A`、奇数部分 `M`、determinant指標を含む全環 `𝒜` を区別する。目標は、この具体例を通して、保型形式環の構造と周期空間のコンパクト化の関係を、再利用できる定理と検証可能な構成で明らかにすることである。

**二本の独立した公表稿へ分割した。** A「保型形式環とCohen–Macaulay欠損」の主原稿は [papers/e14.tex](papers/e14.tex)、B「modular stacksとコンパクト化」は [papers/e14-compactifications.tex](papers/e14-compactifications.tex) で、Aはv0.40、Bはv0.42である。各稿に本文、abstract、序論、残る問題、AI statement、文献を備える。長い証明を重複させず、Aの共通基礎をBの短い準備節で仮定・記法・定理番号付きで引用する。各稿を単独で組版でき、相手のauxファイルを必要としない。

分割の理由は、環の次数付き欠損と最小生成、全境界でのsmall収縮と慣性が異なる中心問題を持つことである。Aの本文は周期比較、係数環、欠損、生成の認証、判別形式、有限表示を中心にし、Plücker模型・境界の導手・純八次・固定係数次数の有効な証明は査読対象の数学的補論として保持する。Bは定性的な係数表示から進み、232生成元や大規模な全関係計算に依存しない。AからBへの証明上の参照はなく、Aの序論でBを紹介する文献参照は証明の依存ではない。

元の有限表示目標は232最小生成・全核を指定する有限行列式・判別式の非零定数倍までの同定として原稿に保持した。境界比較では、内部グラフをLooijengaのarrangement blowupと明示的に同定し、**被約境界Z∂の全域での正規性とZ∂≅J14**を証明した。全ての被約cusp fiberも正規であり、三種類の重み付き射影曲面そのものとなる。一般jの実際の局所環はB=Cで、境界のS2問題は解決した。全最小関係表の展開、Fourier絶対規格化、全scheme fiber、完全な境界stackは追加研究であり、公表の一律の条件にはしない。

周期比較と全境界への射の延長の主要依存を重点点検し、標識変更群、正重みHartogs、有限BB延長と像の正規性、全非最小係数での高Veroneseのbasepoint-freenessを明示した。これは全稿の全証明の再監査・形式検証を意味しない。現時点では、**先行研究との差分の確定、残る核心入力の確認と二稿の読みやすさ**を優先する。境界正規性の証明では、具体的なRees座標・正則埋込み・tameな形式函数の各入力を監査する。

著者は Kenji Hashimoto、Kazushi Ueda。具体的成果の先行性・人間による最終チェック・共著者の公表承認は未確定である。現在のproof/checkerの存在を、その完了と読み替えない。公開範囲や著者表示は維持する。

### 二つの論文の中心定理

| 論文単位 | 中心に置く三群の結果 | 支える結果・資料 |
| --- | --- | --- |
| A：保型形式環とその欠損 | 係数環との同定と232最小生成／全中間局所コホモロジー・Buchsbaum性・全Veronese分類／係数判別式とBorcherds積の同定 | 有限帰着と認証、関係上界168と行列式表示、必要な標準加群・導手の証明。小さい明示例は本文、独立に価値ある部分環・純八次・固定係数次数は数学的補論へ配置する |
| B：modular stacksと二つのコンパクト化 | 全域の二段階変更・small収縮・例外集合／全jのLuna商・有理特異点と非Q-Gorenstein性・被約境界と全cusp fiberの正規性／orbifold・Hodge stack・粗空間でのE7/E8層の相違 | 群・Hodge次数・周期比較を正確に引用し、定性的な係数表示から進む。Bの主張を232生成元や全syzygyの大規模計算に依存させない |

Aの有限表示は零式・重複を含む41,885,662,469個の行列式添字を指定する。これは完全性の理論であり、実用的な最小関係表を全展開したという主張ではない。全展開は公表計画から外し、主定理の価値を正確な構造・最小生成・再現可能性で説明する。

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
| 全内部と射影的な双有理グラフ | pure-bidegree invariantのloweringから全最小E8を覆うplinth sliceを構成。内部グラフはCartier flagの(2,3) filtrationの変更の粗空間であり、通常orbifold arrangement blowupの粗空間にも一致する。両方向の不定集合はBB8とC。全グラフの二因子はBB7とBB8×C。W側の全被約fiberはpでBB7、Cの他の点でBB8、C外で一点。 | `e8global:interior-graph`, `loo:interior-arrangement`, `e8global:compactified-divisors`, `e8global:global-indeterminacy` |
| 二段階の大域的解消射と例外曲面 | pのE7重みとC1のE8重みの二段階変更W2から、全グラフへのprojective small Q-factorialization hを構成。例外集合はS7=Nor Bl_(r³,b²)P(1,2,3)で、全境界点へ被約P¹を収縮する。一般収縮曲線でK_W2·F=29、全グラフは有理特異点を持ちCMだが非Q-Gorenstein。R^i h_*O_W2=0 (i>0)。K_W2のh-amplenessからW2は全反射的標準環の相対Projで、この性質を持つsmall Q-Gorenstein模型として一意。 | `e8global:projective-resolution`, `e8global:qfactorialization`, `e7bd:section`, `cusp:graph-rational-singularities` |
| 端点とscheme fiber | qの粗局所模型はA⁶×(A⁶/μ3)、Cのidealは61最小生成元。内部graphの被約fiberはpでM7、他でM8。一般E8上の横断scheme fiberの長さはC一般点で2、qで3。p近傍は二段階の厳密多項式座標で記述。 | `curve:q-ideal`, `curve:two-step`, `curve:fiber-thickness` |
| 被約境界と全cusp fiber | 鏡のQ-Cartier比はE6で1:27、E7で1:57。全グラフの被約境界は正規でZ∂≅J14=Nor Bl_(a³,b²)P(1,3,4,6)。全被約cusp fiberも正規で、一般およびj∞ではP(1,2,3)、j0ではP(1,1,2)、j1728ではP(1,3,4)。H¹(O)=H²(O)=0。境界射の多重度は3・2。 | `bdry:qcartier-ratio`, `bdry:e7-nonqfactorial`, `cusp:boundary-normalization`, `cusp:fibers`, `cusp:multiplicities`, `cusp:normal-away-p`, `cusp:boundary-normality` |
| 境界の局所商とscheme fiber | 閉軌道とLuna sliceから負重み(1,2,2,3,3,4,4,5,6)、E6/E7/E8の正方向3/2/1を求める。BB6・BB7は境界で非Q-Gorenstein。Δ7→BB7とhのj0 fiberは一般横断長さ4、j1728では2であり、S7上の多重度3とは区別する。 | `csl:section` |
| Hodge線束の欠損と双対性 | P(R)の中間Hodge cohomologyはH¹(O(3))=Cのみ。P(𝒜)ではH¹(O(3))とH¹¹(O(9))が各Cで、ω=O(12)のSerre pairingにより双対。粗空間では次数付き層として読む。 | `can:hodge-deficiency`, `can:hodge-serre-duality` |
| 周期比較 | 適合small cone、相対Weierstrass回復、H2/H6の同変比較、Hartogs延長によって `R≅A(Γ)`。stable/fullとHodge lineを区別する。 | `per:ring-comparison`, `bor:projective-groups` |
| 生成元と全有限表示 | Rは232元・最大51、Aは153元・最大54、MはA上103元・最大51で最小生成。全関係上界はR168、A166、M171、J=q5Mでは184。整数行列式で全核を指定する。 | `odd:minimal-generators-and-relation-bounds`, `inv:source-border-determinants`, `odd:source-module-determinants` |
| 全生成の計算的入力 | 偶数395成分87128次元、奇数297成分80282次元の全有限判定を保存証明書で認証。構造上界136/135と既知58以下の非分解性を合わせる。低奇数の評価像1211と実商1232次元は同一視しない。 | `inv:direct-even-generation-certified`, `odd:direct-generation-certified` |
| Borcherds判別式 | Φ168の零因子はH2+27H6、Δt=CΦ168²。H6は原始ノルム−6・divisibility3。重さ7の障害形式が比1:27を強制する。Cの値は未決定。 | `bor:explicit-product`, `bor:all-supported-products`, `bor:global-coefficient-discriminant`, `bor:det-module` |
| 環の構造 | AはCM。R・Mの中間局所コホモロジーはH²=C(−3)だけで、標準加群は深さ12。RはBuchsbaum不変量66。𝒜はH²=C(−3), H¹²=C(−9)、不変量67。全VeroneseのCM・Gorenstein性を決定する。 | `can:modules`, `odd:full-local-cohomology`, `odd:veronese-cm`, `can:det-cover-buchsbaum` |
| 奇偶被覆と境界 | `J=(q5²A:V14)=q5M` からRを回復する。A[q5]と導手はCM、その正規化Rは非CM。局所模型・有限基礎環・正規化の停止保証を保持する。 | `can:odd-colon-reconstruction`, `can:cm-order-noncm-normalization`, `inv:fixed-colon-effective-steps` |
| 具体的な小さい表示 | 全5356奇数積、Jの103生成式、AのP23最小214元、純八次全環32元342最小関係、偶数環の混合一次部分A_1の210自由基底を構成。A_2の735自由基底の存在・シフトは理論による。A_3は非CM。 | `odd:all-products-certified`, `inv:parameter-module-completion`, `inv:pure-octic-full-ring`, `inv:mixed-one-free-certified` |
| determinant部分 | 全指標環にも生成重さ304・全関係608以下の冗長な有限表示がある。det部分の最小族は未決定。 | `bor:short-cover-tor`, `bor:source-full-cover` |

全次数の最小関係表・全syzygyを計算したという主張はしない。混合係数を含む全Rの重さ別の明示計算は58以下であり、全核を指定する行列式表示は別の数学的論証による。純八次全環には全最小表示がある。局所コホモロジーの論証、有限体小行列式によるQQ独立性、源の整数恒等式、保存入力のhash検査をそれぞれ区別する。


## 3. 公表価値を高める優先順位と着手方法

### 優先0：先行研究との差分と公表の中心を確定する

二稿の三群の主定理は、それぞれの序論と証明へ配置済みである。Bの [準備節](papers/sections/geometry_foundations.tex) はAの定性的入力、Hodge規約、最小性、下降作用素、二つのchartを再述する。参照番号はAのv0.40に固定し、Aの番号が変わる編集では照合する。原稿の独立組版と数学的独立性は別であり、Bは明示したAの周期・係数比較を入力とする。

**確認した核心。** 局所cohomologyのVdB/BWB次数に加え、`per:ring-comparison` のsmall cone、標識変更群、H2/H6のHodge比較、両方向のHartogs延長を点検した。`coarse:bb-closed` ではp=(u,v)=0の成分を正次数局所化が除くこと、Yu–Zheng A.6の有限延長と本稿で証明する像の正規性を区別した。`e8global:projective-resolution` では全非最小E8係数を含む高Veroneseのbasepoint-freenessと有限商への降下を点検し、境界の正規性への循環を除いた。標準的な二補題の明文化を新しい一般理論として扱わない。

**新規性の最優先比較。** 内部のグラフは `loo:interior-arrangement` によりLooijenga §7の既知のarrangement blowupをHodge重さと係数で記述したものと確定した。S3不変式から(2,3)、残余involutionから一般粗重み(1,3)を得る。原典Lemma 7.1の有限level、§7のblowupの定義、Theorem 7.4の収縮と両射を照合した。LO2019の内部coarse包含も既知である。今後の比較は、境界を含むsemitoric変更とW2/h、及びquartic HKLの横断Rees代数へ集中する。LO2018・ADL2023の三格子はZ7・Z8・Z9、壁はa=1/6・1/7・1/9だが、12次元W14と6次元quartic GIT中心W6は別である。境界の全局所環とsmall収縮の先行性は未確定であり、座標式が文献にないことだけを新規性の根拠にしない。

残る証明確認では、Aの有限帰着から認証への鎖とBのLuna適用・E7非Q-factorial性の依存を、必要な入力に限定して点検する。大規模な生成・関係計算を目的なく全再実行せず、必要な証明書と未検証の仮定を優先する。数学的な誤りが見つかれば依存先・要約を同時に訂正する。

### 達成した追加命題と公表上の役割

**境界の正負chamberとcanonical modifications。** `phase:global-qcartierizations` で鏡の両符号の反射的因子環を大域的に有限生成と証明した。正の模型とΔ7→BB7は全域でcanonical、全境界でterminalかつ相対K-ampleである。`phase:canonical-modifications` に相対canonical Projの同定を置く。`phase:w2-positive-factorization` は三つの係数gaugeによりW2を正の模型のE8中心の(1,3)変更へ同定する。`phase:graph-cox-local` はHodge類と全切断環により実際の正規化グラフをCox wallとして求める。一般j（∞を含む）のh scheme fiberは全閉点で被約P¹であり、残る全閉点の冪零構造は特殊二値である。これらは抽象的なLooijenga全体同定に依存しない。


**W2の内在的特徴付け。** `canonmodel:graph-canonical-proj` は全m≥0で h_*ω_W2^[m]=ω_Bbar^[m] を乗法と両立させ、全反射的標準環の有限生成とW2≅relative Projを証明する。Veronese部分から各剰余次数の有限加群性も確認した。small・projective・正規Q-Gorenstein・K相対ampleという性質の中で一意であり、比較模型にQ-factorial性は不要。一般原理自体は標準的で、価値は具体的な全域模型がその仮定を満たす点にある。canonical singularityは未確認なのでcanonical modificationとは呼ばない。

**欠損のHodge cohomology。** `can:hodge-deficiency` と `can:hodge-serre-duality` は、P(R)のH¹(O(3))、det被覆のH¹(O(3))とH¹¹(O(9))、標準次数12による完全pairingを与える。既存のČech代表c/(uv)は主束上で読む。次数付き局所コホモロジーとProjの比較、Serre双対性自体は既知の一般論である。粗空間上のO(3)の可逆性を仮定せず、Veroneseにより粗Projが同型でもHodge stackが変わり得ることを保つ。

**鏡比と標準類。** `canonmodel:mirror-canonical-ratios` は、一般一次元cuspの局所因子類群で反射因子公式から13=(27−1)/2、28=(57−1)/2を導く。Luna sliceの独立な計算との整合性を説明するもので、大域的な因子同値へ拡張しない。

### 優先1：全境界正規性の入力を監査し、境界比較を具体化する

`cusp:boundary-normality` によりn:J14→Z∂は全域で同型である。全jの被約cusp fiberは正規な重み付き射影曲面で、欠損Qとδ_jは零。これは有限全単射性やnormal bundleの符号だけからの推論ではない。実際のweighted Rees座標によりstrict transformを通常blowupの滑らかな商stackとして埋め込み、positive phaseとのscheme theoreticな交叉を確認した上で、idealの付随次数付き加群と形式函数を用いる。

監査箇所は、特殊j=0,1728のμ3・μ2を含む二chart、source/targetの安定化群、二つのgaugeによるpositive-phase stackの同定、propernessを保つ標的の縮小、ideal filtrationのcofinal性である。tameな粗射でidealの冪が常に可換とは仮定せず、stack上でm_z-adic系と比較してから完全なpushforwardを用いる。本文の補題と係数checkerの保証を区別する。

一般jの未正規化像はB0⊂Cで導手ε⁴Cを持つが、実際の環はB=Cと確定した。有限余長中間環の完全分類、半正規性、Buchsbaum性、任意欠損の比較例は [補助研究ノート](notes/boundary_intermediate_rings.md) に証明付きで保持する。これを第三の公表稿へ自動的に分割せず、境界正規性の証明を短く理解するための障害として使う。

次の幾何比較では、J14とS7、二段階変更の実際のRees代数、相対標準Projの一意性を入力としてLooijengaの全semitoric模型との射を検討する。hの特殊二値の全閉点の追加冪零構造、πの全scheme fiber、全境界stackは発展課題とし、公表の一律の条件にしない。被約fiberの正規性、境界射の多重度3・2、h/Δ7の一般横断長さ4・2は区別する。

### 優先2：二本の公表稿の完成度と再現性を上げる

Aの主定理・有限帰着・認証原理を本文に、詳細な部分環と導手・純八次・固定係数次数を数学的補論に置いた。Bは短い準備節と独立した序論・証明を持つ。必要な証明を削らず、初出記号・相互参照・文献の適用範囲を整合させる。各稿の中心結果と読者が定まってから投稿先を選ぶ。

新しい境界の局所環計算は既存の `verify_cusp_local_models.py` に統合し、係数の重み下界と二つのRees chart、cotangentの係数84と−10/3を厳密に検算した。有限性・正規化・unramified性・有限商への降下の証明は本文にあり、checkerのPASSと区別する。既存の大規模全生成・関係証明書はこの分割時には再実行していない。組版・視認・参照の実際の確認範囲は研究ノート第5節を正本とする。

人間と共著者の確認対象は二稿の中心定理、外部定理の適用、再現資産の三つに分ける。AI statementを維持し、公表承認を編集・保存から推定しない。一方の追加研究が停滞しても他方の公表準備が進む構成とする。

### 発展課題と再開に必要な入力

- E7のCM/欠損は、まず係数incidenceの正規化・全正則環との同定・Hodge次数を確認する限定的な試行とする。E8の既知多項式環を基準に、有限重みchamberとHilbert相反を照合する。全次数の環の同定をinterior Cartier flagから推定せず、大規模な新生成元計算へ広げない。
- 内部のarrangement同定は完成した。Looijengaの全semitoric模型とW2/hの明示的比較は、境界の局所環と相対標準Projを照合して進める。quartic K3の既知HKLとの関係、weighted stable elliptic K3やKSBAとのmoduli的同定、全chamber・全境界stackは、その後の研究候補とする。
- 疎な関係は混合一次A_1の210自由基底から1260列を復元・検算する手法を保持する。純八次32元342関係と全5356奇数積を再利用する。全重さ168の215,958,656,370単項式の列挙は行わない。詳細は研究ノート第2節を正本とする。
- det部分の最小族とFourier–Jacobi絶対規格化は、特定の幾何・算術応用が必要とする時に優先度を上げる。現状の定数倍までの判別式定理や全指標環の構造の公表を止めない。

再開は本方針→研究ノートの公表比較→A/Bの序論と該当証明。`certificates/manifest.json` と `scripts/restore_certificates.py` により現行18入力を復元し、依存はrequirements.txt、任意の高速化だけC++17を使う。既存の重さ58全関係・syzygyの再生成には約2.6GiB出力・約7.6GiB最大メモリの計測があり、目的なく全再実行しない。旧会話や旧bundleを再開の前提にしない。

## 4. 一般原則・保存許可（研究固有の課題とは区別）

数学的重要性、新規性、理解の深化、応用、正確性、実現可能性を総合して目標を柔軟に改める。重要な変更では元の目標の解決部分と残存部分、現在の理由だけを記す。
証明済み・仮定付き・未完成・予想・計算を区別し、仮定、依存結果、証明箇所、未解決を明示する。原稿の存在、今回の論理点検、計算、形式証明は別状態とする。新規性を未確認のまま主張しない。
一次文献の実際の仮定と参照箇所を確認し、公表稿のIntroductionで既知結果と本研究の貢献を比較する。外部PDF・検索結果は大量収録しない。
現行研究一式は本方針・ノート・主稿と最小限の再現資産で構成し、日付・版・参照を整合させる。既存の有効な証明を軽量化の名目で捨てず、日誌・旧版・重複・生成物は蓄積しない。
本repoのmainを正本とし、通常コミット・mainへの保存は承認不要。長時間作業は15〜30分ごとを目安に保存する。他者の変更を保持し、force pushとActionsは使わない。PDFは非追跡、LuaLaTeX/latexmk/VS Code設定を維持する。
Libraryへの二重保存・ZIPは不要で、push不能時の緊急保存または明示依頼時だけ用いる。既存Libraryファイルを削除しない。
研究の区切りでは本repoを先に保存し、植田側でresearch-hubの該当項目を実際の到達点と資料確認日に更新する。詳細の二重管理は避け、保存とhub反映、論理点検・計算・組版の成否をそれぞれ報告する。

