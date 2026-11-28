# U⊕E6 偏極K3曲面の保型形式環：研究方針

2026-11-28 / v1.35

## 1. 研究固有の目標と現在の重点

`P=U⊕E6(-1)`、`Q=P^⊥=2U⊕E8(-1)⊕A2(-1)`、`Γ=Õ⁺(Q)` とする。二つの中心目標は、自明指標環 `R=A(Γ)` の具体的な有限表示と、係数判別式のBorcherds積表示である。偶数部分 `A`、奇数部分 `M`、determinant指標を含む全環 `𝒜` を区別する。

現在の重点は、周期orbifold・正則保型形式環のstacky Proj・Looijengaの有理型多項式環の比較を、格子増大と具体的な双有理模型で完成することである。既存の有限表示と判別式の成果は保持し、共著者と読者が検証できる公表稿として整える。最小232元の全生成、整数行列式による全関係の指定、判別式の非零定数倍までの同定は原稿の定理として得られている。混合関係の疎な全係数展開・最小化、det部分の最小表示、Fourier絶対規格化は残る。これらの追加計算と、既存定理の公表準備を区別する。

著者は Kenji Hashimoto、Kazushi Ueda。主原稿は本文を持つ [papers/e14.tex](papers/e14.tex) であり、一つの論文として維持する。証明・具体例を保持し、序論では係数表示・判別式・局所コホモロジーに加え、二種類のmodular stack、粗modular varieties、E7/E8部分とコンパクト化の関係を示す。具体的構成の新規性と共著者の公表承認は未確定である。人間による数学的主張・証明・計算結果・引用文献の最終チェックは未実施であり、主原稿のAI statementに明記する。

### 達成基準

- 群、Hodge重さ、指標、二つの被覆を固定した正確な主定理と十分な証明。
- 全生成性の有限帰着と計算証明書、関係イデアルの完全性の数学的証明。
- 判別因子の支持・重複度・Borcherds入力と、規格化の未決定部分の区別。
- 周期orbifoldの代数化、Hodge線束による相対coarse化、E7/E8部分の群・慣性・正規化を含む正確な比較。
- Looijengaの有理型多項式環の群・極・重みの固定、二方向のweighted blowupの成立範囲と大域的未解決箇所の区別。
- 粗空間のBB閉埋め込み・特異点・Cartier指数と、stackの対応する性質を区別した定理。
- 先行研究の仮定と参照版を確認したIntroduction、再開・再検算できる軽量な現行資料。

## 2. 到達点と保証の種類

詳細な主張・依存の台帳は [研究ノート第1節](notes/research_notes.md#1-主張の依存と次の作業)、証明の正本は主原稿に置く。以下の「証明」は数学的な論証を指し、形式証明器による確認を意味しない。

| 対象 | 現在の結論 | 主稿の定理・命題ラベル |
| --- | --- | --- |
| 周期orbifoldとstacky Proj | [D/Γ]をneat levelから滑らかなseparated DM stackとして代数化。modular interior上のqはdual Hodge frameの相対coarse射で、Hodge characterのkernelを除く。H2のμ2は消え、H6のμ2は残る。rootとcanonical stackで回復できる。 | `stk:algebraicity`, `stk:relative-coarse`, `stk:reconstruction` |
| E7/E8部分stack | orbifold上H6の正規化はX7、Sing_red(H6)=X8×BS3は滑らかな余次元2の閉stack。X8からの射は次数6、X7上の逆像はX8×Bμ2で次数3。相対coarse後はY8⊂Y7⊂Y6がCartier因子の列で、合成は余次元2 regular immersion。境界は含まない。 | `stk:e-strata-theorem`, `stk:e-normal-bundle`, `stk:enhancement-closed` |
| 有理型環とweighted blowup | H6に極を許す環はLooijengaの既知の13変数多項式環T。t1 chartの一点pのstacky weighted blowup（重み2,6,8,10,12,14,16,18,20,22,26,30）の開部分を、Rのstacky Projのn≠0部分と同定。正則環への線形系にはP(1,3)型の基底曲線がある。 | `loo:polynomial-ring`, `loo:weighted-blowup`, `loo:base-curve` |
| 粗空間とBBコンパクト化 | M8⊂M7⊂M6はBB境界まで閉埋め込み。還元群のincidence商の正規性とYu–Zhengの有限延長を使用。三者は有理・有理特異点を持ち、被約境界は共通のP¹。内部はQ-factorialだがμ4周期点ではCartier指数2、codim2 idealは13最小生成元。 | `coarse:bb-closed`, `coarse:cusps`, `var:rational-singularities`, `var:mu4-counterexample` |
| 全内部と射影的な双有理グラフ | pure-bidegree invariantのloweringから全最小E8を覆うplinth sliceを構成。内部グラフはCartier flagの(2,3) filtrationの変更の粗空間。両方向の不定集合はBB8とC。全グラフの二因子はBB7とBB8×C。W側の全被約fiberはpでBB7、Cの他の点でBB8、C外で一点。 | `e8global:interior-graph`, `e8global:compactified-divisors`, `e8global:global-indeterminacy` |
| 二段階の大域的解消射 | pのE7重みのpoint blowup、Cのstrict transformのE8重みのcurve blowupから正規射影的W2を構成。正則形式の高い共通次数からμ:W2→BB6とprojective small birational h:W2→全グラフを得る。第二例外因子はBB8×Cへ同型、第一例外因子はBB7へ非自明に収縮する。hはQ-factorializationで、グラフ自体は非Q-factorial。 | `curve:global-candidate`, `e8global:projective-resolution`, `e8global:second-exceptional-isomorphism`, `e8global:global-reduced-fibers`, `e8global:qfactorialization`, `bdry:two-step-obstruction` |
| 端点とscheme fiber | qの粗局所模型はA⁶×(A⁶/μ3)、Cのidealは61最小生成元。内部graphの被約fiberはpでM7、他でM8。一般E8上の横断scheme fiberの長さはC一般点で2、qで3。p近傍は二段階の厳密多項式座標で記述。 | `curve:q-ideal`, `curve:two-step`, `curve:fiber-thickness` |
| 境界の因子と三次元多様体 | 一般一次元cuspでE6の二鏡のQ-Cartier比は1:27、E7では1:57。BB6・BB7は非Q-factorial、BB8はWPS。W内の境界三次元多様体の正規化はP(1,3,4,6)、境界graphはNor Bl_(a³,b²)。一般cuspの曲面比較はP(1,1,2)の(1,3)変更とP(1,2,3)への収縮。 | `bdry:qcartier-ratio`, `bdry:e7-nonqfactorial`, `bdry:threefold-normalization`, `bdry:cusp-surfaces` |
| 周期比較 | 適合small cone、相対Weierstrass回復、H2/H6の同変比較、Hartogs延長によって `R≅A(Γ)`。stable/fullとHodge lineを区別する。 | `per:ring-comparison`, `bor:projective-groups` |
| 生成元と全有限表示 | Rは232元・最大51、Aは153元・最大54、MはA上103元・最大51で最小生成。全関係上界はR168、A166、M171、J=q5Mでは184。整数行列式で全核を指定する。 | `odd:minimal-generators-and-relation-bounds`, `inv:source-border-determinants`, `odd:source-module-determinants` |
| 全生成の計算的入力 | 偶数395成分87128次元、奇数297成分80282次元の全有限判定を保存証明書で認証。構造上界136/135と既知58以下の非分解性を合わせる。低奇数の評価像1211と実商1232次元は同一視しない。 | `inv:direct-even-generation-certified`, `odd:direct-generation-certified` |
| Borcherds判別式 | Φ168の零因子はH2+27H6、Δt=CΦ168²。H6は原始ノルム−6・divisibility3。重さ7の障害形式が比1:27を強制する。Cの値は未決定。 | `bor:explicit-product`, `bor:all-supported-products`, `bor:global-coefficient-discriminant`, `bor:det-module` |
| 環の構造 | AはCM。R・Mの中間局所コホモロジーはH²=C(−3)だけで、標準加群は深さ12。RはBuchsbaum不変量66。𝒜はH²=C(−3), H¹²=C(−9)、不変量67。全VeroneseのCM・Gorenstein性を決定する。 | `can:modules`, `odd:full-local-cohomology`, `odd:veronese-cm`, `can:det-cover-buchsbaum` |
| 奇偶被覆と境界 | `J=(q5²A:V14)=q5M` からRを回復する。A[q5]と導手はCM、その正規化Rは非CM。局所模型・有限基礎環・正規化の停止保証を保持する。 | `can:odd-colon-reconstruction`, `can:cm-order-noncm-normalization`, `inv:fixed-colon-effective-steps` |
| 具体的な小さい表示 | 全5356奇数積、Jの103生成式、AのP23最小214元、純八次全環32元342最小関係、偶数環の混合一次部分A_1の210自由基底を構成。A_2の735自由基底の存在・シフトは理論による。A_3は非CM。 | `odd:all-products-certified`, `inv:parameter-module-completion`, `inv:pure-octic-full-ring`, `inv:mixed-one-free-certified` |
| determinant部分 | 全指標環にも生成重さ304・全関係608以下の冗長な有限表示がある。det部分の最小族は未決定。 | `bor:short-cover-tor`, `bor:source-full-cover` |

全次数の最小関係表・全syzygyを計算したという主張はしない。混合係数を含む全Rの重さ別の明示計算は58以下であり、全核を指定する行列式表示は別の数学的論証による。純八次全環には全最小表示がある。局所コホモロジーの論証、有限体小行列式によるQQ独立性、源の整数恒等式、保存入力のhash検査をそれぞれ区別する。

## 3. 優先順位と具体的な着手方法

### 優先1：境界収縮の例外集合とstackの共通模型

`e8_global_modification.tex`、`curve_endpoint_models.tex`、`boundary_modifications.tex` を先に読む。全最小E8点のplinth slice、全modular interiorのグラフ、両方向の不定集合、境界までの二因子、射影的な二段階変更W2と全グラフのprojective small Q-factorialization hは証明済みであり、W側の全被約fiberも境界を含めて決定した。元の「局所変更を特殊E8点へ貼る」課題は解決した。今は、存在を得たhの非自明な境界収縮を明示することを中心に置く。

第一例外因子Δ7はE7の有理型重み付き射影空間の一点weighted blowupであり、h|Δ7はBB7へ写る。Δ7はQ-factorial、BB7は一般cuspで非Q-factorialなので、正次元fiberが必ず存在する。hの非同型部分はΔ7内に限られる。一方、第二例外因子Δ8はBB8×Cへ同型に写る。この区別を出発点とし、Δ7内の非最小係数と境界三次元多様体B14の正規化P(1,3,4,6)を使って、被収縮部分・scheme fiber・二因子との交叉を求める。一般cuspのP(1,1,2)とP(1,2,3)を結ぶ曲面計算は入力として利用できるが、十二次元ambient graph全体の同定を代用しない。

次に特別なj値と零次元cuspを調べる。既知の共通BB境界P¹と不定曲線C≅P¹は異なる曲線であり、同一視しない。境界のQ-Cartier条件はE6で1:27、E7で1:57である。二段階W2を全グラフと同型とする方法はこの非Q-factorial性で排除されるため、収縮を含む模型として進める。

stack側では、内部のCartier flagと法線重み(2,3)を保持し、Hodge frameによる相対coarse化とroot・canonical操作を追跡する。P(2,3)→P(1,3)はpのroot2で、積への射にkernel inertiaがある。coarse graphとstacky weighted blowupを同一視せず、境界stackの埋め込み・慣性、base ideal全体の非被約構造、全次数のrestriction全射性は独立した課題とする。

一般入力はBaily–Borel・Milne・Geraschenko–Satriano・Looijenga・Yu–Zheng・Boutot/Grebである。具体的構成の新規性は未確認。checkerは整数格子・有限群・多項式恒等式を検算するもので、Torelli・代数化・GITの一般理論や全グラフの正規性の機械証明ではない。

### 優先2：公表稿の確認

序論の六つの定理から証明へ進み、群と重さ、外部定理の仮定、証明書の対象範囲を照合する。非多項式性はShvartsman–Vinberg・Wang、neat群やSiegelの非CM例はTsuyumine、共変式のCM判定はVan den Berghの既知結果として扱う。Nagano–UedaのU偏極、Hashimoto–UedaのU⊕E8偏極との方法上の関係を明示し、本格子の具体的な結果の先行性は別に確認する。編集・計算・公表承認を混同しない。

原稿の構成は [papers/README.md](papers/README.md)、実行手順は [scripts/README.md](scripts/README.md)、最新の点検と未実施事項は [研究ノート第5節](notes/research_notes.md#5-計算組版の確認範囲) を参照する。公表稿に作業日誌や全コマンド一覧を追加せず、本文には必要な証明と再現資産への参照を置く。

### 優先3：混合関係の疎な係数を構成する

`inv:mixed-one-free-certified` の210自由基底から、42生成元との1470個の積をT7座標へQQで展開し、残る1260列を源恒等式として検査する。その後A_g上で最小化する。P8上のBetti数162対162と最高シフト82/142は既知であり、微分行列の検査条件として使う。混合二次は先に735基底を構成する必要があり、混合三次以降へ自由性を仮定しない。

全Rでは全5356奇数積、純八次32元342関係、P23上の214最小生成元を再利用する。重さ168の全単項式は215,958,656,370個あるため、二重次数・有限商・加群構造で圧縮する。商の関係をパラメータ倍まで持ち上げ、QQで復元した係数を源で検査する。M側では35次元のTor1補正が必要であり、低商H0の21次元と区別する。詳細は研究ノート第2節を正本とする。

### 優先4：determinant部分と規格化

`bor:source-full-cover` の冗長な有限表示から、境界極の加群・全Hilbert級数を使って最小族を抽出する。重さ8・10・13のliftとΦ168の規格化は、残差二形式とcusp座標を固定してFourier–Jacobi係数を比較する。U⊕E8への特殊化ではHashimoto–Ueda、Sakai、Clingher–Malmendier–Williamsの参照版を確認する。裸の係数式の一致をHodge lineや全周期比較の証明に置き換えない。

### 再開に必要な入力

`certificates/manifest.json` と `scripts/restore_certificates.py` により現行18件を復元する。生成元表・加群表・基底語・pivot・有限QQ代数・積表示だけを不可欠な入力として保持し、旧会話・旧提案ファイルを前提にしない。計算依存はrequirements.txt、任意の高速化だけC++17。大規模な重さ58の全関係・syzygy再生成は約2.6GiBの出力と約7.6GiBの最大メモリを要した既存計測があるため、目的なく全再実行しない。

## 4. 一般原則・保存許可（研究固有の課題とは区別）

数学的重要性、新規性、理解の深化、応用、正確性、実現可能性を総合して目標を柔軟に改める。重要な変更では元の目標の解決部分と残存部分、現在の理由だけを記す。
証明済み・仮定付き・未完成・予想・計算を区別し、仮定、依存結果、証明箇所、未解決を明示する。原稿の存在、今回の論理点検、計算、形式証明は別状態とする。新規性を未確認のまま主張しない。
一次文献の実際の仮定と参照箇所を確認し、公表稿のIntroductionで既知結果と本研究の貢献を比較する。外部PDF・検索結果は大量収録しない。
現行研究一式は本方針・ノート・主稿と最小限の再現資産で構成し、日付・版・参照を整合させる。既存の有効な証明を軽量化の名目で捨てず、日誌・旧版・重複・生成物は蓄積しない。
本repoのmainを正本とし、通常コミット・mainへの保存は承認不要。長時間作業は15〜30分ごとを目安に保存する。他者の変更を保持し、force pushとActionsは使わない。PDFは非追跡、LuaLaTeX/latexmk/VS Code設定を維持する。
Libraryへの二重保存・ZIPは不要で、push不能時の緊急保存または明示依頼時だけ用いる。既存Libraryファイルを削除しない。
研究の区切りでは本repoを先に保存し、植田側でresearch-hubの該当項目を実際の到達点と資料確認日に更新する。詳細の二重管理は避け、保存とhub反映、論理点検・計算・組版の成否をそれぞれ報告する。

