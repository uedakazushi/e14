# U⊕E6 偏極K3曲面の保型形式環：研究方針

2026-11-29 / v1.38

## 1. 研究固有の目標と公表方針

`P=U⊕E6(-1)`、`Q=P^⊥=2U⊕E8(-1)⊕A2(-1)`、`Γ=Õ⁺(Q)` とする。自明指標環 `R=A(Γ)`、偶数部分 `A`、奇数部分 `M`、determinant指標を含む全環 `𝒜` を区別する。目標は、この具体例を通して、保型形式環の構造と周期空間のコンパクト化の関係を、再利用できる定理と検証可能な構成で明らかにすることである。

**公表は二つの論文を基本とする。** Aは「保型形式環・Cohen–Macaulay欠損・判別形式」、Bは「modular stacks・Looijenga模型・境界の双有理幾何」を中心にする。現在は [papers/e14.tex](papers/e14.tex) のv0.39（277頁）が全証明の正本であり、物理的な分割は未実施。分割時はAを `papers/e14.tex` に残し、Bを `papers/e14-compactifications.tex` に移す。Bの予定パスに空の索引や重複原稿は作らない。証明の依存を確認して移動し、有効な内容を失わず、必要な補論も査読対象にする。

方針の理由は、環の正確な欠損・最小生成と、全境界でのsmall収縮・慣性がそれぞれ独立した読者と中心問題を持つことである。序論を環側・幾何側の二つの分割ソースへ整理し、それぞれ三群の中心結果と文献上の位置付けを示した。本文は依然として一つの統合稿であり、独立読解に必要な基礎と依存を確認して二本へ分ける。ファイル単位の参照点検では代数側・共通基礎から幾何側11節への明示参照はなく、一方向の依存へ整理する見通しがある。ただし暗黙の依存や定理単位の無循環性は別途監査する。二本とも大きい場合は数学的補論を付けるが、頁数だけを理由に証明を省略せず、独立した方法上の成果がないまま三本以上へ細分化しない。

元の有限表示目標では、232最小生成・全関係を指定する有限行列式・判別式の非零定数倍までの同定を原稿で達成した。境界比較では、全グラフ、全例外集合、全cuspの被約台の正規化まで得た。残る全最小関係表の展開、Fourier絶対規格化、全scheme fiber、完全な境界stackは追加研究であり、主定理の公表条件と分ける。局所コホモロジーの核心を原典に照らして強化し、W2の相対Proj表示、Hodge cohomologyとSerre双対性、鏡比と標準類の関係を証明付きで統合した。現在は、**残る周期・境界の依存監査と新規性の照合→二本の公表稿への再構成**を優先する。

著者は Kenji Hashimoto、Kazushi Ueda。具体的成果の先行性・人間による最終チェック・共著者の公表承認は未確定である。現在のproof/checkerの存在を、その完了と読み替えない。公開範囲や著者表示は維持する。

### 二つの論文の中心定理

| 論文単位 | 中心に置く三群の結果 | 支える結果・資料 |
| --- | --- | --- |
| A：保型形式環とその欠損 | 係数環との同定と232最小生成／全中間局所コホモロジー・Buchsbaum性・全Veronese分類／係数判別式とBorcherds積の同定 | 有限帰着と認証、関係上界168と行列式表示、必要な標準加群・導手の証明。小さい明示例は本文、独立に価値ある部分環・純八次・固定係数次数は数学的補論へ配置する |
| B：modular stacksと二つのコンパクト化 | 全域の二段階変更・small収縮・例外集合／全jのLuna商・非Q-Gorenstein性・cusp正規化／orbifold・Hodge stack・粗空間でのE7/E8層の相違 | 群・Hodge次数・周期比較を正確に引用し、定性的な係数表示から進む。Bの主張を232生成元や全syzygyの大規模計算に依存させない |

Aの有限表示は零式・重複を含む41,885,662,469個の行列式添字を指定する。これは完全性の理論であり、実用的な最小関係表を全展開したという主張ではない。全展開は公表計画から外し、主定理の価値を正確な構造・最小生成・再現可能性で説明する。

### 公表可能と判断する条件

- 各論文の中心定理と仮定が独立して読め、既知結果との差分を一次資料の具体的な定理・版と比較できる。
- 周期比較、局所コホモロジーからの有限帰着、全境界への大域化の三本の依存鎖に未処理の論理的穴がない。
- 理論の有限停止・QQ上の恒等式・有限体小行列式・入力hash・組版を区別し、必要な証明書を新しい作業ディレクトリから検算できる。
- 残る問題を必要としない正確な主定理・表題・abstractとし、被約化・正規化・scheme fiber・stackの射の範囲を固定する。
- 人間と共著者の確認対象を具体化し、その確認状況を記録する。原稿を整えたことから公表承認を推定しない。

## 2. 到達点と保証の種類

詳細な主張・依存の台帳は [研究ノート第1節](notes/research_notes.md#1-主張の依存と次の作業)、証明の正本は主原稿に置く。以下の「証明」は数学的な論証を指し、形式証明器による確認を意味しない。

| 対象 | 現在の結論 | 主稿の定理・命題ラベル |
| --- | --- | --- |
| 周期orbifoldとstacky Proj | [D/Γ]をneat levelから滑らかなseparated DM stackとして代数化。modular interior上のqはdual Hodge frameの相対coarse射で、Hodge characterのkernelを除く。H2のμ2は消え、H6のμ2は残る。rootとcanonical stackで回復できる。 | `stk:algebraicity`, `stk:relative-coarse`, `stk:reconstruction` |
| E7/E8部分stack | orbifold上H6の正規化はX7、Sing_red(H6)=X8×BS3は滑らかな余次元2の閉stack。X8からの射は次数6、X7上の逆像はX8×Bμ2で次数3。相対coarse後はY8⊂Y7⊂Y6がCartier因子の列で、合成は余次元2 regular immersion。境界は含まない。 | `stk:e-strata-theorem`, `stk:e-normal-bundle`, `stk:enhancement-closed` |
| 有理型環とweighted blowup | H6に極を許す環はLooijengaの既知の13変数多項式環T。t1 chartの一点pのstacky weighted blowup（重み2,6,8,10,12,14,16,18,20,22,26,30）の開部分を、Rのstacky Projのn≠0部分と同定。正則環への線形系にはP(1,3)型の基底曲線がある。 | `loo:polynomial-ring`, `loo:weighted-blowup`, `loo:base-curve` |
| 粗空間とBBコンパクト化 | 内部M8⊂M7⊂M6はLO2019の既知結果で、現行稿ではBB境界までの閉埋め込みを別に証明。還元群のincidence商の正規性とYu–Zhengの有限延長を使用。三者は有理・有理特異点を持ち、被約境界は共通のP¹。内部はQ-factorialだがμ4周期点ではCartier指数2、codim2 idealは13最小生成元。 | `coarse:bb-closed`, `coarse:cusps`, `var:rational-singularities`, `var:mu4-counterexample` |
| 全内部と射影的な双有理グラフ | pure-bidegree invariantのloweringから全最小E8を覆うplinth sliceを構成。内部グラフはCartier flagの(2,3) filtrationの変更の粗空間。両方向の不定集合はBB8とC。全グラフの二因子はBB7とBB8×C。W側の全被約fiberはpでBB7、Cの他の点でBB8、C外で一点。 | `e8global:interior-graph`, `e8global:compactified-divisors`, `e8global:global-indeterminacy` |
| 二段階の大域的解消射と例外曲面 | pのE7重みとC1のE8重みの二段階変更W2から、全グラフへのprojective small Q-factorialization hを構成。例外集合はS7=Nor Bl_(r³,b²)P(1,2,3)で、全境界点へ被約P¹を収縮する。一般収縮曲線でK_W2·F=29、全グラフは非Q-Gorenstein。K_W2のh-amplenessからW2は全反射的標準環の相対Projで、この性質を持つsmall Q-Gorenstein模型として一意。 | `e8global:projective-resolution`, `e8global:qfactorialization`, `e7bd:section` |
| 端点とscheme fiber | qの粗局所模型はA⁶×(A⁶/μ3)、Cのidealは61最小生成元。内部graphの被約fiberはpでM7、他でM8。一般E8上の横断scheme fiberの長さはC一般点で2、qで3。p近傍は二段階の厳密多項式座標で記述。 | `curve:q-ideal`, `curve:two-step`, `curve:fiber-thickness` |
| 境界の正規化と全cusp fiber | 鏡のQ-Cartier比はE6で1:27、E7で1:57。全グラフの被約境界逆像の正規化はJ14=Nor Bl_(a³,b²)P(1,3,4,6)。全cusp fiberは既約曲面で、正規化は一般およびj∞でP(1,2,3)、j0でP(1,1,2)、j1728でP(1,3,4)。J14上の多重度は3・2。 | `bdry:qcartier-ratio`, `bdry:e7-nonqfactorial`, `cusp:boundary-normalization`, `cusp:fibers`, `cusp:multiplicities` |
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

### 優先0：残る核心証明と先行研究の差分を確定する

A/Bの序論と三群の主定理は `papers/sections/introduction_algebra.tex`、`introduction_geometry.tex` に配置済みで、主原稿から読み込む。これは本文の二論文への分割ではない。定理・補題の主要な依存鎖と一次資料の比較辞書は研究ノート第1節を正本とする。

**環側で確認した核心。** `odd:small-deficiency-support` をVan den BerghのTheorem 5.2.1、Lemmas 6.2–6.7に照らして改稿した。Borel–Weil–Bottの次数を保持すると、非零の中間局所コホモロジーの候補は直接i≤2に限られる。λ=0をi≥13で除外し、係数二重次数の保持を可換トーラスで説明する。`odd:full-local-cohomology` のH³消滅はHilbert相反式を必要とせず、canonical dualにも任意の13元hsopを使う。23零錐式と有限生成証明書は後続の有効上界で用いる。旧証明に致命的な誤りを認定したものではなく、依存を短くしたものである。

**文献比較で確定したこと。** LO2019 Propositions 1.6.3・1.5.3（確認した番号はarXiv v1）は内部の粗空間M7⊂M6とM8⊂M7を既に与え、算術群も本件と一致する。これを新規性に含めない。LO2018 Proposition 6.7とADL2023から、三格子はquartic HKLのZ7・Z8・Z9に対応し、壁はa=1/6・1/7・1/9である。12次元のW14は6次元のquartic GITのE14 locus W6とは異なる。hの既知HKLからの導出も独立した新規性も未確定であり、横断slice、weighted Rees algebra、正規化と境界延長を比較する。文献に同じ数値が見つからないことだけで新規性を判断しない。

次の重点は二系統である。

1. **周期と係数環。** `per:ring-comparison`、適合small cone、平方根係数、stable/full、Hodge線束とH2/H6の反射降下、Hartogsの除外集合を、AからBへの一方向の依存として確認する。今回のprincipal locusとČech計算の点検を、周期定理全体の再検証と混同しない。
2. **全境界の比較。** `coarse:bb-closed`、`coarse:restriction-eventual`、`e8global:projective-resolution`、`csl:slice`を重点化する。p=0の成分、全非最小点でのbasepoint-freeness、全次数と高Veroneseの区別、有限商への降下、j∞の閉軌道を別々に確認する。相対Projの一般命題と、hのsmall性・全jのKの正値から相対amplenessを使う適用は今回点検したが、境界の全証明の再監査を終えたとはしない。

誤りが見つかった場合は依存先と主張の範囲を同時に修正する。既存結果との重複が確定した部分は既知入力として位置付け、独立に証明した座標・慣性・境界構造の価値を評価する。

### 達成した追加命題と公表上の役割

**W2の内在的特徴付け。** `canonmodel:graph-canonical-proj` は全m≥0で h_*ω_W2^[m]=ω_Bbar^[m] を乗法と両立させ、全反射的標準環の有限生成とW2≅relative Projを証明する。Veronese部分から各剰余次数の有限加群性も確認した。small・projective・正規Q-Gorenstein・K相対ampleという性質の中で一意であり、比較模型にQ-factorial性は不要。一般原理自体は標準的で、価値は具体的な全域模型がその仮定を満たす点にある。canonical singularityは未確認なのでcanonical modificationとは呼ばない。

**欠損のHodge cohomology。** `can:hodge-deficiency` と `can:hodge-serre-duality` は、P(R)のH¹(O(3))、det被覆のH¹(O(3))とH¹¹(O(9))、標準次数12による完全pairingを与える。既存のČech代表c/(uv)は主束上で読む。次数付き局所コホモロジーとProjの比較、Serre双対性自体は既知の一般論である。粗空間上のO(3)の可逆性を仮定せず、Veroneseにより粗Projが同型でもHodge stackが変わり得ることを保つ。

**鏡比と標準類。** `canonmodel:mirror-canonical-ratios` は、一般一次元cuspの局所因子類群で反射因子公式から13=(27−1)/2、28=(57−1)/2を導く。Luna sliceの独立な計算との整合性を説明するもので、大域的な因子同値へ拡張しない。

### 優先2：境界の正規性を限定して調べる

Z∂=(π⁻¹BB境界)_redの正規化n:J14→Z∂について、**同型性、または非正規locusと導手の具体的な記述**を目標にする。肯定解だけに価値を置かない。着手点はBB境界×p近傍のLuna/positive-phase chartで、正規化環の中の実際の像の環を求める。nがCの外と被約例外因子上で同型という既存結果から、全体の正規性を推論しない。

一区切りは、局所像の環の有限表示、同型性の証明、非正規性の反例と導手、または解決を妨げる具体的な環論的障害のいずれかを得ることとする。計算を反復してもこの形の進展がない場合は、正規化までの定理を公表範囲として固定する。有限全単射の留保は、正確に述べればBの既存主定理の論理的な未完成を意味しない。

hのweight-one座標が零になる閉点の追加冪零構造、πの全scheme fiberは、上の局所環から短く得られる部分を優先する。S7/J14の多重度3・2、h/Δ7の一般横断長さ1・4・2、W側の内部横断長さ2・3を別の射として保持する。全閉点や算術的toroidal境界stackの完全同定を、二本の公表の必須条件にはしない。

### 優先3：公表稿へ配置し、必要な検証を完了する

共通基礎（群・係数模型・周期比較）はAに置き、Bでは必要な定理と規約を明記して使う。Bの幾何からAの全生成性を支える循環を作らない。Bの独立読解に必要な短い定義・補題を再述しても、長い証明の正本は一か所に置く。

主定理の証明・有限帰着・認証原理は本文に残す。Plücker模型、CMな環の非CM正規化、導手、純八次の完全表示、固定係数次数の加群などの有効な成果は、中心問題との関係で本文または数学的補論へ移す。係数表と大量出力は最小限の再現資産で指定し、必要な証明をコードや外部の旧稿へ押し出さない。主稿を空の索引にせず、分割時はroot指定・input・文献・README・組版設定を更新する。

証明書の独立再現は、主定理に必要な停止領域・整数恒等式・非零小行列式を対象とする。新しい作業ディレクトリで18入力のhash、依存バージョン、検算器を確認し、その範囲を記す。全419億式や全syzygyを再生成することは受入条件にしない。局所コホモロジーの小さい整数checkerはv0.39で再実行し、BWB四場合とQ=Gの場合を含めてPASSした。大規模な全生成・関係証明書は今回再実行していない。組版と表示の確認範囲は研究ノート第5節に記す。

序論二部に対応する本文と補論の依存を確定してから物理的に分割し、人間・共著者が確認できる原稿にする。投稿先は各稿の中心結果と文献上の差分が確定してから選び、既存の関連論文の読者層を参考にする。採択確率や評価を数値化しない。一方の追加課題が停滞しても、他方が上の公表条件を満たせば準備を進められる構成を保つ。

### 発展課題と再開に必要な入力

- E7のCM/欠損は、まず係数incidenceの正規化・全正則環との同定・Hodge次数を確認する限定的な試行とする。E8の既知多項式環を基準に、有限重みchamberとHilbert相反を照合する。全次数の環の同定をinterior Cartier flagから推定せず、大規模な新生成元計算へ広げない。
- Looijengaのsemitoric/arrangement模型と本稿のグラフとの明示的同定は、文献比較で必要な範囲を優先する。quartic K3の既知HKLとの関係、weighted stable elliptic K3やKSBAとのmoduli的同定、全chamber・全境界stackは、その後の研究候補とする。
- 疎な関係は混合一次A_1の210自由基底から1260列を復元・検算する手法を保持する。純八次32元342関係と全5356奇数積を再利用する。全重さ168の215,958,656,370単項式の列挙は行わない。詳細は研究ノート第2節を正本とする。
- det部分の最小族とFourier–Jacobi絶対規格化は、特定の幾何・算術応用が必要とする時に優先度を上げる。現状の定数倍までの判別式定理や全指標環の構造の公表を止めない。

再開は本方針→研究ノートの公表比較→主稿序論と該当証明。`certificates/manifest.json` と `scripts/restore_certificates.py` により現行18入力を復元し、依存はrequirements.txt、任意の高速化だけC++17を使う。既存の重さ58全関係・syzygyの再生成には約2.6GiB出力・約7.6GiB最大メモリの計測があり、目的なく全再実行しない。旧会話や旧bundleを再開の前提にしない。

## 4. 一般原則・保存許可（研究固有の課題とは区別）

数学的重要性、新規性、理解の深化、応用、正確性、実現可能性を総合して目標を柔軟に改める。重要な変更では元の目標の解決部分と残存部分、現在の理由だけを記す。
証明済み・仮定付き・未完成・予想・計算を区別し、仮定、依存結果、証明箇所、未解決を明示する。原稿の存在、今回の論理点検、計算、形式証明は別状態とする。新規性を未確認のまま主張しない。
一次文献の実際の仮定と参照箇所を確認し、公表稿のIntroductionで既知結果と本研究の貢献を比較する。外部PDF・検索結果は大量収録しない。
現行研究一式は本方針・ノート・主稿と最小限の再現資産で構成し、日付・版・参照を整合させる。既存の有効な証明を軽量化の名目で捨てず、日誌・旧版・重複・生成物は蓄積しない。
本repoのmainを正本とし、通常コミット・mainへの保存は承認不要。長時間作業は15〜30分ごとを目安に保存する。他者の変更を保持し、force pushとActionsは使わない。PDFは非追跡、LuaLaTeX/latexmk/VS Code設定を維持する。
Libraryへの二重保存・ZIPは不要で、push不能時の緊急保存または明示依頼時だけ用いる。既存Libraryファイルを削除しない。
研究の区切りでは本repoを先に保存し、植田側でresearch-hubの該当項目を実際の到達点と資料確認日に更新する。詳細の二重管理は避け、保存とhub反映、論理点検・計算・組版の成否をそれぞれ報告する。

