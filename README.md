# U⊕E6 偏極K3曲面の保型形式環

Kenji Hashimoto、Kazushi Uedaの共同原稿を扱う研究リポジトリ。

2026-11-29 / v1.47。原稿Aは **v0.40**、原稿Bは **v0.48** の公表準備稿。正本は [`main`](https://github.com/uedakazushi/e14/tree/main)。

**研究を再開するときは [研究方針](00_research_plan.md) と [AGENTS.md](AGENTS.md) を最初に読む。** 論文の読者は [環の論文A](papers/e14.tex)、[コンパクト化の論文B](papers/e14-compactifications.tex) の序論から入れる。

対象は `P=U⊕E6(-1)` 偏極K3曲面と、周期格子 `Q=2U⊕E8(-1)⊕A2(-1)` の保型形式環である。`Γ=Õ⁺(Q)` の自明指標環を `R`、その偶数部分を `A`、奇数部分を `M`、determinant指標を含む全環を `𝒜` とする。奇偶被覆とdeterminant被覆は異なる。

**公表方針：** A＝保型形式環・Cohen–Macaulay欠損・判別形式、B＝modular stacks・Looijenga模型・境界の双有理幾何の二本とする。Aは共通基礎と環の証明を持ち、Bは定性的入力を短い準備節で正確に引用する。BではLooijengaのsemitoric模型を正の鏡因子環の相対Proj、さらにBB6のcanonical modificationと同定し、正規化した全arrangement模型をW2として二段階変更・small収縮と結び付けた。quartic HKLの三壁の完全接表現と二つの明示部分族も比較した。長い証明を複製せず、独立に組版できる二稿を維持する。具体的結果の先行性・人間と共著者の確認を、公表準備から区別する。

## E7・E8の保型形式環・制限と判別式

証明の正本はBの [E7節](papers/sections/e7_restriction.tex)。自明指標の制限 `R6→R7` は全重さで全射で、`R7=C[V5⊕V7⊕V1]^(SL2×Gm)`、可換トーラス重さは `(-3,-5,1)` である。従ってR7は12次元の正規Cohen–Macaulay環。核は `b8 C_(ell=-2) ⊕ c C_(ell=-1)` であり、c自身は保型形式でない。全射性は上昇作用素の余核消滅と、既存BB閉埋め込み・高Veronese全射性・正規性から証明する。

既存232生成元のうち偶数129元が制限後の全生成系を与え、厳密QQ計算により69個の最小生成元（最大重さ46）へ簡約した。全関係idealは重さ166以下で生成され、69個の源多項式だけから作る有限個のborder行列式で全表示を与える。重さ54以下では最小関係735個をQQ上で計算・検算し、完全交叉でないことを示した。最初の関係は重さ28の二つである。735個が全次数の関係idealを生成するとは主張せず、全重さの疎な最小関係表は未構成である。

既知のWangのBorcherds積Φ195は `Theta_(E8⊕E7)/Delta` を入力とし、二つの根鏡で位数1と57を持つ。Φ168から27次の消失を除いて準引き戻すと得られる。係数側では `D390=a5^57 Q7`、`Q7=disc15(4f^3+27g^2)/Res_(5,7)(f,g)^3`、`Q6|c=0=16 a5^3 Q7` を証明し、`D390=C Phi195^2` と同定した。Φ195の存在は既知であり、制限・最小表示・係数比較の具体的な新規性は未確認である。

`C^(7)_h=(ker D7)_(ell=h)` と置くと、全determinant加群は `M_det,7=ξ C^(7)_28`、`ξ²=a5 Q7`、`deg ξ=(83,−28)` である。`K=7a4b7−5a5b6` とすると、最小生成系は `ξa5^(28−j)b7^j`（0≤j≤28）と `ξK a5^(27−j)b7^j`（0≤j≤27）の57個、最大重さ255である。全h≥0についてC_hは2h+1個で最小生成され、証明はE8への制限完全列と二次零の評価商による。全指標環 `N7=R7⊕M_det,7` は `R7[Phi195]` の正規化であり、69個の自明指標形式と合わせて126個で最小生成される。標準加群は `ω_R7=C^(7)_28(−72)`、`a(R7)=−184`、CM typeは57なのでR7はGorensteinでない。一方、`M_det,7=ω_R7(−11)` からN7はGorensteinで `a(N7)=11` となる。

**全半不変加群の最小関係と全指標環の表示。** C1の三元a5,b7,Kには116本の全最小関係があり、重さは18〜56である。その関係核K1に対し、C_hの関係核は `K_h=⊕_(j=0)^(h−1) K1(−4(h−1)−2j)` と分解する。従って全hの最小関係数は116h、det57元の最小加群関係は3248本・重さ209〜301である。非負半不変式代数は三元に対する116一次式とK²の一二次式、計117最小相対関係で表示できる。全指標環の最小関係は自明指標環の最小関係、3248加群関係、1653積関係の三部分に分かれ、最高重さは510ちょうど、最小関係総数は `μ(I_R7)+4901` である。116基本式は既存69生成元でQQ展開・検算済み。1653積は係数判別式による三族の公式で指定し、69生成元による全係数展開は未実施である。証明はBの `e7pres:*` と `e7full:*`。

**因子類群・CM範囲と直既約関係核。** R7の大域と頂点の因子類群は `Z[C1]`、標準類は28倍で、`ω_R7^[m]=C_(28m)(−72m)` の最小数は56m+1。従って頂点は非Q-Gorensteinである。全整数hについてC_hがMCMとなる条件はちょうど0≤h≤28であり、正のh≥29ではdepth 11。最初の欠損は `H¹¹(C29)=C(72)`（重さ−72）で、E8制限の余核C(−4)を有限双対性で移したものである。頂点の階数1 MCM加群は29種類、基本関係核K1は階数2の直既約MCM加群となる。C_+は標準成分 `(ω_C+)_(k,h)=(C_(h+28))_(k−72)`（h≥1）を持ち、type59・a=−188。正ell ideal Pは通常冪とsymbolic powerが等しく、類群は大域・頂点ともZ[P]、標準類は29倍。頂点の階数1 MCM加群はP^0,…,P^29の30種類で、こちらも非Q-Gorensteinである。証明はBの `e7plus:*`、`e7cm:*`、`e7pos:*`。これらは主束・双対性による証明であり、有限Hilbert係数だけからの推定ではない。

**標準解消と全高次欠損。** `X7+=Proj_R7 C_+` は二つのA¹²で覆われる滑らかなprojective small解消で、`ω_X=O_X(28)(−72)`。R7の反射的標準環の相対Projでもあり、canonical次数1の57元で生成する。頂点のscheme fiberはP²内の二重直線で、被約P¹の法束も決定した。頂点fiberを除いたHodge粗商は既存のΔ7であり、Hodge twistを保持すると `K_Δ7=28E−184λ` を回復する。C_+の正ell ideal Pのblowupも `Tot_X O_X(−1)` という滑らかなsmall canonical modificationとなる。

**欠損加群の全表示。** `E_h=Ext¹_R7(C_h,ω_R7)` はh=28+n≥29に対し、116基本式から作る `(2n−1)×116(2n+1)` 行列の余核で完全に指定でき、最小生成数は2h−57である。行列の列を全て最小関係と主張しない。E29=C(−72)に続き `E30=C[u,v](−62)`（重さu=4,v=6）をR7作用も含めて同定した。h≥30の全台は `Spec Q0`、`Q0=C⊕(u,v)² C[u,v]` で次元2。E30はCMだがh≥31のCM性・台上の厚みは未決定。負の制限には有限長の障害があり、s=4のquartic invariantが非lift例となる。証明はBの `e7cone:*`、`e7def:*`、`e7proj:*`。

**被約例外集合。** 全例外集合は二次元境界Spec Q0の被約逆像であり、その正規化はP¹×A²。正規化余核は頂点の被約曲線F≅P¹上のO_F(1)で、頂点以外では同型となる。これはambientな頂点fiberの二重直線のnilradical O_F(−1)と異なる。二chartの像環 `C[w,z,r²,r³,zr]` と `C[α,t,r²,r³,tr]`、正規化の厳密な貼合せを `e7proj:exceptional-normalization` に記す。全例外集合であることはE29・E30によるfiberのcohomologyとStein連結性から証明する。

E8への制限は、重さ4の一次元だけを欠き、`coker(R7→R8)=C(−4)` である。既知の11変数多項式環R8の座標を `u,x1,…,x10`、`deg u=4` とすると、制限像は `S8=C[u²,u³,xi,u xi]=C⊕(R8)_(k≥8)` となる。この22個が最小生成系で、全関係idealの最小生成系は明示した121個の二項式、最大重さは92である。正規化は `R8=S8[u]`、導手は `(u²,x1,…,x10)R8=S8,+`。S8は11次元で頂点の深さ1、正規化との欠損は `H¹_(S8,+)(S8)=C(−4)` に現れるが、ProjはR8と同型である。

E8判別式の普遍係数表示では `Q8=disc14/Res_(4,7)³` はb7²を因子に持ち、`P8=Q8/b7²` が既約である。`Q7|a5=0=−729b7Q8`、`D504=b7^60P8` を証明し、既知の `Phi252=Borch(E4²/Delta)` と同定した。57生成元はE8への準引き戻しでPhi252の29本とuPhi252の28本へ分かれる。通常のdet形式の制限は零だが、一次準引き戻しは `M_det,7→M_det,8(1)` という全射を与える。

**証明の依存。** Bの大域幾何とE7の全射性・環構造の同定はAの定性的入力による。69最小生成にはAの232生成定理を、全関係上界166にはAの生成・有限表示・八元正則列の結果も追加で使う。有限重さ54までの計算と、全次数の関係上界・行列式表示・E8制限の証明は区別する。

## 中心的な結果

| 主題 | 現行稿の結論 | 証明の入口 |
| --- | --- | --- |
| modular stacks | 周期orbifoldは代数的DM stack。stacky Projの内部への射はHodge線束のkernelを除く相対coarse射で、H2のμ2を失いH6のμ2を保つ。rootとcanonical stackによる回復を記述。 | [周期stack比較](papers/sections/modular_stacks.tex) |
| E7/E8部分 | orbifold上H6の正規化はX7、Sing_red(H6)=X8×BS3。通常X8からは次数6の有限étale射。stacky Projの内部ではY8⊂Y7⊂Y6がCartier因子の列、合成は余次元2 regular immersion。 | [周期部分stack](papers/sections/modular_strata.tex) |
| Looijenga模型と大域的解消 | H6に極を許す13変数多項式環Tと比較。全最小E8点の内部graphを通常のorbifold arrangement blowupの粗空間と同定し、Hodge重み(2,3)と一般粗重み(1,3)を説明。双方向の不定集合BB8とCを決定。pのE7重みのpoint blowupとCのstrict transformのE8重みのcurve blowupから、正規化全グラフのprojective small Q-factorialization hを構成。例外曲面S7を全境界点へP¹として収縮し、K_W2はh-ample。全グラフは有理特異点を持ちCMだが、その像で非Q-Gorenstein。W2はその全反射的標準環の相対Projで、対応するK-ampleなsmall Q-Gorenstein模型として一意。 | [有理型環](papers/sections/meromorphic_models.tex)、[全内部と射影的解消](papers/sections/e8_global_modification.tex) |
| 粗modular varietiesと境界 | 内部のcoarse包含はLO2019の既知結果。現行稿ではBBまでの閉埋め込みも証明し、境界は共通P¹。内部はQ-factorialだが、BB6・BB7は全境界で非Q-Gorenstein。鏡のQ-Cartier比は1:27・1:57。全グラフの二因子はBB7とBB8×Cで、hには非自明な境界収縮がある。 | [粗空間](papers/sections/coarse_modular_varieties.tex)、[cuspと境界](papers/sections/boundary_modifications.tex) |
| 全cusp fiberと例外集合 | hの例外曲面はS7=Nor Bl_(r³,b²)P(1,2,3)。被約境界は正規でZ∂≅J14=Nor Bl_(a³,b²)P(1,3,4,6)。BB側の全被約cusp fiberも正規で、一般およびj∞ではP(1,2,3)、j0ではP(1,1,2)、j1728ではP(1,3,4)。各fiberはH¹(O)=H²(O)=0。 | [例外曲面](papers/sections/e7_boundary_contraction.tex)、[全cusp fiber](papers/sections/cusp_fibers.tex) |
| 境界の局所環と非被約構造 | Luna sliceの負重みは(1,2,2,3,3,4,4,5,6)、正方向はE6/E7/E8で3/2/1。BB6・BB7は境界で非Q-Gorenstein。Δ7→BB7とhのj0 fiberの一般横断長さは4、j1728では2。曲面S7上の多重度3・2と区別する。 | [cusp局所商](papers/sections/cusp_local_models.tex) |
| 正負のchamberとcanonical modifications | BB6の鏡の正負の反射的因子環を構成。正の模型とΔ7→BB7は全境界でterminal、全域でcanonical、相対K-ample。W2は正の模型のE8中心に沿う(1,3)変更であり、グラフは明示Cox wall。j≠0,1728のh scheme fiberは全閉点で被約P¹。 | [境界のchamber](papers/sections/boundary_chambers.tex) |
| Looijenga全体比較 | semitoric模型=BB6⁺、正規化arrangement模型=W2、収縮標的=W14。全境界で両射と両立し、標準graph射はh。三鏡ideal、境界次元、唯一のE8 valuationと相対amplenessで証明。W2は負の鏡因子環からも回復する。 | [全コンパクト化の比較](papers/sections/looijenga_comparison.tex) |
| Quartic HKLの三つの壁 | 自己同型群Gm×μ2/Gm/Gmと20次元接表現を決定。明示部分族の有効重み(−1;w)、(−1,−3;n)から本稿と同じ局所Rees模型を得る。一般μ2・端点μ3・大域閉包の未同定を区別する。 | [HKLの横断模型](papers/sections/hkl_transverse_models.tex) |
| 基底曲線の端点 | qではCのidealが61最小生成元。W側の被約fiberはpでBB7、Cの他の点でBB8。内部の一般横断scheme fiberには長さ2・3の厚みがある。 | [端点の二段階模型](papers/sections/curve_endpoint_models.tex) |
| 係数表示と有限表示 | Weierstrass係数の半不変式環を `R=A(Γ)` と同定する。Rは232元・最大重さ51で最小生成され、指定した232変数の全核を重さ168以下の整数係数行列式で与える。Aは153元・最大54、MはA上103元・最大51で最小生成される。 | [周期比較](papers/sections/periods.tex)、[全関係の有限表示](papers/sections/source_presentation.tex) |
| 判別式 | `Θ_(E8⊕E6)/Δ` のBorcherds積 `Φ168` の零因子は `H2+27H6`。H6はノルム−6・divisibility3の原始ベクトルの鏡。係数判別式は非零定数倍で `Φ168²` となる。 | [Borcherds積](papers/sections/borcherds.tex) |
| 深さとVeronese部分環 | AはCM。Rの中間局所コホモロジーは `H²=C(−3)` だけで、頂点の深さは2、Buchsbaum不変量は66。`R^(r)` が非CMなのはr=1,3。𝒜はBuchsbaum不変量67で、非CMなVeroneseはr=1,3,9、Gorensteinとなるのはr=2,4,6,12。stacky Projで欠損はH¹(O(3))とdet被覆のH¹¹(O(9))に現れ、後二者はSerre双対。 | [標準加群](papers/sections/canonical.tex)、[局所コホモロジー](papers/sections/odd_bounds.tex) |

本文には、奇数部分の一回のcolonによる回復、CMな二次環と非CMな正規化、その導手、境界模型も含む。具体的な計算として、全5356奇数積、純八次全環の32最小生成元・342最小関係、偶数環の混合一次部分A_1の210自由基底を保持する。詳細な主張と依存先は [研究ノート](notes/research_notes.md) の主張表を参照する。

**有限表示の意味。** E6のRとE7のR7には、全核を指定する行列式とその完全性の証明がある。行列式には零式・従属式があり、疎な最小関係表を全重さで展開したわけではない。E7の735最小関係は重さ54以下の結果である。E8制限像S8には22生成元・121最小関係による全最小表示がある。E7のdet57元・3248最小加群関係、全指標環の三部分表示と最高関係重さ510は確定した。自明指標環の最小表の未計算部分、1653積の疎な全展開とFourier絶対規格化は残る。E6のdet最小族は別の課題である。非多項式性・一般的な非CM現象・共変式加群の理論は既知結果として引用し、本件の具体的な構成の新規性は引き続き確認する。

## 現行資料

| 資料 | 役割 |
| --- | --- |
| [00_research_plan.md](00_research_plan.md) | 研究の目標・達成基準、現在の重点、具体的な再開方法、保存許可 |
| [papers/e14.tex](papers/e14.tex) | 主原稿A：保型形式環とCohen–Macaulay欠損。共通基礎・全証明・数学的補論 |
| [papers/e14-compactifications.tex](papers/e14-compactifications.tex) | 独立稿B：modular stacksとコンパクト化。E7・E8の環と制限、全域の双有理幾何・境界 |
| [Aの序論](papers/sections/introduction_algebra.tex)、[Bの序論](papers/sections/introduction_geometry.tex) | 各論文がそれぞれ読み込む序論。中心結果と先行研究の位置付け |
| [papers/README.md](papers/README.md) | 論文の構成と分割ソースの案内、組版方法 |
| [notes/research_notes.md](notes/research_notes.md) | 主張の依存、計算戦略、反例・障害、文献の適用範囲、確認済みの範囲 |
| [notes/boundary_intermediate_rings.md](notes/boundary_intermediate_rings.md) | 初期境界像を含む中間環の分類・導手・Buchsbaum性と、正規性を推定できない障害の証明 |
| [scripts/README.md](scripts/README.md) | 証明書の復元・検算と、再生成の用途別手順 |
| [certificates/manifest.json](certificates/manifest.json) | 不可欠な圧縮入力18件とhash・依存情報 |
| [papers/references.bib](papers/references.bib) | 引用する一次資料の書誌と参照版 |

元の証明・計算資産を保ったまま、係数不変式の本文を定義、Plücker模型、境界・正規化、Hilbert級数、有限次数計算へ分割している。旧稿・作業日誌・再生成可能な大容量出力は収録しない。

## 組版と検算

LuaTeX-jaを含むTeX Live / MacTeXとlatexmkを用い、リポジトリ直下で実行する。

```bash
latexmk
```

PDFは `build/e14.pdf` と `build/e14-compactifications.pdf`、SyncTeXはそれぞれ同名の `.synctex.gz` に生成される。`latexmk papers/e14.tex` または `latexmk papers/e14-compactifications.tex` で一方だけを組版できる。VS Codeではリポジトリ全体を開き、LaTeX Workshopの既定レシピを使う。生成物はGitで追跡しない。

計算入力は次のコマンドで復元できる。

```bash
python scripts/restore_certificates.py --output-dir build/certified
```

依存の導入、偶奇の全生成証明書、判別式・Hilbert級数、純八次・混合一次の検算は [再現案内](scripts/README.md) から目的に応じて選ぶ。入力hashの一致、有限範囲の計算、全次数の数学的証明、組版はそれぞれ別の確認である。最新の実行範囲と組版確認は [研究ノート第5節](notes/research_notes.md#5-計算組版の確認範囲) に記す。形式証明器は使用していない。

## 次の課題と公表状況

1. 完成したLooijenga全体比較とHKL横断模型を踏まえ、明示部分族と指定された大域HKL閉包の一致、標識・正規化・最後のBB収縮を確認する。
2. 完成した正規性・Cox局所環・canonical modificationの証明を、既知の構成との具体的な差分として整理する。必要な局所入力と先行性を重点点検する。
3. 二稿の初出記号・数学的補論・証明の依存を整え、未確認の核心入力と必要な証明書に検証を集中する。全scheme fiber・全境界stack・疎な全最小関係表・Fourier絶対規格化は追加研究として保持する。

両稿のAI statementに、人間による最終チェックが未実施である旨を明記する。B v0.48には滑らかな標準解消、全高次欠損の有限表示、二次元境界と被約例外集合の正規化を統合し、既存の環・判別式・canonical modifications・semitoric比較・HKL接表現を保持する。2026-11-29にA v0.40を208頁、B v0.48を171頁としてLuaLaTeX・latexmkで再組版し、両稿の最終logに未解決参照・引用とOverfull boxがないことを確認した。Bの摘要・序論・標準解消・欠損・例外集合・Hodge商・文献の16頁、Aの文献1頁を画像確認した。全頁の目視や全証明の再監査とは区別する。生成元・有限重さの関係式・判別式・E8制限の各計算と全次数の数学的証明を区別し、実際の計算・組版・視認の確認範囲は [研究ノート第5節](notes/research_notes.md#5-計算組版の確認範囲) を正本とする。

本リポジトリはprivateであり、編集・保存を共著者の公表承認や投稿として扱わない。研究全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。証明・詳細todo・計算の正本は本repoに置く。

