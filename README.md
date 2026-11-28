# U⊕E6 偏極K3曲面の保型形式環

Kenji Hashimoto、Kazushi Uedaの共同原稿を扱う研究リポジトリ。

2026-11-29 / v1.37。主原稿は **公表準備稿 v0.38**。正本は [`main`](https://github.com/uedakazushi/e14/tree/main)。

**研究を再開するときは [研究方針](00_research_plan.md) と [AGENTS.md](AGENTS.md) を最初に読む。** 論文の読者は [主原稿](papers/e14.tex) の序論から入れる。

対象は `P=U⊕E6(-1)` 偏極K3曲面と、周期格子 `Q=2U⊕E8(-1)⊕A2(-1)` の保型形式環である。`Γ=Õ⁺(Q)` の自明指標環を `R`、その偶数部分を `A`、奇数部分を `M`、determinant指標を含む全環を `𝒜` とする。奇偶被覆とdeterminant被覆は異なる。

**公表方針：** A＝保型形式環の構造・Cohen–Macaulay欠損・判別形式、B＝modular stacks・Looijenga模型・境界の双有理幾何の二本を基本とする。現行269頁の統合稿は全証明の正本として維持し、分割は未実施。最初に先行研究と核心証明を監査し、W2の内在的特徴付けと欠損の幾何的説明を整え、境界の正規性を限定して調べる。全scheme fiberや全最小関係表の完成を公表の一律の前提にはしない。詳細と達成基準は [研究方針](00_research_plan.md) に記す。

## 中心的な結果

| 主題 | 現行稿の結論 | 証明の入口 |
| --- | --- | --- |
| modular stacks | 周期orbifoldは代数的DM stack。stacky Projの内部への射はHodge線束のkernelを除く相対coarse射で、H2のμ2を失いH6のμ2を保つ。rootとcanonical stackによる回復を記述。 | [周期stack比較](papers/sections/modular_stacks.tex) |
| E7/E8部分 | orbifold上H6の正規化はX7、Sing_red(H6)=X8×BS3。通常X8からは次数6の有限étale射。stacky Projの内部ではY8⊂Y7⊂Y6がCartier因子の列、合成は余次元2 regular immersion。 | [周期部分stack](papers/sections/modular_strata.tex) |
| Looijenga模型と大域的解消 | H6に極を許す13変数多項式環Tと比較。全最小E8点の内部graph、双方向の不定集合BB8とCを決定。pのE7重みのpoint blowupとCのstrict transformのE8重みのcurve blowupから、正規化全グラフのprojective small Q-factorialization hを構成。例外曲面S7を全境界点へP¹として収縮し、K_W2はh-ample。全グラフはその像で非Q-Gorenstein。 | [有理型環](papers/sections/meromorphic_models.tex)、[全内部と射影的解消](papers/sections/e8_global_modification.tex) |
| 粗modular varietiesと境界 | BBまでE8⊂E7⊂E6が閉埋め込み、境界は共通P¹。内部はQ-factorialだが、BB6・BB7は全境界で非Q-Gorenstein。鏡のQ-Cartier比は1:27・1:57。全グラフの二因子はBB7とBB8×Cで、hには非自明な境界収縮がある。 | [粗空間](papers/sections/coarse_modular_varieties.tex)、[cuspと境界](papers/sections/boundary_modifications.tex) |
| 全cusp fiberと例外集合 | hの例外曲面はS7=Nor Bl_(r³,b²)P(1,2,3)。BB側の全被約cusp fiberは既約曲面で、正規化は一般およびj∞でP(1,2,3)、j0でP(1,1,2)、j1728でP(1,3,4)。正規化前の正規性は未決定。 | [例外曲面](papers/sections/e7_boundary_contraction.tex)、[全cusp fiber](papers/sections/cusp_fibers.tex) |
| 境界の局所環と非被約構造 | Luna sliceの負重みは(1,2,2,3,3,4,4,5,6)、正方向はE6/E7/E8で3/2/1。BB6・BB7は境界で非Q-Gorenstein。Δ7→BB7とhのj0 fiberの一般横断長さは4、j1728では2。曲面S7上の多重度3・2と区別する。 | [cusp局所商](papers/sections/cusp_local_models.tex) |
| 基底曲線の端点 | qではCのidealが61最小生成元。W側の被約fiberはpでBB7、Cの他の点でBB8。内部の一般横断scheme fiberには長さ2・3の厚みがある。 | [端点の二段階模型](papers/sections/curve_endpoint_models.tex) |
| 係数表示と有限表示 | Weierstrass係数の半不変式環を `R=A(Γ)` と同定する。Rは232元・最大重さ51で最小生成され、指定した232変数の全核を重さ168以下の整数係数行列式で与える。Aは153元・最大54、MはA上103元・最大51で最小生成される。 | [周期比較](papers/sections/periods.tex)、[全関係の有限表示](papers/sections/source_presentation.tex) |
| 判別式 | `Θ_(E8⊕E6)/Δ` のBorcherds積 `Φ168` の零因子は `H2+27H6`。H6はノルム−6・divisibility3の原始ベクトルの鏡。係数判別式は非零定数倍で `Φ168²` となる。 | [Borcherds積](papers/sections/borcherds.tex) |
| 深さとVeronese部分環 | AはCM。Rの中間局所コホモロジーは `H²=C(−3)` だけで、頂点の深さは2、Buchsbaum不変量は66。`R^(r)` が非CMなのはr=1,3。𝒜はBuchsbaum不変量67で、非CMなVeroneseはr=1,3,9、Gorensteinとなるのはr=2,4,6,12。 | [標準加群](papers/sections/canonical.tex)、[局所コホモロジー](papers/sections/odd_bounds.tex) |

本文には、奇数部分の一回のcolonによる回復、CMな二次環と非CMな正規化、その導手、境界模型も含む。具体的な計算として、全5356奇数積、純八次全環の32最小生成元・342最小関係、偶数環の混合一次部分A_1の210自由基底を保持する。詳細な主張と依存先は [研究ノート](notes/research_notes.md) の主張表を参照する。

**有限表示の意味。** 全核を指定する行列式とその完全性の証明は得られている。一方、混合係数を含む全Rの疎な最小関係表を全重さで展開したわけではない。行列式には零式・従属式があり、det部分の最小表示とFourier絶対規格化も残る。非多項式性・一般的な非CM現象・共変式加群の理論は既知結果として引用し、本件の具体的な構成の新規性は引き続き確認する。

## 現行資料

| 資料 | 役割 |
| --- | --- |
| [00_research_plan.md](00_research_plan.md) | 研究の目標・達成基準、現在の重点、具体的な再開方法、保存許可 |
| [papers/e14.tex](papers/e14.tex) | 日本語LuaLaTeXの公表用主原稿。冒頭に七つの定理と共通記号表 |
| [papers/README.md](papers/README.md) | 論文の構成と分割ソースの案内、組版方法 |
| [notes/research_notes.md](notes/research_notes.md) | 主張の依存、計算戦略、反例・障害、文献の適用範囲、確認済みの範囲 |
| [scripts/README.md](scripts/README.md) | 証明書の復元・検算と、再生成の用途別手順 |
| [certificates/manifest.json](certificates/manifest.json) | 不可欠な圧縮入力18件とhash・依存情報 |
| [papers/references.bib](papers/references.bib) | 引用する一次資料の書誌と参照版 |

元の証明・計算資産を保ったまま、係数不変式の本文を定義、Plücker模型、境界・正規化、Hilbert級数、有限次数計算へ分割している。旧稿・作業日誌・再生成可能な大容量出力は収録しない。

## 組版と検算

LuaTeX-jaを含むTeX Live / MacTeXとlatexmkを用い、リポジトリ直下で実行する。

```bash
latexmk
```

PDFとSyncTeXは `build/e14.pdf` と `build/e14.synctex.gz` に生成される。VS Codeではリポジトリ全体を開き、LaTeX Workshopの既定レシピを使う。生成物はGitで追跡しない。

計算入力は次のコマンドで復元できる。

```bash
python scripts/restore_certificates.py --output-dir build/certified
```

依存の導入、偶奇の全生成証明書、判別式・Hilbert級数、純八次・混合一次の検算は [再現案内](scripts/README.md) から目的に応じて選ぶ。入力hashの一致、有限範囲の計算、全次数の数学的証明、組版はそれぞれ別の確認である。最新の実行範囲と組版確認は [研究ノート第5節](notes/research_notes.md#5-計算組版の確認範囲) に記す。形式証明器は使用していない。

## 次の課題と公表状況

1. A/Bそれぞれの主定理三群と依存を整理し、周期比較、局所コホモロジーの次数追跡から全生成への有限帰着、全境界での射の延長を重点監査する。Looijenga・Laza–O'Grady・Ascher–DeVleming–Liuを含む一次資料と、対象・群・重み・射の違いを照合する。
2. small性とKの相対amplenessからW2の反射的標準環による相対Proj表示を検討し、H²=C(-3)のHodge cohomologyとしての説明、鏡比27・57と標準類13・28の関係をまとめる。いずれも計画上の追加整理であり、新定理としての証明は未実施。
3. J14→Z∂について同型性、または非正規locus・導手を決める。限定した局所環の計算で進展がなければ正規化までを公表範囲とする。全scheme fiber、全境界stack、疎な全最小関係、det最小族、Fourier絶対規格化は追加研究として保持する。

主原稿末尾のAI statementに、数学的主張・証明・計算結果および引用文献の人間による最終チェックが未実施である旨を明記する。現行v0.38は、全例外曲面・全cusp fiberの被約台の正規化・Luna局所商を証明付きで統合した。新しい二本の局所検算はPASSし、LuaLaTeX・latexmkで269頁の組版と主要21頁の表示確認を完了した。詳しい確認範囲は研究ノート第5節を正本とする。既存の大規模な全生成・関係計算を今回全て再実行したとは扱わない。

本リポジトリはprivateであり、編集・保存を共著者の公表承認や投稿として扱わない。研究全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。証明・詳細todo・計算の正本は本repoに置く。

公表計画策定時には原稿の構成・依存と一次資料を確認した。主原稿v0.38とその数学的結果は変更しておらず、この計画更新のために既存の組版・checkerを再実行してはいない。
