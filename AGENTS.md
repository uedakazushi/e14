# e14 の研究・編集指示

2026-11-30 / v1.25

## 入口と目標

最初に `00_research_plan.md`、`README.md`、必要な `notes/research_notes.md` を読む。
対象は `P=U⊕E6(-1)` 偏極K3曲面、直交補格子は `Q=2U⊕E8(-1)⊕A2(-1)`。
主目標は保型形式環の構造・Borcherds判別式と、周期orbifold・stacky Proj・Looijenga模型の比較を、公表価値の高い正確な定理として完成することである。Aの環・欠損の証明と、Bの全境界の局所環・canonical modificationsを維持する。Looijengaの全semitoric模型は正の鏡因子環の相対Projと同定済み。quartic HKLでは三壁の完全接表現と明示部分族のRees模型まで比較済み。正規化した全arrangement模型もW2と同定済み。最後のHKL chamberの被約閉包の正規化はZ7,Z8,Z9についてBB6⁺,Δ7,BB8と同定し、正規化後のHodge収縮のStein因子もBB6,BB7,BB8と決定した。途中の壁のstrict transform・共通模型を優先し、局所表現の一致を大域同定と取り違えない。
主原稿Aは本文を持つ `papers/e14.tex`、独立稿Bは `papers/e14-compactifications.tex`、独立稿Cは `papers/e14-e7.tex`。節は `papers/sections/`、文献は `papers/references.bib`。
原稿の構成は `papers/README.md`、計算・証明書の復元と検算は `scripts/README.md` を参照する。

## 公表計画の運用

- 既に得られた成果を確実に公表できる形にする作業へ、研究資源の過半を配分する。通常は中心証明の監査・一次文献との照合・原稿整備・必要な再現確認におよそ三分の二を充て、追加研究は残りの範囲で行う。Cの公表準備と、その依存先であるAの周期比較・B前半のBB閉埋め込みを先行する。対象を限定した監査の実施範囲と未確認点をノートへ統合し、全稿監査や人間の公表判断へ格上げしない。途中のHKL壁や全annihilatorなどの追加成果を、既存主定理の公表準備の一律の前提にしない。
- A＝E6の環・欠損・判別式、B＝Looijengaコンパクト化・境界・modular stacks、C＝E7の環・半不変加群・標準解消の三稿とする。現行版はA v0.44、B v0.54、C v0.7。証明は一か所に保持し、各稿は相手のauxなしで組版する。
- 証明依存はA→B前半のBB閉埋め込み・高Veronese制限→Cの全重さ制限と標準解消→B後半のHodge粗商の応用。Bの全コンパクト化・境界の主定理はこの応用を使わない。Aの番号、Cが使うB前半の番号、Bが使うCの番号は編集後に照合する。CのE7生成・有限表示にはAの追加定量結果が必要である。
- 既存の有効な証明と数学的に価値ある補論は保持し、本文・査読対象の補論・再現資産の役割を分ける。頁数のために証明を削らず、同じ本文を複製しない。
- 非多項式性、反射形式のquasi-pullback、stackの代数化、有理型環の多項式性は既知の入力と具体的成果を区別する。Looijenga、Laza–O'Grady、Ascher–DeVleming–Liuとの対象・群・次数・射の比較を行い、quartic K3のHKL予測が既に解決されていることを踏まえる。
- `odd:small-deficiency-support` はBWB次数を保持してi≤2へ強化し、核心定理からHilbert相反・23零錐式への依存を除いた。原典・独立点検・小さい整数検算の範囲を保持し、残る周期比較・全境界の射の延長を優先監査する。新しい全scheme fiber、全最小関係表、Fourier絶対規格化の完了を、既存主定理の公表の一律の条件にしない。
- 相対Projによる特徴付け、Hodge cohomologyとSerre双対性、鏡比と標準類の関係はv0.39に証明付きで統合した。一般原理の既知性、具体的適用、新規性の未確認を区別する。E7全環は `e7ring:modular-surjection` で同定しCM性を証明した。69最小生成・最大46は `verify_e7_generators.py` のQQ認証を用いる。全関係は重さ166以下の有限border行列式で指定する。735最小関係のQQ計算は重さ54までであり、全次数の最小表と区別する。69生成にはAの偶数153全生成を用い、129偶数元とc²で消える24奇数積を区別する。奇数部分全体の生成認証は必要ない。166上界には八元正則列と元23式上の214加群生成族によるt0=66、153変数の有限表示を追加使用する。Φ195の存在はWangの既知結果、係数比較と生成数の先行性は未確認。分割・数学的再検証・計算再実行・公表承認は別々に報告する。

## 正確性と共同原稿

- `looglobal:arrangement-is-w2` は全arrangement模型=W2を証明する。境界での実際の三鏡ideal、fiber次元≤1、境界次元≤3、有限商の分岐指数を保持した−Eのamplenessを入力とし、flat base changeや被約中心idealの二生成性を仮定しない。
- `loosemi:*` のsemitoric同定には境界support次元と正の鏡のamplenessを用いる。鏡交叉の閉包・誘導配置はLooijenga2003 §5A・§7、有限延長はYu–Zheng2020 Theorem A.10の仮定と安定化群を明記する。normalizationの追加条件A.3を無確認で援用せず、一般点単射は本件で示す。2003年著者版Cor7.5の一次元交叉条件を無確認で援用しない。`hkl:*` の形式的な部分族比較と大域HKL閉包の同定を区別し、quartic側の一般μ2を保持する。
- `loosemi:nested-positive-models` はE7の誘導配置semitoric=Δ7、及びBB8→BB6⁺の閉埋め込みを与える。これは粗空間の主張で、CのHodge粗商応用は証明入力にしない。`hkl:last-chamber-normalizations` は最後のchamberの三閉包の正規化、`hkl:last-chamber-stein` は正規化sourceのHodge収縮のStein因子を与える。Λ19=N⊕D9でfull Γ19=O⁺を使い、normalizerの線形核W(B6)・像O⁺(Q6)とstable群Γ6との差μ2を保持する。proper restrictionはH6で、nodal H2を加えない。Z7は六鏡に含まれるがcodim7でflatではない。Yu–Zheng A5/A10の一般部分空間と境界face・supportの証明を使い、鏡交叉だけの補題やarrangement complementのA14を直接適用しない。閉包自体の正規性、途中のstrict transformとstack比較は未決定である。Bbar→BB6はE8上でP¹ fiberを持つので有限でなく、最後のHodge収縮のStein因子はBbarではない。hと直接同一視する課題を立てず、途中の共通模型・正規化グラフを比較する。
- 編集後は三稿の必要な範囲を再組版し、外部引用番号と移設した証明を照合する。実際のページ数・画像確認・警告・計算の再実行は研究ノート第5節を正本とする。組版、数学的検証、ソース保存、人間の最終確認を区別する。

- Bの `phase:*` は正負の鏡の相対Proj、BB6/BB7のcanonical modifications、W2の正の模型への(1,3)変更、グラフのCox wallを扱う。正の模型とΔ7のterminal/canonical性と、未確認のW2全域のcanonical性を区別する。一般j（∞を含む）のh scheme fiberは全閉点で被約と証明したが、特殊j0/1728へ無条件に拡張しない。


- AI statementに生成AIの利用範囲と人間による最終チェックの未実施を明記する。人間による確認が実際に完了したと明示されるまで、この記載を維持する。
- ユーザーの指定により三稿の著者欄、PDF著者メタデータ、本シリーズ草稿を引用する文献の著者欄を空白とする。既刊の文献の著者情報は維持する。編集・保存から公表承認を推定しない。
- 正定値根格子の符号、領域の連結成分を保つ群、stable/full、det character、粗空間とHodge lineを区別する。
- `H2` はprimitive norm -2、`H6` はprimitive norm -6 かつ divisibility 3 の鏡。全てのnorm -6ベクトルを一括しない。
- 周期stack Xj、Hodge線束による相対coarse stack Yj、粗空間、コンパクト化を区別する。frameはdual frame `(λ∨)×` を用いる。内部のcoarse包含はLO2019の既知結果で、BB閉埋め込みはincidence商の正規性から別に証明済み。interiorのstack閉埋め込みだけからboundary stackや全次数の制限全射性を推定しない。E6→E7の全射性は既存BB閉像と係数環の正規性から別に証明済みで、E7→E8の全余核はC(-4)だけと決定済みである。像の22生成・121最小関係と正規化後の多項式環を区別する。
- H6のorbifold上の正規化はX7、Sing_red(H6)=X8×BS3。通常X8の自然な射を閉埋め込みと書かない。Y8⊂Y7⊂Y6はinteriorでの閉埋め込みである。
- 粗空間は内部でQ-factorialだが、M7⊂M6とM8⊂M7は一般にはCartierでない。μ4周期点の指数2・13生成元の反例を保持する。BB全体のrational singularitiesと内部のquotient singularitiesを区別する。BB6・BB7は境界で非Q-Gorenstein、鏡のQ-Cartier比は一般一次元cuspでそれぞれ1:27・1:57である。Lunaの係数商はj∞も含むが、零次元cuspの算術境界stackとの同定は別問題。
- Looijengaの多項式環TはH6に極を許す。E7局所weighted blowupの重みを半分にする操作は粗空間に限り、stackのμ2を消さない。E8のstack重み(2,3)とgeneric coarse重み(1,3)、C一般点側の11重みを区別する。逆写像の不定集合はC全体、順方向はBB8。二段階の正規射影的W2から全グラフへのprojective small Q-factorialization hを構成済みであり、境界で非自明な収縮がある。グラフ自体は有理特異点を持ちCMだが非Q-Gorenstein。有理特異点からfinite quotient singularityを逆に結論しない。第二例外因子はBB8×Cへ同型、第一例外因子はBB7へ写り、その例外曲面S7は全境界点へP¹を収縮する。一般収縮曲線でK_W2·F=29。W側の全被約fiberはpでBB7、Cの他の点でBB8、C外で一点。BB6側の全被約cusp fiberは正規な既約曲面で、境界Z∂≅J14も全域で正規。一般jの実際の環はB=Cで、未正規化像B0とは異なる。ambientなscheme構造は未確定。S7/J14の多重度3・2とΔ7→BB7・hの一般横断長さ4・2を混同しない。hの全閉点のscheme構造を一般点の計算から推定しない。
- E7の全det加群はξC7,28、全環はR7[Phi195]の正規化である。重さ197の形式が非正規性を示し、detの全最小生成系は29個のtop族と28個のK族、計57個で最大重さ255、全指標環は126最小生成である。全hの2h+1生成・最小性はE8制限完全列と二次零評価から証明する。R7のa=-184・type=57と、全det環のGorenstein性・a=11を区別する。Projは同型であり、次数付き錐の二次拡大を粗周期空間の二重被覆と呼ばない。E8の商判別式Q8にはb7²因子があり、P8=Q8/b7²を既約因子として区別する。Q7の特殊化−729 b7 Q8、Phi252への準引き戻し、係数法線t²=a5/b7の定数±27iとFourier絶対規格化を混同しない。
- E7のC1には116最小関係、C_hの関係核にはh個のK1のshiftの直和分解があり、det57元には3248最小R7加群関係（209〜301）がある。C_+の全最小相対関係は116一次式と一二次式。全指標環の最小関係は自明指標関係、3248加群関係、1653積関係に分かれ、最高510は鋭い。47個の制限零生成元だけが制限核idealを生成するとは仮定せず、R[u]でのmonic消去を使う。116基本式のQQ展開と、未実行の1653積の69変数全展開を区別する。
- C_hの0≤h≤28のCM十分性はVdB1991 Theorem1.3(1)のstrongly critical判定でも得られる。`e7cm:strongly-critical-comparison` の有理証人・安定点仮定を保持し、独立証明による鋭さ・欠損と区別する。VdB1999のCondition(*)は本表現で不成立である。異なる不安定部分空間が同じG-飽和を持つ二つの1PSを同じ注意に記し、当該一般公式を証明入力にしない。Broer1994の分類定理の本文照合と網羅的な新規性確認は残る。
- R7とC_+の頂点の因子類群はともにZで、標準類はそれぞれ28・29、頂点はともに非Q-Gorensteinである。R7の階数1 MCM類はC0,…,C28、C_+ではP^0,…,P^29。K1は階数2の直既約MCM加群。C29の最初の欠損H¹¹=C(72)は重さ−72であり、符号を保持する。N7は分岐したdeterminant被覆であってindex-one coverではない。主束・双対性の証明とcheckerの次数照合を区別する。
- E7の相対標準Projは二つのA¹²で覆われる滑らかなsmall解消で、頂点fiberはP²の二重直線。そのfiberを除いたHodge粗商はΔ7であり、Hodge shift−72と `O_X(1)` の降下 `E−4λ` を保持する。二重線をBBのcusp fiberと混同しない。全欠損E_hは116式の有限行列で指定し、最小生成数2h−57。`E30=C[u,v](−62)`は作用をresidueで同定し、Hilbert級数だけで加群同型としない。h≥30の欠損がCMとなるのはh=30,31,32だけ、全h≥33でdepth0である。全H⁰は `coker(D7:B_(-s-1)→B_(-s))(-72)`（s=h−29）であり、H¹は零、H⁰を除いた商は二次元CM。h≥30のCM商のannihilatorはR7∩(a5,b7)^(h−29)B7でp-primary、境界idealの消滅指数h−29は一般点でも鋭い。h≥33の完全列は次数を忘れ頂点で局所化しても非分裂で、CM商も同じ2h−57最小生成。有限長部分の最初の重さは全sで決定した。分母の有限濾過・純分母の検出・生成次数による証明と有限QQ/整数検算を区別する。有限長部分を含む全annihilatorと非零拡大類の同型型は未決定。負制限の余核J_s/I_sは全H⁰とは限らず、I_sをR8-idealと仮定しない。
- 負のC_hのdepthも双対化複体のbidualityから決定する。h=−4,−3,−2ではdepth4、h=−1またはh≤−5ではdepth2。C_h自体のdepthと欠損E_hのdepthを混同しない。`H²(C_(-m))=T_(m−1)` のshiftと、H³の消滅・H⁴の双対的記述を保持する。
- 係数半不変式環の厳密計算と、保型形式環との周期比較を分ける。有限重さの計算から全生成性・全関係式を結論しない。 Aの周期比較では有理big nef類の存在と固定small coneへの適合を分け、固定埋め込み型は係数局所族と連結な開集合を通じて追う。KoecherにはGHS2013刊行版のDefinition6.4・pp.495–496を用い、有理Witt指数2<12と有限指数群の条件を確認する。
- 共通記法は `R=A(Γ)`、`A=R_even`、`M=R_odd`、`𝒜=R⊕M_det`。奇偶被覆とdeterminant被覆を区別する。全核を指定する行列式表示は既に得られており、未実施の疎な全係数展開・最小化と混同しない。
- 証明済み、外部定理を入力とする帰結、追加仮定付き、未証明、計算による確認を明示し、新規性の未確認を保持する。
- 誤りが判明したら依存する本文・要約・方針を同時に直す。有用な障害は研究ノートに残すが、訂正履歴を蓄積しない。

## 現行資料と保存

- 研究方針・研究ノート・公表用原稿を現在の成果へ統合する。旧稿・バックアップ・作業日誌・大量の再生成可能出力を現行一式に追加しない。
- 有効な証明・計算・入力を失わず、整理前に内容を移して参照を確認する。原稿・計算の正本を二重化しない。
- 原則日本語LuaLaTeX。`research-hub/papers/paper-template.tex`、同 `papers/README.md` を参考に、`.latexmkrc` と `.vscode/` を整合させる。
- repo直下で `latexmk`。PDFとSyncTeXは `build/`。PDF・組版中間物・キャッシュをGitで追跡しない。VS Code UIでの確認とレシピ相当CLIの成功を区別する。
- GitHub の `main` を正本とし、通常コミットで保存する。15〜30分を目安に切りのよいところで保存し、他者の変更を保持する。force push、Git履歴の改変、GitHub Actionsの追加・起動をしない。
- 保存と通常pushは承認不要。privateの公開範囲を維持する。Libraryへの定常的な二重保存やZIPは不要で、push不能時の緊急保存または明示依頼時だけ利用する。既存Libraryファイルは削除しない。
- 認証制約によりGitHubコネクタのGit Data APIを用いる場合も、最新headを読み、現在のtreeを基に通常の親付きコミットと非forceのref更新を行う。

## 研究の区切り

1. 本repoの原稿・ノート・方針・READMEと再現手順を現状へ更新し、必要な計算・組版・参照を確認して保存する。
2. 植田側の研究管理として [research-hub](https://github.com/uedakazushi/research-hub) の最新の指示とREADMEを読み、本研究の概要、主要到達点、確実性、核心、次の一手、依存、正本・再開先、実際の資料確認日を更新する。この個人hub作業を他の共著者の義務にはしない。
3. 詳細todo・証明・作業履歴をhubに複製しない。実質変化がなければ日付だけを更新しない。他研究と並行変更を保持し、hubのmainへ通常保存する。
4. 対象repo保存とhub更新の成否を別々に確認する。hub更新に失敗しても研究成果の保存を優先し、未反映項目と理由を報告する。


