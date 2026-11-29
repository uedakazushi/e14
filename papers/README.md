# 二つの公表稿と組版

2026-11-29 / v1.15

主原稿Aは [e14.tex](e14.tex)、独立稿Bは [e14-compactifications.tex](e14-compactifications.tex)。いずれも日本語LuaLaTeXの公表準備稿で、Aはv0.40、Bはv0.48。著者は Kenji Hashimoto、Kazushi Ueda。二稿とも本文・abstract・序論・残る問題・AI statement・文献を備える。

## 各稿の役割

| 原稿 | 中心結果 | 独立読解のための基礎 |
| --- | --- | --- |
| A：保型形式環とCohen–Macaulay欠損 | 全中間局所コホモロジー・Buchsbaum性・全Veronese分類、232最小生成と全核の行列式表示、係数判別式とBorcherds積 | 群・small cone・Weierstrass模型・周期比較・係数半不変式環を証明する |
| B：modular stacksとコンパクト化 | E7の69最小生成・全関係上界166・標準加群と全指標環、E8制限の全欠損と像の全最小表示。全域の二段階変更とsmall収縮・有理特異点、内部arrangement比較・全jの境界局所商・全被約境界の正規性、orbifold/Hodge stack/coarseでのE7/E8層 | 定性的入力・係数・最小性・Hodge重さ・二つのchartを [geometry_foundations](sections/geometry_foundations.tex) に再述する。生成・有限表示・正則列の追加入力はE7節でAのv0.40の定理番号を指定する |

Bの大域的幾何とE7の全射性・環構造の同定は、Aの定性的入力から証明する。E7の69最小生成はAの232生成定理を、全関係上界166はAの生成・有限表示・八元正則列の結果も追加で使う。重さ54以下の735最小関係は別の厳密QQ計算であり、その有限範囲の計算から全関係の生成性を推定しない。Aの証明はBを使わない。Aの序論によるBの紹介は証明への入力ではない。長い証明は一か所に保持し、二稿で共有するソースは組版の [common.tex](styles/common.tex) と [references.bib](references.bib) だけである。

## Aの読む順序

| 役割 | 分割ソース |
| --- | --- |
| 主定理・文献比較 | [introduction_algebra](sections/introduction_algebra.tex) |
| 共通の幾何学的基礎 | [groups](sections/groups.tex)、[geometry](sections/geometry.tex)、[periods](sections/periods.tex) |
| 係数環・局所chart・低重さの例 | [invariants](sections/invariants.tex) |
| Hilbert級数・境界極の加群 | [hilbert_boundary](sections/hilbert_boundary.tex) |
| 標準加群・欠損・Buchsbaum・Veronese・Hodge cohomology | [canonical](sections/canonical.tex) と、そこから読む [parity](sections/parity.tex)、[odd_bounds](sections/odd_bounds.tex)、[odd_products](sections/odd_products.tex)、[odd_quotients](sections/odd_quotients.tex) |
| 有限帰着・零錐・生成の認証 | [generation](sections/generation.tex)、[quotients](sections/quotients.tex) |
| 判別形式と全関係 | [borcherds](sections/borcherds.tex)、[source_presentation](sections/source_presentation.tex) |
| 数学的補論：明示的部分環と正規化 | [plucker_models](sections/plucker_models.tex)、[boundary_models](sections/boundary_models.tex) と、そこから読む [normalization](sections/normalization.tex)、[two_charts](sections/two_charts.tex) |
| 数学的補論：純八次・固定係数次数 | [pure_octic](sections/pure_octic.tex)、[pure_octic_odd](sections/pure_octic_odd.tex)、[mixed_modules](sections/mixed_modules.tex) |

補論も査読対象の証明本文である。Plücker模型、CM環の非CM正規化、導手、純八次の完全表示、固定係数次数の加群の有効な内容を保持する。計算コードや旧稿を読むことを、証明を読む前提にはしない。大きな源係数・認証入力は [certificates/](../certificates/) と [scripts/](../scripts/) に置く。

全生成性は局所cohomologyからの有限帰着と保存証明書の階数検算を合わせて得る。全核の行列式表示と、疎な最小関係表の全展開は別である。原稿の後方参照がある場合も、数値計算だけから全次数の生成性を推定しない。

## Bの読む順序

| 役割 | 分割ソース |
| --- | --- |
| 主定理・先行研究との位置付け | [introduction_geometry](sections/introduction_geometry.tex) |
| 定性的入力・記法 | [geometry_foundations](sections/geometry_foundations.tex) |
| 周期orbifold・Hodge相対coarse・E7/E8慣性 | [modular_stacks](sections/modular_stacks.tex)、[modular_strata](sections/modular_strata.tex) |
| Looijengaの有理型多項式環と基底曲線 | [meromorphic_models](sections/meromorphic_models.tex) |
| 粗空間とBB閉包の包含 | [coarse_modular_varieties](sections/coarse_modular_varieties.tex) |
| E7の全環・69最小生成・関係上界166・Φ195・全det加群・標準加群、E8制限像の全最小表示 | [e7_restriction](sections/e7_restriction.tex)。全射性と環構造の同定は定性的入力、69最小生成と上界166にはAの生成・有限表示・八元正則列の結果を追加使用 |
| E8局所模型・端点・大域的グラフ | [e8_birational](sections/e8_birational.tex)、[curve_endpoint_models](sections/curve_endpoint_models.tex)、[e8_global_modification](sections/e8_global_modification.tex) |
| 鏡のQ-Cartier比と境界 | [boundary_modifications](sections/boundary_modifications.tex) |
| small収縮と反射的標準環 | [e7_boundary_contraction](sections/e7_boundary_contraction.tex) |
| 全被約境界の正規性・全cusp fiber・tameな形式函数 | [cusp_fibers](sections/cusp_fibers.tex) |
| Luna局所商と特殊scheme fiber | [cusp_local_models](sections/cusp_local_models.tex) |
| 正負の反射的因子環・canonical modifications・実際のCox wall | [boundary_chambers](sections/boundary_chambers.tex) |
| 全semitoric模型・収縮標的・負の鏡因子環 | [looijenga_comparison](sections/looijenga_comparison.tex) |
| Quartic HKLの完全接表現・有限群・明示部分族のRees模型 | [hkl_transverse_models](sections/hkl_transverse_models.tex) |

E7節では、69生成元の全関係を重さ166以下の有限border行列式で指定する。厳密QQ計算による735最小関係は重さ54以下の結果であり、全次数の疎な最小関係表は未構成である。この関係数からR7は完全交叉でない。`C^(7)_h=(ker D7)_(ell=h)` と置くと全det加群は `ξ C^(7)_28`、`ξ²=a5 Q7`、`deg ξ=(83,−28)` であり、全指標環は `R7[Phi195]` の正規化である。det加群はΦ195一元では生成されず、29個の `ξa5^(28−j)b7^j` と28個の `ξK a5^(27−j)b7^j`（K=7a4b7−5a5b6）の計57個が全最小生成系である。全指標環は126最小生成・最大重さ255。標準加群は `ω_R7=C^(7)_28(−72)`、`a(R7)=−184`、typeは57なのでR7はGorensteinでない。一方、全指標環N7はGorensteinで `ω_N7=N7(11)`、`a(N7)=11` となる。

同じ節の `e7e8:*` では、E8制限の余核を正確に `C(−4)` と決定する。制限像 `S8=C[u²,u³,xi,u xi]` は22個で最小生成され、全関係の最小生成系は121個の二項式、最大重さは92である。正規化は既知の11変数多項式環 `R8=S8[u]`、導手は `(u²,x1,…,x10)R8=S8,+`。S8の頂点の深さは1で、`H¹_(S8,+)(S8)=C(−4)`、ProjはR8と同型である。全h≥1の制限完全列 `e7semi:exact` と二次零の評価商から、C_hの2h+1最小生成を証明する。`e8disc:*` は普遍係数のQ8からb7²を除いた既約因子、特殊化定数−729、Phi252への準引き戻し、既知のE8全指標環を扱う。E7の全次数の有限表示、有限範囲の最小関係計算、E8制限像の全最小表示を区別する。

**全半不変加群の最小関係と全指標環の表示。** C1の三元a5,b7,Kには116本の全最小関係があり、重さは18〜56である。その関係核K1に対し、C_hの関係核は `K_h=⊕_(j=0)^(h−1) K1(−4(h−1)−2j)` と分解する。従って全hの最小関係数は116h、det57元の最小加群関係は3248本・重さ209〜301である。非負半不変式代数は三元に対する116一次式とK²の一二次式、計117最小相対関係で表示できる。全指標環の最小関係は自明指標環の最小関係、3248加群関係、1653積関係の三部分に分かれ、最高重さは510ちょうど、最小関係総数は `μ(I_R7)+4901` である。116基本式は既存69生成元でQQ展開・検算済み。1653積は係数判別式による三族の公式で指定し、69生成元による全係数展開は未実施である。証明はBの `e7pres:*` と `e7full:*`。

**因子類群・CM範囲と直既約関係核。** R7の大域と頂点の因子類群は `Z[C1]`、標準類は28倍で、`ω_R7^[m]=C_(28m)(−72m)` の最小数は56m+1。従って頂点は非Q-Gorensteinである。全整数hについてC_hがMCMとなる条件はちょうど0≤h≤28であり、正のh≥29ではdepth 11。最初の欠損は `H¹¹(C29)=C(72)`（重さ−72）で、E8制限の余核C(−4)を有限双対性で移したものである。頂点の階数1 MCM加群は29種類、基本関係核K1は階数2の直既約MCM加群となる。C_+は標準成分 `(ω_C+)_(k,h)=(C_(h+28))_(k−72)`（h≥1）を持ち、type59・a=−188。正ell ideal Pは通常冪とsymbolic powerが等しく、類群は大域・頂点ともZ[P]、標準類は29倍。頂点の階数1 MCM加群はP^0,…,P^29の30種類で、こちらも非Q-Gorensteinである。証明はBの `e7plus:*`、`e7cm:*`、`e7pos:*`。これらは主束・双対性による証明であり、有限Hilbert係数だけからの推定ではない。

**標準解消と全高次欠損。** `X7+=Proj_R7 C_+` は二つのA¹²で覆われる滑らかなprojective small解消で、`ω_X=O_X(28)(−72)`。R7の反射的標準環の相対Projでもあり、canonical次数1の57元で生成する。頂点のscheme fiberはP²内の二重直線で、被約P¹の法束も決定した。頂点fiberを除いたHodge粗商は既存のΔ7であり、Hodge twistを保持すると `K_Δ7=28E−184λ` を回復する。C_+の正ell ideal Pのblowupも `Tot_X O_X(−1)` という滑らかなsmall canonical modificationとなる。

**欠損加群の全表示。** `E_h=Ext¹_R7(C_h,ω_R7)` はh=28+n≥29に対し、116基本式から作る `(2n−1)×116(2n+1)` 行列の余核で完全に指定でき、最小生成数は2h−57である。行列の列を全て最小関係と主張しない。E29=C(−72)に続き `E30=C[u,v](−62)`（重さu=4,v=6）をR7作用も含めて同定した。h≥30の全台は `Spec Q0`、`Q0=C⊕(u,v)² C[u,v]` で次元2。E30はCMだがh≥31のCM性・台上の厚みは未決定。負の制限には有限長の障害があり、s=4のquartic invariantが非lift例となる。証明はBの `e7cone:*`、`e7def:*`、`e7proj:*`。

**被約例外集合。** 全例外集合は二次元境界Spec Q0の被約逆像であり、その正規化はP¹×A²。正規化余核は頂点の被約曲線F≅P¹上のO_F(1)で、頂点以外では同型となる。これはambientな頂点fiberの二重直線のnilradical O_F(−1)と異なる。二chartの像環 `C[w,z,r²,r³,zr]` と `C[α,t,r²,r³,tr]`、正規化の厳密な貼合せを `e7proj:exceptional-normalization` に記す。全例外集合であることはE29・E30によるfiberのcohomologyとStein連結性から証明する。

`loo:interior-arrangement` は内部の通常orbifold blowupと粗グラフを同定する。`phase:*` はcanonical modificationsと実際のCox wall、`loosemi:positive-proj` はLooijengaの全semitoric模型の同定、`looglobal:arrangement-is-w2` は全arrangement模型=W2と両射の整合を証明し、hを標準graph射として同定する。`hkl:*` は完全接表現と明示部分族の局所模型を与え、大域HKL閉包とは区別する。全被約境界の正規性と有理特異点の証明は `cusp:*` に保持する。2026-11-29にA v0.40を208頁、B v0.48を171頁としてLuaLaTeX・latexmkで再組版し、両稿の最終logに未解決参照・引用とOverfull boxがないことを確認した。Bの摘要・序論・標準解消・欠損・例外集合・Hodge商・文献の16頁、Aの文献1頁を画像確認した。全頁の目視や全証明の再監査とは区別する。実際の計算・組版・視認の確認範囲は研究ノート第5節に記す。

## 編集・引用の規約

- 共通記法は `R=A(Γ)`、`A=R_even`、`M=R_odd`、`𝒜=R⊕M_det`。奇偶被覆とdeterminant被覆、coarseとstack、重みの共通因子を除いた次数を区別する。
- Aの分割ファイルは `% !TeX root = ../e14.tex`、Bは `% !TeX root = ../e14-compactifications.tex` とする。共通preambleは独立した主原稿ではない。
- BからAへの引用はbibliographyの固定版v0.40を指す。Aの定理番号・版が変わったらgeometry_foundationsとe7_restrictionの引用番号・版を一緒に照合する。相手のauxへの依存は作らない。
- 新しい成果は適切な節へ統合し、旧版・編集記録・重複証明を現行資料へ追加しない。主張の状態と検証範囲は [研究ノート](../notes/research_notes.md)、優先順位は [研究方針](../00_research_plan.md) を正本とする。

## 組版

LuaTeX-jaを含むTeX Live / MacTeXとlatexmkを用い、repo直下で実行する。

```sh
latexmk
```

`.latexmkrc` は `papers/*.tex` の二稿を対象とし、各主原稿のあるpapers/を基準にinputと文献を解決する。一方だけを組版する場合は次のいずれかを使う。

```sh
latexmk papers/e14.tex
latexmk papers/e14-compactifications.tex
```

出力は `build/e14.pdf`、`build/e14-compactifications.pdf` とそれぞれのSyncTeX。PDF・中間生成物はGitでは追跡しない。VS Codeでrepo全体を開き、LaTeX Workshopの既存のレシピを用いる。root magic commentは維持し、program指定でレシピを迂回しない。

数学的点検、計算の実行、引用番号の照合、組版とPDF表示、VS Code UIの操作、人間による最終確認は別々に報告する。実際の最終確認範囲は研究ノート第5節に記す。

