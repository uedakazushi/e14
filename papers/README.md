# 二つの公表稿と組版

2026-11-29 / v1.10

主原稿Aは [e14.tex](e14.tex)、独立稿Bは [e14-compactifications.tex](e14-compactifications.tex)。いずれも日本語LuaLaTeXの公表準備稿で、Aはv0.40、Bはv0.43。著者は Kenji Hashimoto、Kazushi Ueda。二稿とも本文・abstract・序論・残る問題・AI statement・文献を備える。

## 各稿の役割

| 原稿 | 中心結果 | 独立読解のための基礎 |
| --- | --- | --- |
| A：保型形式環とCohen–Macaulay欠損 | 全中間局所コホモロジー・Buchsbaum性・全Veronese分類、232最小生成と全核の行列式表示、係数判別式とBorcherds積 | 群・small cone・Weierstrass模型・周期比較・係数半不変式環を証明する |
| B：modular stacksとコンパクト化 | 全域の二段階変更とsmall収縮・有理特異点、内部arrangement比較・全jの境界局所商・全被約境界の正規性、orbifold/Hodge stack/coarseでのE7/E8層 | [geometry_foundations](sections/geometry_foundations.tex) にAの定性的入力・係数・最小性・Hodge重さ・二つのchartを再述し、Aのv0.40の定理番号を指定する |

Bの大域的幾何とE7構造定理は232生成元や全関係の大規模計算に依存しない。E7の69最小生成の数値だけがAの232生成定理を追加で使う。Aの証明はBを使わない。Aの序論によるBの紹介は証明への入力ではない。長い証明は一か所に保持し、二稿で共有するソースは組版の [common.tex](styles/common.tex) と [references.bib](references.bib) だけである。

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
| E7の全環・制限全射性・69最小生成・Φ195と係数判別式 | [e7_restriction](sections/e7_restriction.tex)。構造は定性的入力、最小生成数はAの232生成定理を追加使用 |
| E8局所模型・端点・大域的グラフ | [e8_birational](sections/e8_birational.tex)、[curve_endpoint_models](sections/curve_endpoint_models.tex)、[e8_global_modification](sections/e8_global_modification.tex) |
| 鏡のQ-Cartier比と境界 | [boundary_modifications](sections/boundary_modifications.tex) |
| small収縮と反射的標準環 | [e7_boundary_contraction](sections/e7_boundary_contraction.tex) |
| 全被約境界の正規性・全cusp fiber・tameな形式函数 | [cusp_fibers](sections/cusp_fibers.tex) |
| Luna局所商と特殊scheme fiber | [cusp_local_models](sections/cusp_local_models.tex) |
| 正負の反射的因子環・canonical modifications・実際のCox wall | [boundary_chambers](sections/boundary_chambers.tex) |
| 全semitoric模型・収縮標的・負の鏡因子環 | [looijenga_comparison](sections/looijenga_comparison.tex) |
| Quartic HKLの完全接表現・有限群・明示部分族のRees模型 | [hkl_transverse_models](sections/hkl_transverse_models.tex) |

`loo:interior-arrangement` は内部の通常orbifold blowupと粗グラフを同定する。`phase:*` はcanonical modificationsと実際のCox wall、`loosemi:positive-proj` はLooijengaの全semitoric模型の同定、`looglobal:arrangement-is-w2` は全arrangement模型=W2と両射の整合を証明し、hを標準graph射として同定する。`hkl:*` は完全接表現と明示部分族の局所模型を与え、大域HKL閉包とは区別する。全被約境界の正規性と有理特異点の証明は `cusp:*` に保持する。現行A v0.40（208頁）とB v0.43（125頁）は2026-11-29にLuaLaTeX・latexmkで組版済み。最終logの未解決参照・引用とOverfull boxはない。新E7節36–45頁、摘要、修正したHKL数式を画像で確認した。

## 編集・引用の規約

- 共通記法は `R=A(Γ)`、`A=R_even`、`M=R_odd`、`𝒜=R⊕M_det`。奇偶被覆とdeterminant被覆、coarseとstack、重みの共通因子を除いた次数を区別する。
- Aの分割ファイルは `% !TeX root = ../e14.tex`、Bは `% !TeX root = ../e14-compactifications.tex` とする。共通preambleは独立した主原稿ではない。
- BからAへの引用はbibliographyの固定版v0.40を指す。Aの定理番号・版が変わったらgeometry_foundations内の引用番号と版を一緒に照合する。相手のauxへの依存は作らない。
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

