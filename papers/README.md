# 原稿の構成と組版

2026-11-29 / v1.6

主原稿は [e14.tex](e14.tex)。現行v0.39は日本語LuaLaTeXの統合稿として、序論、証明、具体例、残る問題、AI利用声明、参考文献を含む。著者は Kenji Hashimoto、Kazushi Ueda。源係数と計算証明書は [certificates/](../certificates/) と [scripts/](../scripts/) に置く。

## 公表する論文の構成方針

二本を基本とする。A「保型形式環・Cohen–Macaulay欠損・判別形式」を `papers/e14.tex` に残し、B「modular stacks・Looijenga模型・境界の双有理幾何」は `papers/e14-compactifications.tex` を予定する。Bのファイルは未作成で、物理的な分割も未実施。現在の証明を読む際は引き続きe14.texを正本とする。

Aの中心は係数環との同定・最小232生成、全局所コホモロジーとVeronese分類、係数判別式とBorcherds積。Bの中心は全グラフとsmall収縮、全jの境界局所商と非Q-Gorenstein性、E7/E8の慣性・埋め込みの相違である。共通基礎をAに置き、Bが必要とする定性的な結果を正確に引用する。Bの大域的幾何をAの有限帰着に使う循環は作らない。

各稿の序論を [introduction_algebra](sections/introduction_algebra.tex) と [introduction_geometry](sections/introduction_geometry.tex) に置き、主原稿から読み込む。前者は欠損・有限表示・判別形式、後者は全域模型・境界・stack/coarseの三群を中心にし、主要依存表は研究ノート第1節に置く。必要な証明は本文または査読対象の数学的補論に残し、独立に価値あるPlücker模型・導手・純八次・固定係数次数の結果を失わない。大きな係数表は再現資産として指定する。幾何を移しただけでも環側は大きいため、固定の頁数に合わせるのでなく、主定理への論理的役割で配置を決める。

分割時には分割ソースのroot指定、input、相互参照、文献、組版・VS Code設定を同時に更新する。既存の本文を二つの原稿に複製せず、移動と検証が終わるまで元の有効な証明を失わない。詳細な優先順位と公表条件は [研究方針](../00_research_plan.md) を正本とする。

## 読む順序と証明の所在

序論の既存七定理の内容を保持して、A/B各三群へ再配列した。Aは局所コホモロジーとVeronese、係数環との同定・有限表示、Borcherds判別式。Bはグラフ・例外集合・反射的標準環による特徴付け、全cusp fiberと局所商、modular stacksと粗空間のE7/E8層である。最後の群はstackとcoarseの二つの定理を含む。各主張の完全な証明へ相互参照を付け、内部coarse包含の先行性をLO2019に帰属した。

| 論理上のまとまり | 分割ソース | 内容 |
| --- | --- | --- |
| 二つの公表単位の序論 | [introduction_algebra](sections/introduction_algebra.tex)、[introduction_geometry](sections/introduction_geometry.tex) | 三群ずつの中心結果、証明への参照、既知結果との差分。本文は統合稿のまま |
| 周期空間と係数模型 | [groups](sections/groups.tex)、[geometry](sections/geometry.tex)、[periods](sections/periods.tex) | 群・Hodge重さ、small cone、Weierstrass模型の回復、H2/H6の局所周期比較 |
| 周期stackと部分stack | [modular_stacks](sections/modular_stacks.tex)、[modular_strata](sections/modular_strata.tex) | 代数化、dual Hodge frameによる相対coarse化、root/canonical再構成、E7正規化とE8のS3慣性、stacky Proj内部の閉埋め込み |
| 係数環の定義 | [invariants](sections/invariants.tex) | 導分、還元群による表示、局所slice、低重さの具体式 |
| 有理型環と双有理模型 | [meromorphic_models](sections/meromorphic_models.tex) | Looijengaの多項式環、12座標のweighted blowup、E13/E12との比較、Hilbert–Mumfordによる正確な被約基底曲線 |
| E8と基底曲線の局所比較 | [e8_birational](sections/e8_birational.tex) | q1開の幾何学的商、stack重み(2,3)、coarse重み(1,3)、C側の11重み、不定性、内在的filtration |
| 基底曲線の端点と二段階変更 | [curve_endpoint_models](sections/curve_endpoint_models.tex) | qのμ3商と61生成元、pの二段階座標、valuation filtrationによる射影的W2、scheme fiberの厚み |
| 全内部のグラフと射影的解消射 | [e8_global_modification](sections/e8_global_modification.tex) | 全E8のplinth被覆、内部graph、compactified二因子、正確な双方向の不定集合、W2→BB6、全graphのsmall Q-factorialization、W側の全被約fiber |
| cuspの因子と境界収縮 | [boundary_modifications](sections/boundary_modifications.tex) | Q-Cartier比27・57、BB6/7の非Q-factorial性、境界三次元多様体の正規化、一般cuspの曲面比較、hの非同型性 |
| E7境界のsmall収縮 | [e7_boundary_contraction](sections/e7_boundary_contraction.tex) | 非最小曲面の正規化、S7のweighted blowup、hの例外集合と全被約P¹ fiber、Kの全jでの正値と非Q-Gorenstein性、全反射的標準環の相対Projと一意性 |
| 全cusp fiber | [cusp_fibers](sections/cusp_fibers.tex) | 実際の被約境界逆像の正規化J14、全cusp fiberの既約性・WPS正規化、特殊jの多重度3・2とambient schemeとの区別 |
| cuspの局所商 | [cusp_local_models](sections/cusp_local_models.tex) | 閉軌道とLuna slice、有限慣性とtorus重み、非Q-Gorenstein性、Δ7のpositive phaseと長さ4・2、鏡比27・57と標準類13・28の関係 |
| 粗空間とBB境界 | [coarse_modular_varieties](sections/coarse_modular_varieties.tex) | 三次接触、指数2・非regular例、incidenceによるBB閉埋め込み、共通P¹境界、有理特異点、高い共通Veroneseでのrestriction全射 |
| 明示的な部分環 | [plucker_models](sections/plucker_models.tex) | scroll・Plücker環、二次関数体拡大、整閉包 |
| 境界と正規化 | [boundary_models](sections/boundary_models.tex)、[normalization](sections/normalization.tex)、[two_charts](sections/two_charts.tex) | 有限双有理模型、局所完全表示、導手、根基除算・colonの停止保証 |
| Hilbert級数と生成判定 | [hilbert_boundary](sections/hilbert_boundary.tex)、[generation](sections/generation.tex)、[quotients](sections/quotients.tex) | 境界極の加群、零錐、有限次数上界、偶数の全生成証明書 |
| 判別形式 | [borcherds](sections/borcherds.tex) | 入力と積、1:27の障害、係数判別式、determinant部分 |
| 標準加群と奇偶被覆 | [canonical](sections/canonical.tex)、[parity](sections/parity.tex)、[odd_bounds](sections/odd_bounds.tex)、[odd_products](sections/odd_products.tex)、[odd_quotients](sections/odd_quotients.tex) | BWB次数を保持した中間消滅、Hodge cohomology・Serre pairing、Buchsbaum性、Veronese、奇数の全生成、全奇数積 |
| 全核の有限表示 | [source_presentation](sections/source_presentation.tex) | 源係数の行列式、全核性の証明、全指標環の表示 |
| 小さい完全表示と加群 | [pure_octic](sections/pure_octic.tex)、[pure_octic_odd](sections/pure_octic_odd.tex)、[mixed_modules](sections/mixed_modules.tex) | 純八次全環32元342関係、混合一次・二次、三次の非CM障害 |

最小生成元の全生成性は、局所コホモロジーから得る有限停止上界と保存証明書の階数検算を合わせて示す。全関係の行列式表示はその全生成性と関係上界168を入力とする。本文の後方参照はこの依存を明示するもので、計算だけで外部定理や周期比較を検証したことにはしない。

## 編集時の規約

- `R=A(Γ)`、`A=R_even`、`M=R_odd`、`𝒜=R⊕M_det` を共通記法とする。局所的にAやMを別の保型形式環へ再定義しない。
- 源多項式環B、局所sliceのS・T、表示変数の多項式環Sは、それぞれの節で定義を明示する。
- 証明は一か所に保持し、序論は中心結果と証明への参照に限る。具体的な障害・未解決の計算は研究ノートと整合させる。
- 各分割ファイルの `% !TeX root = ../e14.tex` を維持する。文献は [references.bib](references.bib) を一つだけ使う。
- 行列式で全核を指定したことと、疎な最小関係表を全展開したことを区別する。重さ58以下のsyzygy計算を全次数へ拡張して表現しない。

## 組版

リポジトリ直下から `latexmk` または `latexmk papers/e14.tex` を実行する。`.latexmkrc` がLuaLaTeX、BibTeX、参照の再実行を制御する。TeX内の `input` と文献の相対パスは `papers/` を基準に解決する。

出力は `build/e14.pdf` と `build/e14.synctex.gz`。中間生成物を含めGitでは追跡しない。VS CodeのLaTeX Workshopも同じ設定を明示的に読み込む。主原稿にprogram magic commentを追加してレシピを迂回しない。

数学的点検、計算の実行、TeXの参照解決、PDFの表示確認、VS Code UIでの操作は別々に報告する。現在の検証状態は [研究ノート](../notes/research_notes.md) を参照する。
