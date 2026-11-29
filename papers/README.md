# 三つの公表稿と組版

2026-11-30 / v1.22

主原稿Aは [e14.tex](e14.tex)、独立稿Bは [e14-compactifications.tex](e14-compactifications.tex)、独立稿Cは [e14-e7.tex](e14-e7.tex)。日本語LuaLaTeXの公表準備稿で、現行版はA v0.44、B v0.54、C v0.7である。著者欄・PDF著者メタデータ・本シリーズの草稿引用は著者空白とする。既刊文献の著者は維持する。

## 各稿の役割と依存

| 原稿 | 中心結果 | 独立読解のための基礎 |
| --- | --- | --- |
| A：保型形式環とCohen–Macaulay欠損 | 全中間局所コホモロジー、Buchsbaum性、全Veronese分類、232最小生成と全核、係数判別式 | 群・small cone・Weierstrass模型・周期比較・係数半不変式環を証明する |
| B：Looijengaコンパクト化とmodular stacks | 全semitoric・arrangement模型、二段階変更とsmall収縮、境界と慣性 | [geometry_foundations](sections/geometry_foundations.tex)でAの定性的入力、Hodge規約、係数・chartを再述する |
| C：E7の保型形式環・半不変加群と標準解消 | E7/E8制限、全半不変加群の表示・CM分類・欠損、滑らかな相対標準解消 | [e7_foundations](sections/e7_foundations.tex)で格子と重さ、Aの係数比較、B前半のBB閉埋め込みと高Veronese制限を固定する |

証明の順序は **A → B前半のBB閉埋め込み → Cの環と解消 → B後半のHodge粗商の応用** である。Bのsemitoric・arrangement・境界の主定理は最後の応用を使わない。AはB/Cを証明入力として使わない。Cの69最小生成にはAの偶数153生成を用い、奇数全生成は必要ない。全関係上界166にはAの八元正則列、214加群生成族の有限認証と有限表示を追加使用する。

各稿は独立に組版できるが、数学的に互いの結果を一切使わないという意味ではない。共有するソースは組版の [common.tex](styles/common.tex) と [references.bib](references.bib) だけで、長い証明は一か所に保持する。定理の仮定・固定版番号を引用し、外部auxへの依存は作らない。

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
| E8局所模型・端点・大域的グラフ | [e8_birational](sections/e8_birational.tex)、[curve_endpoint_models](sections/curve_endpoint_models.tex)、[e8_global_modification](sections/e8_global_modification.tex) |
| 鏡のQ-Cartier比と境界 | [boundary_modifications](sections/boundary_modifications.tex) |
| small収縮と反射的標準環 | [e7_boundary_contraction](sections/e7_boundary_contraction.tex) |
| 全被約境界の正規性・全cusp fiber・tameな形式函数 | [cusp_fibers](sections/cusp_fibers.tex) |
| Luna局所商と特殊scheme fiber | [cusp_local_models](sections/cusp_local_models.tex) |
| 正負の反射的因子環・canonical modifications・実際のCox wall | [boundary_chambers](sections/boundary_chambers.tex) |
| Cの標準解消のHodge粗商とΔ7 | [e7_hodge_quotient](sections/e7_hodge_quotient.tex) |
| 全semitoric模型・E7誘導配置と入れ子閉包・収縮標的・負の鏡因子環 | [looijenga_comparison](sections/looijenga_comparison.tex) |
| Quartic HKLの完全接表現・有限群・明示部分族のRees模型 | [hkl_transverse_models](sections/hkl_transverse_models.tex) |
| Quartic HKLの最後のchamberの閉包正規化・Hodge収縮のStein因子 | [hkl_last_chamber](sections/hkl_last_chamber.tex) |

## Cの読む順序

| 役割 | 分割ソース・節ラベル |
| --- | --- |
| 中心定理・一次文献との差分・依存 | [introduction_e7](sections/introduction_e7.tex) |
| 格子・群・重さ・外部入力 | [e7_foundations](sections/e7_foundations.tex) |
| E6からの全重さ制限・69最小生成 | [e7_restriction](sections/e7_restriction.tex) の `e7ring:section` |
| E8制限・全半不変加群の生成と関係 | 同 `e7modules:section` |
| 判別式・determinant指標 | 同 `e7discriminant:section` |
| 標準加群・因子類群・MCM分類 | 同 `e7canonical:section` |
| 標準解消・全欠損・例外集合 | 同 `e7resolution:section` |
| 関係上界166・全指標環と最高関係重さ510 | 同 `e7presentation:section` |

CはE7の代数とアフィン錐を中心に構成する。Bには頂点fiberを除いたHodge粗商とΔ7の同定を置き、引用する二chartと標準ねじれを再述する。頂点の二重直線をBBのcusp fiberと同一視しない。

CM範囲0≤h≤28の十分性はVan den Bergh1991 Theorem1.3(1)からも得られることを、有理係数の証人付きで明記した。独立の主束・双対性による証明を維持し、範囲外のdepth、欠損と最小表示を具体的な寄与として説明する。VdB1994の純粋SL2の判定とは基礎環と指標を区別し、VdB1999 Condition(*)は本表現で不成立であることを具体的な1PSで示す。一般理論の既知性と個別構成の先行性の未確認を区別する。

欠損E_hの二次元CM範囲はh=30,31,32、h≥33ではdepth0である。全ての頂点有限長部分をČech複体から有限な導分余核として取り出し、その商がCMであることを分母の濾過から証明する。さらにbidualityで負のC_hのdepthも決定し、全整数のdepth表を与える。CM商のannihilatorを係数環のidealの冪との交わりとして決定し、境界idealの消滅指数が一般点でも鋭いことを証明する。h≥33の完全列は局所でも非分裂であり、CM商の最小生成元は欠損加群から受け継がれる。有限長部分の最初の重さも全範囲で決定した。これらの数学的証明、有限範囲のQQ/整数計算、未決定の全E_hのannihilator・非零拡大類を区別する。

全関係を指定する有限行列式、重さ54以下の735最小関係、116本の全最小加群関係、未展開の1653積は異なる計算範囲である。全次数の結論には本文の次数上界と全核性を用いる。

公表準備では、まず `e7_foundations` の定性的入力から全重さ制限を追い、次に標準解消・全整数の押出し・高次消滅・双対性・負のdepthを読む。高Veroneseからの整性と分数体への所属は独立に示す必要があり、後者には重さ8・10を使う。69最小生成には偶数153のうち24奇数積が消えることを、166には214加群生成族によるt0=66と表示変更を追加使用する。この定量的な入力を構造証明から分離する。Aの命題4.14・4.15・4.17では、局所周期の横断微分、反転の作用、鏡に沿う接方向を順に扱う。Bの定理6.6・系6.8からCの定理3.4へ進む際には、共通Veroneseから全次数の環を回復する際の分数体を確認する。一次資料と有限検算の範囲は研究ノート第5節に記載する。

## 編集・引用の規約

- 共通記法は `R=A(Γ)`、`A=R_even`、`M=R_odd`、`𝒜=R⊕M_det`。奇偶被覆・determinant被覆、coarse・stack、Hodge重さ・有効粗重さを区別する。
- 分割ファイルのrootは所属する主原稿を指す。Aは `% !TeX root = ../e14.tex`、Bは `../e14-compactifications.tex`、Cは `../e14-e7.tex`。
- A引用はv0.44、B引用はv0.54、C引用はv0.7に固定する。著者欄を空白とするシリーズ引用は、どの稿の文献表でもA・B・Cを同じ稿に対応させる。外部引用は番号を明記し、同じラベル名の別稿定理を内部refで読むことがないよう確認する。Cが引用するB前半の番号はC mainの四つのマクロでまとめて管理する。
- Aの既存446ラベルの番号は維持した。以後、定理番号を変更したときは全利用側を照合する。独立組版の成功だけでは外部番号の正しさを保証しない。
- 有効な証明は現在の論理的な位置に統合する。旧稿・日誌・重複証明を収録しない。主張の状態と実際の確認は [研究ノート](../notes/research_notes.md)、優先順位は [研究方針](../00_research_plan.md) を正本とする。

## 組版と確認

LuaTeX-jaを含むTeX Live / MacTeXとlatexmkを用い、repo直下で `latexmk` を実行する。`.latexmkrc` は `papers/*.tex` の三稿を対象とし、各主原稿のあるpapers/を基準にinputと文献を解決する。個別のコマンドは次の通り。

```sh
latexmk papers/e14.tex
latexmk papers/e14-compactifications.tex
latexmk papers/e14-e7.tex
```

出力は `build/e14.pdf`、`build/e14-compactifications.pdf`、`build/e14-e7.pdf` と各同名のSyncTeX。PDF・中間生成物はGitでは追跡しない。VS Codeではrepo全体を開き、LaTeX Workshopの既存レシピを用いる。root magic commentを維持し、program指定でレシピを迂回しない。

数学的な論理点検、有限計算、引用番号の照合、組版・PDF表示、VS Code UI、人間による最終確認を別々に報告する。実際の確認範囲は [研究ノート第5節](../notes/research_notes.md#5-計算組版の確認範囲) に記す。全稿の包括的な証明監査・形式証明・新規性認定は未完了である。
