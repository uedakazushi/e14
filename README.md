# E6・E7偏極K3曲面の保型形式環とコンパクト化

2026-11-30 / v1.55。正本は [`main`](https://github.com/uedakazushi/e14/tree/main)。

**再開時は [研究方針](00_research_plan.md) と [AGENTS.md](AGENTS.md) を最初に読む。** 現在は、以下の三稿を公表に向けて推敲している。各稿の著者欄・PDF著者メタデータと本シリーズの草稿引用の著者欄は空白である。人間による最終確認と公表判断は未了で、リポジトリのprivate設定を維持する。

**当面は、既存成果を確実に公表できる形にすることへ研究資源の過半を配分する。** 中心証明の監査・一次文献との照合・原稿整備・必要な再現確認を優先し、通常は作業のおよそ三分の二を充てる。Cの公表準備と、依存先であるAの周期比較・B前半のBB閉埋め込みを先行する。追加研究は継続するが、その未解決を既存結果の推敲の一律の前提にしない。具体的な順序と完了条件は研究方針第1・3節に置く。

## 三つの公表稿

| 稿・現行版 | 中心となる問題 | 原稿 |
| --- | --- | --- |
| A / v0.44 | E6の保型形式環の次数付き欠損、最小生成と全有限表示、Borcherds判別式 | [papers/e14.tex](papers/e14.tex) |
| B / v0.54 | Looijenga模型の具体的な全域同定、canonical modifications、境界とmodular stacks | [papers/e14-compactifications.tex](papers/e14-compactifications.tex) |
| C / v0.7 | E7の保型形式環・半不変加群、欠損の完全CM分類、標準解消とE8への制限 | [papers/e14-e7.tex](papers/e14-e7.tex) |

E7の加群論とアフィン錐の解消は一つの論理的な主題をなすため、Cに証明をまとめる。BにはHodge粗商と既存の境界模型を比較する応用を置く。長い証明は複製せず、Aの有効な数学的補論も保持する。各稿は独立に組版できる。

**証明の依存順序：** Aの周期・係数比較 → B前半のBB閉埋め込みと十分高いVeroneseの制限 → Cの全重さ制限・環と解消 → B後半のHodge粗商への応用。Bのsemitoric・arrangement同定と境界の主定理は、この最後の応用を使わない。Cの69最小生成にはAの偶数環153元による全生成を用い、奇数部分全体の生成定理は必要ない。全関係上界166にはAの八元正則列、元23式上の214加群生成族と有限表示も用いる。論文間の相互紹介と定理の証明依存を区別する。

著者が先に通読する箇所は、Aの命題4.17・定理4.23（鏡の横断周期と標識の貼合せ）、Bの定理6.6・補題16.2・命題16.3（閉埋め込みと両種のカスプへの延長）、Cの命題6.10・系7.16（次数付き双対性と全整数の深さ）である。Cの定量結果を読む際はAの命題9.9・定理9.10も参照する。各稿の文献表では同シリーズの引用を一律に [A26]・[B26]・[C26] と表示する。有限計算の入力、再検算の範囲、組版結果は[研究ノート第5節](notes/research_notes.md#現行稿の編集検証状態)にまとめた。

## 主要到達点

以下は**現行原稿に証明がある結果**の概要である。全稿の再監査・形式証明・新規性認定を意味しない。仮定、証明の所在、計算による確認範囲は [研究ノート](notes/research_notes.md) にまとめる。

| 主題 | 結論と留意点 | 証明の所在 |
| --- | --- | --- |
| E6の環と欠損 | 自明指標環Rは232最小生成・最大重さ51。全関係は重さ168以下の有限行列式で指定する。中間局所コホモロジーはH²=C(−3)のみ。Buchsbaum不変量66、非CMなVeroneseはr=1,3。detを含む全環では不変量67、非CMはr=1,3,9、Gorensteinはr=2,4,6,12。 | Aの序論・標準加群・局所コホモロジー・有限表示 |
| 判別式 | Φ168の零因子はH2+27H6、係数判別式は非零定数倍でΦ168²。H6は原始ノルム−6・divisibility3の鏡である。反射形式の存在は既知の入力と区別する。 | AのBorcherds節 |
| Looijenga模型 | 全semitoric模型をBB6の正の鏡因子環の相対Proj・canonical modificationと同定。E7の誘導配置によるsemitoric模型も鏡閉包Δ7・BB7のcanonical modificationと同定し、BB8はBB6⁺へ閉埋め込みとなる。正規化arrangement模型は二段階変更W2で、標準graph射はsmall収縮h。W2全域のcanonical性は未確認。 | Bのboundary_chambers・looijenga_comparison |
| 境界とstack | orbifold、Hodge相対coarse、粗空間を区別し、E7/E8の慣性・Cartier flag・BB閉包を記述。全被約cusp fiberは正規。特殊cuspのambientなscheme構造や全境界stackは未完成。 | Bのmodular_strata・coarse_modular_varieties・cusp各節 |
| Quartic HKLの最後のchamber | Z7,Z8,Z9の被約閉包の正規化をBB6⁺,Δ7,BB8と同定。正規化後のHodge収縮のStein因子はBB6,BB7,BB8。配置のproper restrictionとfull normalizerを明示し、含有鏡を除く境界延長を証明する。閉包自体の正規性・scheme構造と途中のstrict transformは残る。 | Bのhkl_last_chamber |
| E7・E8の環 | R6→R7は全重さで全射、R7は12次元正規CM・69最小生成。全関係上界166、最小関係735本のQQ認証は重さ54まで。E8制限余核はC(−4)のみ、像は22最小生成・121最小二項関係で全表示。 | Cの制限環・E8制限・有限表示 |
| E7の加群と全指標環 | C_hはh≥0で2h+1最小生成・116h最小関係。det加群は57元・3248関係、全指標環は126元・Gorensteinで、最高最小関係重さ510。1653積の全係数展開は未実施。 | Cの半不変加群・全指標環 |
| E7のCM範囲と標準解消 | C_hがMCMとなるのは0≤h≤28。h≥29ではdepth11、h=−4,−3,−2ではdepth4、それ以外の負hではdepth2。MCM十分性はVan den Berghの既知判定でも回収でき、全整数のdepthと欠損は別に決定する。相対標準Projは二つのA¹²で覆われる滑らかなsmall解消で、頂点fiberは二重直線。 | CのCM分類・標準解消・biduality |
| 全欠損と例外集合 | E_h=Ext¹(C_h,ω)を116基本式から有限行列で指定。E29=C(−72)、`E30=C[u,v](−62)`。h≥30で二次元CMとなるのはh=30,31,32だけで、全h≥33はdepth0。全H⁰を導分の有限余核として同定し、H¹は零、H⁰を除いた商はCM。h≥30のCM商のannihilatorはR7∩(a5,b7)^(h−29)B7、境界idealの正確な消滅指数はh−29。h≥33の完全列は頂点で局所化しても非分裂で、CM商も2h−57最小生成。有限長部分の最初のHodge重さも決定した。被約例外集合の正規化はP¹×A²。有限長部分を含む全annihilatorと各点の局所同型型は残る。 | Cの欠損・例外集合 |

**先行研究との差分。** 非多項式性・一般的な非CM現象・反射形式・Looijengaの一般構成・quartic HKLの解決自体は既知である。CではVan den Berghのstrongly critical条件を明示的な有理係数で照合し、十分CM範囲の既知性を明記した。一方、1999年の局所コホモロジー公式の仮定は本表現では成立しないことを、二つの一径数部分群で示した。Bの価値は、具体的な境界の局所環・相対ampleness・標準類を用いた模型の同定にある。個別の具体的成果について網羅的な新規性確認は未完である。

## 現行資料と再現

| 資料 | 役割 |
| --- | --- |
| [00_research_plan.md](00_research_plan.md) | 目標・達成基準・優先順位・具体的な次の着手・一般原則と保存許可 |
| [papers/README.md](papers/README.md) | 三稿の読む順序・依存・引用・組版方法 |
| [notes/research_notes.md](notes/research_notes.md) | 主張の依存、文献比較、計算戦略、有用な障害、実際の検証範囲 |
| [notes/boundary_intermediate_rings.md](notes/boundary_intermediate_rings.md) | 中間境界環・導手・Buchsbaum性と正規性の障害 |
| [scripts/README.md](scripts/README.md) | 用途別の計算・証明書の復元と検算 |
| [certificates/manifest.json](certificates/manifest.json) | 不可欠な18圧縮入力とhash・依存 |
| [papers/references.bib](papers/references.bib) | 一次資料の書誌と参照版 |

LuaTeX-jaを含むTeX Live / MacTeXとlatexmkを用い、repo直下で `latexmk` を実行すると三稿を組版する。個別には次のコマンドを使う。

```sh
latexmk papers/e14.tex
latexmk papers/e14-compactifications.tex
latexmk papers/e14-e7.tex
```

PDFと同名のSyncTeXは `build/` に出力される。VS Codeではrepo全体を開き、LaTeX Workshopの既定レシピを用いる。PDF・組版中間物・再生成可能な大量出力はGitで追跡しない。

```sh
python scripts/restore_certificates.py --output-dir build/certified
```

入力hash、有限計算、全次数の数学的証明、組版は別の確認である。実際の実行・組版・画像確認の範囲は [研究ノート第5節](notes/research_notes.md#5-計算組版の確認範囲) を正本とする。形式証明器は使用していない。

## 優先する次の作業

1. 公表判断に向けて、Aの周期・係数比較と全生成の有限帰着、Bの両種cuspにおける延長と相対ampleness、Cの全重さ制限と標準解消からの双対性を、各稿の定理・証明と照合する。
2. 序論と各定理の仮定・記号・引用を揃え、人間が確認すべき箇所を明確にする。AI statementの未確認表示を維持する。
3. CではCM商のannihilatorと非分裂性を入力に、有限長部分を含む全annihilatorと非零拡大類、特殊境界点での局所同型型を調べる。Bでは最後のchamberの閉包正規化を入力に、途中の壁のstrict transformと明示部分族・共通模型を比較する。正規化前の閉包と特殊cuspのscheme構造も課題である。未計算の巨大な関係表の全展開を公表準備の一律の条件にしない。
