# U⊕E6 偏極K3曲面の保型形式環

2026-11-26 / v1.0。研究草稿・計算資産。正本は [`main`](https://github.com/uedakazushi/e14/tree/main)。

**最初に [研究方針](00_research_plan.md) と [AGENTS.md](AGENTS.md) を読む。**
対象は `P=U⊕E6(-1)` 偏極K3曲面と、直交補格子 `Q=2U⊕E8(-1)⊕A2(-1)` の保型形式環。
目標は有限個の具体的生成元と全関係式の決定、および判別式の Borcherds 積表示である。
全保型形式環の有限表示はまだ完成していない。

原稿の著者表示は Kenji Hashimoto、Atsuhira Nagano、Kazushi Ueda。
現在の編集・保存は公表の承認を意味しない。

## 現在の結論

| 対象 | 結論と確実性 |
| --- | --- |
| 群と次数 | `O⁺(Q)=Õ⁺(Q)×{±1}`。stable/fullの粗周期商は同じで、full自明指標環はstable環の偶数部分。格子による証明を記載・点検済み。 |
| 指標 | GHSの可換化定理の仮定を確認し、stable群の指標は自明指標とdetの二つ、stable特殊直交群の非自明な指標は存在しない。 |
| Borcherds積 | `Θ_(E8⊕E6)/Δ` を入力とする重さ168の形式 `Φ168` を明示。領域上の零因子は `H2+27H6`。`H6` はnorm −6、divisibility 3の鏡に限る。 |
| 障害 | A2 thetaのSerre微分から `b=27a` を証明。二種類の鏡に零・極が支持される積は `Φ168` の冪に限られる。Bruinierの逆定理による有限位数指標の形式への拡張も記載。純 `H2`、純 `H6`、被約 `H2+H6` の正倍を零因子とする形式は存在しない。 |
| det部分 | `A(SÕ⁺(Q))` は `A(Õ⁺(Q))[T]/(T²−Φ168²)` の正規化、`deg T=168`。単純な一生成元拡大が既に正規とは主張しない。 |
| 係数環 `R` | Weierstrass係数の局所冪零導分による有限生成正規環。二つの局所多項式環の交差表示、全次数のHilbert級数の定数項公式、低次の具体的元を記載。 |
| 有限範囲の計算 | 有理数上の核・積の計算を重さ32まで実行。非分解生成元はこの範囲だけで163個。重さ28に最初の関係。全次数の生成性は未証明。 |
| 保型形式の具体例 | 周期比較とは独立に、重さ8、10、13の非零正則Gritsenko liftを構成。係数式との一致は未証明。 |
| 係数判別式 | `disc16(4k8³+27k12²)/Res5,8(k8,k12)³` は重さ336。chart変換で `Δt=z^54 Δs`。`Φ168²` との同定には周期・Hodge比較が残る。 |

ここで `H2` はnorm −2の鏡であり、同じ鏡を一度だけ数える。
既知の非多項式性はWangの分類の帰結である。上の具体的導出・計算の新規性は未確認。
証明の所在、外部定理への依存、計算と証明の区別は主原稿と研究ノートに記す。

## 残る核心

`R=A(Õ⁺(Q))` の比較を完成する必要がある。
Alexeev–Engelの修正後の格子偏極理論では、Weyl chamberだけではなく適合するsmall coneを固定する。
本研究の `H6` 上には、旧来の擬ample条件からファイバー類のnef性を推論できない具体例がある。
まず `H6` の一般点で、係数 `c`、二本のE6の腕、周期の横断座標とHodge線束の符号を比較する。
その後、同時covariant環から有限生成系と関係イデアルを取り出し、全生成性の証明を与える。

## 現行資料

- [研究方針](00_research_plan.md)：目標、達成基準、優先順位、一般原則・保存許可。
- [研究ノート](notes/research_notes.md)：未解決の局所比較、壁の具体例、計算の意味、一次資料への案内。
- [主原稿](papers/e14.tex)：日本語LuaLaTeX。本文を `papers/sections/` に分割。
- [文献](papers/references.bib)：使用する一次資料に限定。
- [計算コード](scripts/)：正確な核計算、chart変換、根の射影、障害形式、small-cone壁の再現。

旧稿・汎用マクロ・出力付きnotebookの有効な内容は上記へ統合し、再生成可能な大量出力は追跡しない。
研究全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。

## 再生成

Python 3.10以降とSymPyを使用する。今回の実行環境はPython 3.12.14、SymPy 1.14.0。
必要なら `python -m pip install -r requirements.txt` で依存を入れ、repo直下から以下を実行する。
`compute_invariants.py` 内の変数 `f0,…,f5,g0,…,g7,c` は本文の `a0,…,a5,b0,…,b7,c` に対応する。

```bash
python scripts/verify_borcherds.py
python scripts/verify_small_cone.py
python scripts/verify_charts.py
python scripts/verify_hilbert.py
python scripts/compute_invariants.py --max-weight 32
```

最初の二つとHilbert検算は標準ライブラリのみ。chart検算と核計算はSymPyが必要。
核計算は各次数の導分行列、既得生成元の全積、関係空間を有理数上で計算する。
任意の出力先は `--summary /tmp/e14-summary.md`、全係数を含むJSONは `--output /tmp/e14-invariants.json` で指定できる。
通常は生成コードだけを保存する。有限範囲の成功から全次数の完全性は従わない。

組版には LuaLaTeX、LuaTeX-ja（`ltjsarticle`）と日本語フォント（原ノ味）、latexmk、BibTeX、標準AMSパッケージが必要。

```bash
latexmk
```

主原稿を `papers/` から処理し、PDF・SyncTeXを `build/` に出す。
VS CodeのLaTeX Workshopも同じ `.latexmkrc` を読む。PDFと中間物はGitで追跡しない。
GitHub認証を伴う保存は接続済みコネクタからも行える。CLIの認証成功とは別に確認する。

## 検証状態

2026-11-26に、重さ32までの有理数線形代数、chartの全13係数と逆変換、
判別式の変換次数、E8根の射影・Borcherds入力・障害係数、small-cone反例を再実行した。
証明の重点点検は鏡の軌道、指標の可換化定理とBorcherds逆定理の仮定、det環の正規化、幾何模型の基本性質に対して行った。
LuaLaTeX・latexmk・BibTeXで20頁のPDFとSyncTeXを生成し、全頁の表示と参照・引用の解決を確認した。
形式証明器およびVS Code UIからの操作は未実施。TeX環境と残る非致命的な診断は研究ノートに記す。
