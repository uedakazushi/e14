# U⊕E6 偏極K3曲面の保型形式環

Kenji Hashimoto、Atsuhira Nagano、Kazushi Uedaの共同原稿を扱う研究リポジトリ。

2026-11-27 / v1.10。研究草稿・計算資産。正本は [`main`](https://github.com/uedakazushi/e14/tree/main)。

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
| det部分 | `M_*(Γ,det)=Φ168·N`、`N=T∩z^-27 S`。全Hilbert級数と有限生成性を得る。`A(Γ₀)=R⊕Φ168N` は二次拡大の正規化であり、det部分には最低660個のR加群生成元が必要。二次元の退化面から405元を明示。さらに評価核から重さ213・214・215の非分解det形式を各7元、重さ216を6元、短い式で指定。重さ249の既知の非分解元も保持する。 |
| 周期比較と係数環 `R` | 適合small cone、相対Weierstrass回復、H2/H6でのHodge同次函数の比較とHartogs延長により `R≅A(Γ)` を証明。Rは有限生成正規環で、二つの局所多項式環の交差とreductive不変式による表示を持つ。 |
| 全Hilbert級数・深さ | 三つの外側留数から全次数の有理式を決定。Krull次元13、`H²_(R_+)(R)=C(-3)`、頂点での深さは正確に2。偶数部分AはCohen–Macaulayだが非Gorensteinで、a不変量は−156、typeは少なくとも321。 |
| 標準加群・因子類群 | `ω_R=N(-156)`、`ω_A=N_even(-156)` を加群として証明。`Cl(R)=Cl(A)=Z`、標準類は生成元の−27倍・−26倍。両環は頂点で非Q-Gorenstein。 |
| 全指標環の標準加群 | `𝒜=A(Γ₀)` は `ω_𝒜≅𝒜(12)` を満たすquasi-Gorenstein環で、頂点の深さは2。Cohen–MacaulayでもGorensteinでもない。 |
| 独立な体積比較 | Hirzebruch–Mumford体積は `691/10329880264704000`。保型形式の次元漸近と係数環の主要項が一致する。主要項の一致だけでは環の同定を結論しない。 |
| 有限生成の有効上界 | 五次・八次共変式とGordanの定理から、重さ27750以下の明示有限生成族を指定し、全生成性を証明。Dubéの定理による全関係の停止上界も与えた。この族は巨大で冗長であり、最小生成系の展開・全関係式は未決定。 |
| 偶数部分の有限表示の範囲 | 零錐を切る23不変式を完全指定し、8式の正則性を零錐外の階数層とReynolds降下から証明し、九元目・十元目を重さ30・36で構成し、固定した前段の後ではそれぞれ最小と証明。十元列を含む代替23式も同じ零錐を切る。商の三次元成分を二次超曲面として完全表示し、固定十元列の後の十一元目の最小重さは正確に48。固定した三項式F48=J22 J26+J24²+K_(4,3)²を構成し、全六層で正則性を証明した。最小分解の双対性によりAの生成重さ136・全関係重さ272で足りる。全範囲の列挙は未実行。 |
| 有限範囲の計算 | 重さ58までのRの非分解元は232個。重さ56までの最小関係は10135個、全関係空間の基底は合計31389本。first syzygyは43〜56で全核7184次元、最小生成元7005個。二次syzygyは57以下で零、58で一次元。源係数とT-chartのQQ計算を照合。 |
| 固定十元列からのパラメータ系 | 八つの重み付き直線とf=0成分から、追加三重さの和≥1026、全十三元の和≥1204を証明。Artinian商の最高重さは≥1048。この固定十元を保持したHSOP上の全自由基底をそのまま使う方法では、生成上界136を改善できない。最小代数生成重さの下界とは区別する。 |
| 明示生成元と偶数加群 | Rの重さ51、Aの重さ52・54の新元を短いtransvectantで明示。Rの重さ52〜58には新元なし。Aの重さ58までの非分解元は153個、元の23式上の加群非分解商は210次元。q56=0に続いてq58=5となるが、A58の新元はない。これらは全生成元数の下界である。 |
| 小行列式部分環 | 八元部分環を10小行列式で完全表示。十元のPlücker部分環は5関係・次元7、十五元への拡張は15関係・次元9でGr(2,6)のアフィン錐となる。十五元のうち十四元は全Rの最小生成系に選べるがp45は分解可能。Koszul末端から重さ58の最初の二次syzygyを五項で明示した。 |
| det部分の停止範囲 | 全NのR加群生成族を因子数739以下・重さ27550以下で具体的に指定。全指標環の生成上界も27750。N_evenのA加群表示は生成136・関係272、det-evenは304・440、偶数全指標環の代数表示は304・608で足りる。全表示の展開は未実行。 |
| 保型形式の具体例 | 重さ8、10、13の係数式は、同じ重さの非零正則Gritsenko liftと非零定数倍で一致する。比例定数は未計算。低重さ9元の式と重さ28の関係を明示。 |
| 係数判別式 | `Δt=disc16(4k8³+27k12²)/Res5,8(k8,k12)³=CΦ168²`。重さ336、零因子 `2H2+54H6`。chart変換は `Δt=z^54Δs`。定数Cは非零で、絶対規格化は未決定。 |

ここで `H2` はnorm −2の鏡であり、同じ鏡を一度だけ数える。
既知の非多項式性はWangの分類の帰結である。上の具体的導出・計算の新規性は未確認。
証明の所在、外部定理への依存、計算と証明の区別は主原稿と研究ノートに記す。

## 残る核心

残る主問題は、明示有限族を実用的な全生成系へ縮小・展開し、全関係イデアルを決定することである。
重さ27750の上界は理論的な停止を保証するが、その範囲の単純な総当たりは実用的でない。
周期比較が完成したため、係数環の厳密計算は保型形式環の計算として使える。
全環はCohen–Macaulayでないので、全環に自由加群分解を仮定せず、
Cohen–Macaulayな偶数部分と奇数部分の有限加群を分けて計算する。
偶数部分では23個の零錐方程式を使い、生成136・関係272という証明付きの範囲内で探索する。
重さ58までの232元を確定し、重さ41〜46・51の追加元を八次核とtransvectantで指定した。
次は重さ59・60の核・積・最小関係を計算し、二つの小行列式部分環と23式上の有限加群を使って全表示を整理する。
first syzygyは非分解商で最小性を判定する。固定した前段の後の九元目・十元目の最小重さは30・36であり、その追加だけでは停止上界は改善しない。十一元目の最小重さ48を証明し、三項の固定式F48=J22 J26+J24²+K_(4,3)²で構成した。固定十元列を含むパラメータ系の自由基底をそのまま代数生成族に使う方法には、主原稿の重さ和の障害がある。有限加群と関係の整理を優先する。
候補生成元が実際に張る部分環のHilbert級数を、決定済みの全有理式と比較する。
det部分の有限加群表示と、lift・判別式の比例定数の決定も残る。

## 現行資料

- [研究方針](00_research_plan.md)：目標、達成基準、優先順位、一般原則・保存許可。
- [研究ノート](notes/research_notes.md)：壁の具体例、有限表示の計算方針、標準加群・深さの依存、一次資料と検証範囲。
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
python scripts/verify_hilbert_rational.py
python scripts/verify_volume.py
python scripts/verify_h6_local.py
python scripts/compute_invariants.py --max-weight 40 --output /tmp/e14-invariants.json
python scripts/verify_boundary_fiber.py
python scripts/verify_bounded_presentation.py --invariants /tmp/e14-invariants.json
python scripts/verify_canonical.py
python scripts/verify_nullcone.py
python scripts/verify_scroll.py
python scripts/verify_plucker.py --invariants /tmp/e14-invariants.json
python scripts/compute_even_module.py --invariants /tmp/e14-invariants.json --max-weight 58 --extend-even-kernels --extend-odd-kernels --algebra-indecomposables --generators-output /tmp/e14-generators.json --coordinate-output /tmp/e14-kernel-coordinates.json --output /tmp/e14-even-module.json
python scripts/compute_boundary_module.py --invariants /tmp/e14-generators.json --max-weight 48
python scripts/extend_presentation.py --invariants /tmp/e14-invariants.json --generator-extension /tmp/e14-even-module.json --max-weight 58 --first-syzygies --output /tmp/e14-presentation.json
```

最初の二つと `verify_hilbert.py` は標準ライブラリのみ。他の検算と核計算はSymPyが必要。
核計算は各次数の導分行列、既得生成元の全積、関係空間を有理数上で計算する。
任意の出力先は `--summary /tmp/e14-summary.md`、全係数を含むJSONは `--output /tmp/e14-invariants.json` で指定できる。
通常は生成コードだけを保存する。境界加群の重さ48までの計算には、先に compute_even_module.py が出力する全生成元JSONを用いる。重さ40までの入力だけではR41以降の生成元が不足する。有限範囲の成功から全次数の完全性は従わない。
全次数の生成上界27750は、有限計算とは独立のGordan・零和長さの証明による。
`verify_bounded_presentation.py` はT-chart上で全積の階数、全関係の恒等式・全核性、最小関係の補空間性を検証する。
`compute_even_module.py` は入力のD不変性と次数を再検査し、本文の核の自由座標でHilbert次元との一致を確認する。
不足する偶数重さでは五次係数次数ごとにD核を補い、追加元の全係数、Aの代数非分解元と23式上の加群代表をJSONに出力する。
両拡張オプションでRの生成元を延長できる。重さ0〜56のRと全偶数重さのA・加群商を再開なしで通し計算し、全232生成元の係数と全行の一致を確認した。関係とfirst syzygyは extend_presentation.py で別に計算し、後者は全核と正次数倍を除いた最小基底を区別して出力する。
関係・一次syzygyの大きなJSONを入力し直すとメモリ使用量が増えるため、重さ56までの再現には上記の重さ40の入力からの通し計算を推奨する。大きな係数JSONは逐次書き出し、完成後に指定ファイルへ置き換える。10 GB程度の環境では、大きな核計算を並行実行するとメモリが不足する場合がある。

再開には全生成元JSONを `--invariants`、同じ基底の加群JSONを `--resume-module` に渡す。全生成元の名前・重さ・正規化した係数表のdigestが一致しなければ拒否する。digestのない旧出力は再開に使わず再計算する。

組版には LuaLaTeX、LuaTeX-ja（`ltjsarticle`）と日本語フォント（原ノ味）、latexmk、BibTeX、標準AMSパッケージが必要。

```bash
latexmk
```

主原稿を `papers/` から処理し、PDF・SyncTeXを `build/` に出す。
VS CodeのLaTeX Workshopも同じ `.latexmkrc` を読む。PDFと中間物はGitで追跡しない。
GitHub認証を伴う保存は接続済みコネクタからも行える。CLIの認証成功とは別に確認する。

## 検証状態

2026-11-27にRの核・積とA・加群商を重さ58まで、関係と一次syzygyを56まで確認した。二次syzygyは57以下で消失し、58で初めて一次元現れる。別に列挙した源単項式の逆順QQ核と独立な座標系による計算で照合した。
chartの全13係数と逆変換、判別式の変換次数、E8根の射影・Borcherds入力・障害係数、small-cone反例については、既存の検証済み計算と再現コードを保持する。
証明の重点点検は鏡の軌道、指標の可換化定理とBorcherds逆定理の仮定、det環の正規化、幾何模型の基本性質に対して行った。
全Hilbert有理式と境界加群の留数・有理式恒等式、独立文字計算との一致、体積の局所型・Bernoulli数、H6局所Jacobian代数とE7/E6根データを厳密検算した。
二次元の退化面の像・405個の単項式liftを記号計算し、Nの重さ48までの非分解商を有理数上で計算した。重さ28以降は第二次数27のD核を直接構成し、全基底のDによる消滅・両次数・Hilbert次元と、積の所属を再検証した。別の単項式列挙・逆列順の核・全R_wによる積で47までの商と全代表を独立に照合し、48の独立消去を継続している。重さ45〜48の評価核を与える二十七の短式は、QQの基底変換、源係数へのlift、正確な極次数を別に確認した。
周期比較の相対構成・標識・Hodge符号・余次元二集合を論理点検した。
標準加群・類群・深さ・det被覆の双対性と、有効生成上界の証明は独立担当でも点検した。
Luna、Stacks、CayleyのTable87、OliveのTheorem5.7とTable10を一次資料で確認し、重みの有限検算を実行した。
零錐を切る元の23式と代替23式、十元正則列と九元目・十元目の最小重さ30・36の証明、最小分解による136/272の上界を独立に点検した。層ごとの式・核・積・Gröbner基底、商の成分を検出する制限式とJacobianを有理数上で再検算した。新しい三次元成分の全像・唯一の関係、十一元目の最小重さ48と、三項の固定式の全成分上での非消滅を論理点検した。第三層の原始性・特殊化とmod11のBézout恒等式、第五層の素イデアルによる次元論も独立に確認した。四つの原像の制限定数、第三層の因子を除く係数、第五層の共通零点の次元評価も独立に検算した。
重さ0〜56の核・積と全偶数重さのA・加群商を再開なしで通し計算し、全232生成元の係数・各商の全行の一致を確認した。57・58は同じ生成元表に結び付けて再開し、別列挙・独立実装D・逆順QQ核で全10ブロックを照合した。q58=5の全T係数による独立検算と五代表のA内での分解も確認した。重さ51・52・54の明示transvectantもQQで確認した。関係は40以下の入力を全て再検証した上で41〜56を再計算した。55・56の下位関係の階数は3847・5098、最小関係は877・924である。first syzygyは56まで標準順・逆順のQQ計算で確認し、55・56の全核は1605・2305、下位倍は47・98、最小数は1558・2207となる。修正した逐次JSON出力を含む通し実行が正常終了し、旧54以下の生成元・全関係・最小関係・全一次syzygy・最小代表の全係数と順序が一致した。二次syzygyは54以下では自由加群内の直和で、55・56では47列・98列の独立なQQ階数計算で消失を確認した。核の自由座標補題を本文に証明し、実装の小範囲同値性と実入力の全基底一致も別に点検した。十元のPlücker部分環、5関係の全Rでの最小性も厳密検算した。
外部解析・不変式理論の定理を計算や形式証明器で証明したとは扱わない。
現行稿v0.12の統合後の最終組版・参照照合・全頁画像確認は未実行。PDFとSyncTeXの出力先はbuild/である。
形式証明器およびVS Code UIからの操作は未実施。TeX環境と残る非致命的な診断は研究ノートに記す。
