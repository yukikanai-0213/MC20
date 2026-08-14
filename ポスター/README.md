# MC20 ポスター

第20回 Motor Control 研究会（MC20）のポスター一式。**このフォルダで完結**させる。

## ファイル

| ファイル | 役割 |
|---|---|
| [設計図.md](設計図.md) | **判断と根拠。**学会要項、版面寸法、ブロックごとに何をなぜ載せるか、n=5 の扱い、図の採否理由、想定質疑、改訂履歴 |
| [設計図neo.md](設計図neo.md) | **併走案の判断と根拠。**#BetterPoster などポスターデザインの一般論を調べ、何を採用し何を採用しないかを整理 |
| [poster_neo.html](poster_neo.html) | 併走案の現物（3段組＋テイクアウェイ1文） |
| [poster.html](poster.html) | **成果物。文言はここが唯一の正。**A0縦の実寸。ブラウザで開き、印刷でそのままA0のPDFになる |
| [画像生成プロンプト.md](画像生成プロンプト.md) | 版面ラフを画像生成AIで出すためのプロンプト集（初期検討用） |
| `素材/` | 写真・ロゴなど貼り込み素材の置き場 |
| `出力/` | 生成したPDF。**`poster_v1.pdf`, `v2`… と積み重ねる（上書きしない）。**gitに載せるのは**最新1本だけ**（→ 下記） |

## 作業のしかた

**設計図 → poster.html** の順に反映する。
HTMLを直接いじると設計の意図が記録に残らないので、
**方針を変えるときは必ず設計図を先に直す。**

役割分担は「設計図＝なぜ」「poster.html＝現物」。
**同じ文言を2か所で持たない。**以前あった「下書き.md」は poster.html と原稿が重複し、
実際にずれた（削除済みの仕様表と図が残っていた）ため設計図に統合した。

## 解析図の参照

poster.html は解析結果のPNGを**相対パスで直接参照**している。

```
../解析/results/sensor_device/figures/sensor_bidirectional_representative.png
../解析/results/waveform/figures/group_bidirectional_normalized_metrics.png
../解析/results/questionnaire/figures/questionnaire_metrics.png
```

`解析/analyze_mc20_waveforms.py` を再実行して図を更新すれば、ポスター側は自動で追従する。
図の生成は幅3600px（A0で1段39.5cmに貼って約231dpi）。

## PDFを出す

ブラウザで poster.html を開き、ツールバーの「A0でPDF出力」を押す。
用紙サイズ 841×1189mm。背景色はCSSで強制しているので設定は不要。

コマンドで出す場合（Chrome ヘッドレス）。**出力先の番号は毎回1つ増やす**:

```bash
cd "C:/Users/yukan/Documents/GitHub/MC20/ポスター" && "/c/Program Files/Google/Chrome/Application/chrome.exe" --headless=new --disable-gpu --no-sandbox --no-pdf-header-footer --allow-file-access-from-files --virtual-time-budget=8000 --print-to-pdf="出力/poster_v2.pdf" --user-data-dir="$TEMP/mc20chrome" "file:///C:/Users/yukan/Documents/GitHub/MC20/ポスター/poster.html"
```

## PDFをgitに載せる（最新1本だけ）

`出力/` のPDFは1本1.3〜1.5MBある。全部載せると履歴が際限なく膨らむので、
**リポジトリに置くのは「今の最新版」1本だけ**にする。追跡対象は `.gitignore` の `!` 行が持つ。

```
/ポスター/出力/*
!/ポスター/出力/poster_neo_v5.pdf
```

新しい版に切り替えるときは2手。**`.gitignore` を書き換えるだけでは旧版は外れない**
（追跡済みファイルに .gitignore は効かない）。

```bash
git rm --cached ポスター/出力/poster_neo_v5.pdf
```

そのうえで `.gitignore` の `!` 行を新しい版に書き換えて `git add` する。
ローカルの旧版PDFは消えないので、前の版との見比べは今までどおりできる。

> **注意**: 一度コミットしたPDFは、あとで追跡から外しても**履歴には残り続ける**。
> 軽くなるのは作業ツリーであってリポジトリの総量ではない。
> だから**節目の版だけコミットする**（毎回出すPDFを全部載せない）のが実際の効き目になる。

## 未確定（発表前に埋める）

1. **アンケートの尺度名と範囲**（Borg CR10 か VAS か）— 図8の縦軸が「評定値（点）」のまま。
   「Normal 4 → Low 6 → High 4 点」が何点満点か書けない。**最優先**
2. 共著者9名のローマ字表記（漢字からの推測は禁物。HTMLでは `○○` のまま）
3. 4大学の公式英語名称
4. 「なぜ口腔内圧なのか」の論拠（②に1行）
5. 写真4点 — T字マウスピース／トラップ＋フィルタ／センサボックス／実験の様子
6. リークポートのタップ加工・ニップル径校正の完了状況
   （未確定なら**具体的なリーク径を書かない**。構造の主張は径が未確定でも成立する）
