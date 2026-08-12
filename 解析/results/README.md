# MC20解析結果の案内

各解析を横断した結論を先に知りたい場合は、解析ルートの[MC20解析で結局何が分かったか](../MC20解析で結局何が分かったか.md)を最初に読む。

解析結果は種類ごとに分けている。最初に読む場合は、下表の「まず見るファイル」から確認する。

| フォルダ | 内容 | まず見るファイル |
|---|---|---|
| [`waveform/`](./waveform/) | 本試行の吸気・呼気波形、両相のピークと面積、呼吸周期、個人軌跡 | [`analysis_report.md`](./waveform/analysis_report.md) |
| [`statistics/`](./statistics/) | 記述統計、Friedman・Wilcoxon検定、効果量、感度分析、条件間変化量 | `statistical_tests.csv`, `group_summary.csv` |
| [`sensor_device/`](./sensor_device/) | 吸気・呼気の双方向検出、ノイズ、飽和、電圧範囲、センサ性能図 | [`sensor_device_report.md`](./sensor_device/sensor_device_report.md) |
| [`rest/`](./rest/) | 鼻をつまんだ安静時呼吸60秒の参考解析 | `rest_metrics.csv`, `figures/rest_qc.svg` |
| [`questionnaire/`](./questionnaire/) | 呼吸努力感・運動主体感と、客観波形指標との関係 | [`questionnaire_analysis_report.md`](./questionnaire/questionnaire_analysis_report.md) |
| [`qc/`](./qc/) | 各ファイル・フェーズの採否、欠損、サンプリング、参加者別確認波形 | `qc_summary.csv`, `figures/main_qc_subXX.svg` |

## 発表資料を作るときの順番

1. `waveform/analysis_report.md` で呼吸反応の全体像を確認する。
2. `sensor_device/sensor_device_report.md` で、デバイスとして何を示せるか確認する。
3. `questionnaire/questionnaire_analysis_report.md` で主観結果を確認する。
4. 正確なp値や効果量が必要な場合だけ `statistics/` のCSVを見る。
5. データ品質を質問された場合は `qc/` を確認する。

CSVと図は解析スクリプトから再生成される。波形・センサ・安静時・QC・統計は `../analyze_mc20_waveforms.py`、アンケートは `../analyze_questionnaires.py` が生成する。図の正本は、拡大しても劣化せず文字を編集できるSVGである。同じ描画定義から高解像度PNGも自動生成し、PowerPoint等へそのまま貼り付けられるようにする。

図のフォント、文字サイズ、色、マーカー、軸、パネル表記は `../figure_style.py` で共通管理している。

今後、新しい図を追加・修正するときは、リポジトリの [`mc20-figure-style` スキル](../../skills/mc20-figure-style/SKILL.md)に従う。吸気と呼気の別図を先に作り、SVGとPNGを同じ描画定義から生成し、目視確認まで行う。
