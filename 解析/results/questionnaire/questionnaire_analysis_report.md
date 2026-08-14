# MC20 アンケート解析レポート

## データ

- 対象: 5名（sub01, sub02, sub03, sub04, sub05）
- 条件: Normal、Low、High
- 回答数: 15件。欠損・重複なし
- 指標: 呼吸努力感（Borg CR10、0–10）、運動主体感（7件法、1–7）
- 全回答が各尺度の理論範囲内の整数であることを読み込み時に確認した。尺度が異なるため図の縦軸は指標ごとに理論範囲へ固定し、整数目盛のみを打った。統計は順序尺度として扱う。

## 記述統計

値は中央値［最小–最大］。

| 指標 | Normal | Low | High |
|---|---:|---:|---:|
| 呼吸努力感 | 4 [0–6] | 6 [3–7] | 4 [0–4] |
| 運動主体感 | 5 [3–7] | 3 [2–7] | 5 [5–6] |

## 呼吸努力感

- Low−Normalの中央値は **3点**。Lowで上昇したのは **3/5名**、同値は2名だった。
- Low−Highの中央値は **3点**。LowからHighで低下したのは **4/5名**、同値は1名だった。
- exact Friedman検定: Q=6.615, p=0.0370, Kendall W=0.662。
- exact Wilcoxon: Low−Normal p=0.2500, rank-biserial=1.000（差0を除くn=3）；Low−High p=0.1250, rank-biserial=1.000（差0を除くn=4）。

## 運動主体感

- Low−Normalの中央値は **-1点**。Lowで低下したのは **3/5名**、同値は2名だった。
- High−Lowの中央値は **2点**。Highで上昇したのは **4/5名**。sub05のみ逆方向だった。
- exact Friedman検定: Q=3.176, p=0.2531, Kendall W=0.318。
- exact Wilcoxon: Low−Normal p=0.2500, rank-biserial=-1.000（差0を除くn=3）；High−Low p=0.3125, rank-biserial=0.667（n=5）。

![アンケート指標の個人軌跡](figures/questionnaire_metrics.svg)

## 主観変化と客観指標・運動主体感の対応

| X | Y | Spearman ρ | exact p |
|---|---|---:|---:|
| 努力感 Low−Normal（点） | 吸気ピーク Low−Normal（V） | 0.866 | 0.2000 |
| 努力感 Low−Normal（点） | 吸気PTP Low−Normal（V·s） | 0.866 | 0.2000 |
| 努力感 Low−Normal（点） | 主体感 Low−Normal（点） | -0.913 | 0.2000 |
| 努力感 Low−High（点） | 主体感 High−Low（点） | 0.918 | 0.1000 |

相関はすべてn=5の探索値であり、同順位と1名の影響が大きい。因果的・確証的な結論には用いない。

![主観変化との対応](figures/questionnaire_relationships.svg)

## 解釈

Low条件では呼吸努力感が増え、High条件ではLowより減るという事前仮説の方向を個人内で概ね再現した。運動主体感もLowで低下しHighで回復する傾向を示したが、sub05はHighで低下した。

ただし、参加者数は5名で、条件順序はNormal→Low→Highに固定されている。したがって、ゲイン効果を時間・慣れ・順序効果から分離できない。MC20では有意差の有無を主結論にせず、個人軌跡、仮説方向の人数、変化量、効果量を中心に示す。

## 解析法

- Friedman検定: 参加者内の同順位を補正し、条件ラベルの全置換（6^5=7,776通り）で両側exact pを求めた。
- Wilcoxon符号付順位検定: 差0を除外し、符号の全置換で両側exact pを求めた。
- Spearman順位相関: 平均順位を用い、5!=120通りの全置換で両側exact pを求めた。
