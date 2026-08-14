#!/usr/bin/env python3
"""MC20アンケート結果の再現可能な解析。

入力:
  Questionnaires.csv
  results/statistics/change_scores.csv（主観―客観の探索的相関に使用）

出力:
  results/questionnaire/questionnaire_analysis_report.md
  results/questionnaire/figures/questionnaire_metrics.svg
  results/questionnaire/figures/questionnaire_relationships.svg

波形解析と同じく、描画と統計計算は標準ライブラリのみで実装する。
"""

from __future__ import annotations

import csv
import html
import itertools
import math
import statistics
from collections import Counter
from pathlib import Path

from figure_style import (
    AXIS_TITLE_SIZE,
    INK,
    LEGEND_SIZE,
    PANEL_TITLE_SIZE,
    SUBJECT_COLORS,
    SUBJECT_MARKERS,
    TICK_SIZE,
    TITLE_SIZE,
    format_tick,
    linear_ticks,
    marker_svg,
    render_individual_trajectories,
    svg_start,
    svg_to_png,
)

HERE = Path(__file__).resolve().parent
INPUT = HERE / "Questionnaires.csv"
OBJECTIVE = HERE / "results" / "statistics" / "change_scores.csv"
OUT = HERE / "results" / "questionnaire"
FIG = OUT / "figures"
CONDITIONS = ["Normal", "Low", "High"]
EXPECTED_COLUMNS = ["被験者", "条件", "呼吸努力感", "運動主体感"]
# 尺度の理論範囲。呼吸努力感はBorg CR10、運動主体感は7件法。
EFFORT_RANGE = (0, 10)
AGENCY_RANGE = (1, 7)


def average_ranks(values):
    order = sorted(range(len(values)), key=lambda i: values[i])
    ranks = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i + 1
        while j < len(order) and values[order[j]] == values[order[i]]:
            j += 1
        rank = ((i + 1) + j) / 2.0
        for k in range(i, j):
            ranks[order[k]] = rank
        i = j
    return ranks


def friedman_stat(matrix):
    """同順位補正済みFriedman QとKendall Wを返す。"""
    n = len(matrix)
    k = len(matrix[0])
    ranked = [average_ranks(row) for row in matrix]
    rank_sums = [sum(row[j] for row in ranked) for j in range(k)]
    raw_q = 12.0 / (n * k * (k + 1)) * sum(x * x for x in rank_sums) - 3 * n * (k + 1)
    tie_sum = 0
    for row in matrix:
        tie_sum += sum(count ** 3 - count for count in Counter(row).values() if count > 1)
    correction = 1.0 - tie_sum / (n * (k ** 3 - k))
    q = raw_q / correction if correction > 0 else math.nan
    return q, q / (n * (k - 1)), correction, ranked


def exact_friedman(matrix):
    """各参加者内の条件ラベルを全置換したexact p。"""
    observed, w, correction, ranked = friedman_stat(matrix)
    permutations = [list(itertools.permutations(row)) for row in ranked]
    n = len(matrix)
    k = len(matrix[0])
    extreme = 0
    total = 0
    for arrangement in itertools.product(*permutations):
        rank_sums = [sum(row[j] for row in arrangement) for j in range(k)]
        raw_q = 12.0 / (n * k * (k + 1)) * sum(x * x for x in rank_sums) - 3 * n * (k + 1)
        q = raw_q / correction
        if q >= observed - 1e-12:
            extreme += 1
        total += 1
    return observed, extreme / total, w, total


def exact_wilcoxon(a, b):
    """差0を除外した両側exact Wilcoxon符号付順位検定。"""
    all_diffs = [x - y for x, y in zip(a, b)]
    diffs = [d for d in all_diffs if d != 0]
    if not diffs:
        return math.nan, math.nan, math.nan, 0, 0, 0, len(all_diffs)
    ranks = average_ranks([abs(d) for d in diffs])
    rank_sum = sum(ranks)
    t_plus = sum(rank for rank, diff in zip(ranks, diffs) if diff > 0)
    t_minus = rank_sum - t_plus
    observed = min(t_plus, t_minus)
    extreme = 0
    for signs in itertools.product((-1, 1), repeat=len(diffs)):
        plus = sum(rank for rank, sign in zip(ranks, signs) if sign > 0)
        minus = rank_sum - plus
        if min(plus, minus) <= observed + 1e-12:
            extreme += 1
    p = extreme / (2 ** len(diffs))
    rank_biserial = (t_plus - t_minus) / rank_sum
    return (
        observed,
        p,
        rank_biserial,
        len(diffs),
        sum(d > 0 for d in diffs),
        sum(d < 0 for d in diffs),
        len(all_diffs) - len(diffs),
    )


def pearson(x, y):
    mx = statistics.fmean(x)
    my = statistics.fmean(y)
    dx = [value - mx for value in x]
    dy = [value - my for value in y]
    numerator = sum(a * b for a, b in zip(dx, dy))
    denominator = math.sqrt(sum(a * a for a in dx) * sum(b * b for b in dy))
    return numerator / denominator


def exact_spearman(x, y):
    """平均順位とy順位の全置換による両側exact Spearman検定。"""
    rank_x = average_ranks(x)
    rank_y = average_ranks(y)
    observed = pearson(rank_x, rank_y)
    permutations = list(itertools.permutations(rank_y))
    extreme = sum(abs(pearson(rank_x, perm)) >= abs(observed) - 1e-12 for perm in permutations)
    return observed, extreme / len(permutations), len(permutations)


def fmt(value, digits=3):
    return f"{value:.{digits}f}" if math.isfinite(value) else "NA"


def load_questionnaires(path):
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames != EXPECTED_COLUMNS:
            raise ValueError(f"列名が想定と異なります: {reader.fieldnames}")
        rows = []
        for line_number, row in enumerate(reader, start=2):
            try:
                rows.append(
                    {
                        "subject": row["被験者"].strip(),
                        "condition": row["条件"].strip(),
                        "effort": float(row["呼吸努力感"]),
                        "agency": float(row["運動主体感"]),
                    }
                )
            except (TypeError, ValueError) as exc:
                raise ValueError(f"{path.name} {line_number}行目の数値が不正です") from exc
            for key, (low, high) in (("effort", EFFORT_RANGE), ("agency", AGENCY_RANGE)):
                value = rows[-1][key]
                if not low <= value <= high or value != int(value):
                    raise ValueError(
                        f"{path.name} {line_number}行目の{key}={value:g}が尺度範囲{low}–{high}の整数ではありません"
                    )
    if not rows:
        raise ValueError("アンケートデータが空です")
    subjects = sorted({row["subject"] for row in rows})
    by_subject = {subject: {} for subject in subjects}
    for row in rows:
        if row["condition"] not in CONDITIONS:
            raise ValueError(f"未知の条件: {row['condition']}")
        if row["condition"] in by_subject[row["subject"]]:
            raise ValueError(f"重複行: {row['subject']} {row['condition']}")
        by_subject[row["subject"]][row["condition"]] = row
    for subject in subjects:
        missing = [condition for condition in CONDITIONS if condition not in by_subject[subject]]
        if missing:
            raise ValueError(f"{subject} に不足条件があります: {missing}")
    if len(rows) != len(subjects) * len(CONDITIONS):
        raise ValueError("被験者×条件の行数が一致しません")
    return rows, subjects, by_subject


def load_objective_changes(path, subjects):
    required = {
        "subject_id",
        "median_peak_v_low_minus_normal",
        "median_peak_v_high_minus_low",
        "median_ptp_per_breath_vs_low_minus_normal",
        "median_ptp_per_breath_vs_high_minus_low",
    }
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f"{path.name} に必要な列がありません")
        indexed = {row["subject_id"]: row for row in reader}
    missing = [subject for subject in subjects if subject not in indexed]
    if missing:
        raise ValueError(f"客観指標に被験者がありません: {missing}")
    return indexed


def svg_questionnaire_metrics(path, subjects, effort, agency):
    """波形解析と同じ共通レンダラーで個人軌跡を描く。

    尺度が異なるため縦軸は共有しない。呼吸努力感はBorg CR10（0–10）、
    運動主体感は7件法（1–7）の理論範囲を固定し、整数目盛のみを打つ。
    """
    integer_label = lambda value: f"{value:.0f}"
    panels = [
        {
            "title": "呼吸努力感（Borg CR10）",
            "ylabel": "評定値（0–10）",
            "values": effort,
            "ymin": EFFORT_RANGE[0],
            "ymax": EFFORT_RANGE[1],
            "yticks": list(range(EFFORT_RANGE[0], EFFORT_RANGE[1] + 1, 2)),
            "ytick_label": integer_label,
        },
        {
            "title": "運動主体感（7件法）",
            "ylabel": "評定値（1–7）",
            "values": agency,
            "ymin": AGENCY_RANGE[0],
            "ymax": AGENCY_RANGE[1],
            "yticks": list(range(AGENCY_RANGE[0], AGENCY_RANGE[1] + 1)),
            "ytick_label": integer_label,
        },
    ]
    render_individual_trajectories(path, subjects, CONDITIONS, panels, "主観評価の個人内変化")


def svg_relationships(path, panels, subjects):
    """共通配色・文字サイズで探索的な主観―客観散布図を描く。"""
    width, height = 1200, 820
    parts = svg_start(
        width,
        height,
        "主観評価と呼吸波形指標の関係",
        "5名の主観評価変化量と客観指標変化量を示す探索的散布図。色とマーカー形状の両方で参加者を区別する。",
    )
    parts.append(f'<text x="35" y="31" font-size="{TITLE_SIZE}" font-weight="bold" fill="{INK}">主観評価と呼吸波形指標の関係（探索的、n = 5）</text>')
    for idx, subject in enumerate(subjects):
        x = 585 + idx * 115
        color = SUBJECT_COLORS[idx % len(SUBJECT_COLORS)]
        shape = SUBJECT_MARKERS[idx % len(SUBJECT_MARKERS)]
        parts.append(marker_svg(shape, x + 10, 27, color, size=4.5))
        parts.append(f'<text x="{x+25}" y="32" font-size="{LEGEND_SIZE}" fill="{INK}">{html.escape(subject)}</text>')
    for panel_index, panel in enumerate(panels):
        col = panel_index % 2
        row = panel_index // 2
        x0 = 40 + col * 590
        y0 = 72 + row * 370
        panel_w, panel_h = 550, 340
        plot_left, plot_right = x0 + 92, x0 + panel_w - 22
        plot_top, plot_bottom = y0 + 62, y0 + panel_h - 65
        xmin, xmax = min(panel["x"]), max(panel["x"])
        ymin, ymax = min(panel["y"]), max(panel["y"])
        xpad = max((xmax - xmin) * 0.12, 0.05)
        ypad = max((ymax - ymin) * 0.12, 0.001)
        xmin -= xpad
        xmax += xpad
        ymin -= ypad
        ymax += ypad

        def xp(value):
            return plot_left + (plot_right - plot_left) * (value - xmin) / (xmax - xmin)

        def yp(value):
            return plot_bottom - (plot_bottom - plot_top) * (value - ymin) / (ymax - ymin)

        letter = chr(ord("a") + panel_index)
        parts.append(f'<text x="{x0}" y="{y0+19}" font-size="{PANEL_TITLE_SIZE}" font-weight="bold" fill="{INK}">{letter}</text>')
        parts.append(f'<text x="{x0+24}" y="{y0+19}" font-size="{PANEL_TITLE_SIZE}" fill="{INK}">{html.escape(panel.get("display_title", panel["title"]))}</text>')
        parts.append(f'<text x="{x0+panel_w/2}" y="{y0+43}" text-anchor="middle" font-size="13" fill="{INK}">Spearman ρ = {panel["rho"]:.3f}, exact p = {panel["p"]:.3f}</text>')
        parts.append(f'<line x1="{plot_left}" y1="{plot_top}" x2="{plot_left}" y2="{plot_bottom}" stroke="{INK}" stroke-width="1.2"/>')
        parts.append(f'<line x1="{plot_left}" y1="{plot_bottom}" x2="{plot_right}" y2="{plot_bottom}" stroke="{INK}" stroke-width="1.2"/>')
        for value in linear_ticks(xmin, xmax, 5):
            x = xp(value)
            parts.append(f'<line x1="{x:.1f}" y1="{plot_bottom}" x2="{x:.1f}" y2="{plot_bottom+5}" stroke="{INK}"/>')
            parts.append(f'<text x="{x:.1f}" y="{plot_bottom+21}" text-anchor="middle" font-size="{TICK_SIZE}" fill="{INK}">{format_tick(value)}</text>')
        for value in linear_ticks(ymin, ymax, 5):
            y = yp(value)
            parts.append(f'<line x1="{plot_left-5}" y1="{y:.1f}" x2="{plot_left}" y2="{y:.1f}" stroke="{INK}"/>')
            parts.append(f'<text x="{plot_left-9}" y="{y+4:.1f}" text-anchor="end" font-size="{TICK_SIZE}" fill="{INK}">{format_tick(value)}</text>')
        for subject_index, (xvalue, yvalue) in enumerate(zip(panel["x"], panel["y"])):
            color = SUBJECT_COLORS[subject_index % len(SUBJECT_COLORS)]
            shape = SUBJECT_MARKERS[subject_index % len(SUBJECT_MARKERS)]
            parts.append(marker_svg(shape, xp(xvalue), yp(yvalue), color, size=5.2))
        parts.append(f'<text x="{(plot_left+plot_right)/2:.1f}" y="{y0+panel_h-12}" text-anchor="middle" font-size="{AXIS_TITLE_SIZE}" fill="{INK}">{html.escape(panel["xlabel"])}</text>')
        parts.append(f'<text transform="translate({x0+19} {(plot_top+plot_bottom)/2:.1f}) rotate(-90)" text-anchor="middle" font-size="{AXIS_TITLE_SIZE}" fill="{INK}">{html.escape(panel["ylabel"])}</text>')
    parts.append('</svg>')
    path.write_text("\n".join(parts), encoding="utf-8")
    svg_to_png(path)


def main():
    rows, subjects, by_subject = load_questionnaires(INPUT)
    objective = load_objective_changes(OBJECTIVE, subjects)
    effort = [[by_subject[s][c]["effort"] for c in CONDITIONS] for s in subjects]
    agency = [[by_subject[s][c]["agency"] for c in CONDITIONS] for s in subjects]
    effort_n = [row[0] for row in effort]
    effort_l = [row[1] for row in effort]
    effort_h = [row[2] for row in effort]
    agency_n = [row[0] for row in agency]
    agency_l = [row[1] for row in agency]
    agency_h = [row[2] for row in agency]
    effort_low_normal = [low - normal for low, normal in zip(effort_l, effort_n)]
    effort_low_high = [low - high for low, high in zip(effort_l, effort_h)]
    agency_low_normal = [low - normal for low, normal in zip(agency_l, agency_n)]
    agency_high_low = [high - low for high, low in zip(agency_h, agency_l)]

    effort_f = exact_friedman(effort)
    agency_f = exact_friedman(agency)
    effort_ln = exact_wilcoxon(effort_l, effort_n)
    effort_lh = exact_wilcoxon(effort_l, effort_h)
    agency_ln = exact_wilcoxon(agency_l, agency_n)
    agency_hl = exact_wilcoxon(agency_h, agency_l)

    peak_low_normal = [float(objective[s]["median_peak_v_low_minus_normal"]) for s in subjects]
    peak_low_high = [-float(objective[s]["median_peak_v_high_minus_low"]) for s in subjects]
    ptp_low_normal = [float(objective[s]["median_ptp_per_breath_vs_low_minus_normal"]) for s in subjects]
    ptp_low_high = [-float(objective[s]["median_ptp_per_breath_vs_high_minus_low"]) for s in subjects]
    relationships = [
        ("努力感と吸気ピーク（Low−Normal）", "努力感 Low−Normal（点）", "吸気ピーク Low−Normal（V）", effort_low_normal, peak_low_normal),
        ("努力感と吸気PTP（Low−Normal）", "努力感 Low−Normal（点）", "吸気PTP Low−Normal（V·s）", effort_low_normal, ptp_low_normal),
        ("努力感と主体感（Low−Normal）", "努力感 Low−Normal（点）", "主体感 Low−Normal（点）", effort_low_normal, agency_low_normal),
        ("努力感と主体感（Low−High）", "努力感 Low−High（点）", "主体感 High−Low（点）", effort_low_high, agency_high_low),
    ]
    panels = []
    for display_title, x_name, y_name, x_values, y_values in relationships:
        rho, p, permutations = exact_spearman(x_values, y_values)
        panels.append(
            {
                "title": f"{x_name} × {y_name}",
                "display_title": display_title,
                "xlabel": x_name,
                "ylabel": y_name,
                "x": x_values,
                "y": y_values,
                "rho": rho,
                "p": p,
                "permutations": permutations,
            }
        )

    FIG.mkdir(parents=True, exist_ok=True)
    svg_questionnaire_metrics(FIG / "questionnaire_metrics.svg", subjects, effort, agency)
    svg_relationships(FIG / "questionnaire_relationships.svg", panels, subjects)

    def summary(values):
        return f"{statistics.median(values):g} [{min(values):g}–{max(values):g}]"

    report = f"""# MC20 アンケート解析レポート

## データ

- 対象: {len(subjects)}名（{', '.join(subjects)}）
- 条件: Normal、Low、High
- 回答数: {len(rows)}件。欠損・重複なし
- 指標: 呼吸努力感（Borg CR10、{EFFORT_RANGE[0]}–{EFFORT_RANGE[1]}）、運動主体感（7件法、{AGENCY_RANGE[0]}–{AGENCY_RANGE[1]}）
- 全回答が各尺度の理論範囲内の整数であることを読み込み時に確認した。尺度が異なるため図の縦軸は指標ごとに理論範囲へ固定し、整数目盛のみを打った。統計は順序尺度として扱う。

## 記述統計

値は中央値［最小–最大］。

| 指標 | Normal | Low | High |
|---|---:|---:|---:|
| 呼吸努力感 | {summary(effort_n)} | {summary(effort_l)} | {summary(effort_h)} |
| 運動主体感 | {summary(agency_n)} | {summary(agency_l)} | {summary(agency_h)} |

## 呼吸努力感

- Low−Normalの中央値は **{statistics.median(effort_low_normal):g}点**。Lowで上昇したのは **{sum(d > 0 for d in effort_low_normal)}/{len(subjects)}名**、同値は{sum(d == 0 for d in effort_low_normal)}名だった。
- Low−Highの中央値は **{statistics.median(effort_low_high):g}点**。LowからHighで低下したのは **{sum(d > 0 for d in effort_low_high)}/{len(subjects)}名**、同値は{sum(d == 0 for d in effort_low_high)}名だった。
- exact Friedman検定: Q={fmt(effort_f[0])}, p={fmt(effort_f[1], 4)}, Kendall W={fmt(effort_f[2])}。
- exact Wilcoxon: Low−Normal p={fmt(effort_ln[1], 4)}, rank-biserial={fmt(effort_ln[2])}（差0を除くn={effort_ln[3]}）；Low−High p={fmt(effort_lh[1], 4)}, rank-biserial={fmt(effort_lh[2])}（差0を除くn={effort_lh[3]}）。

## 運動主体感

- Low−Normalの中央値は **{statistics.median(agency_low_normal):g}点**。Lowで低下したのは **{sum(d < 0 for d in agency_low_normal)}/{len(subjects)}名**、同値は{sum(d == 0 for d in agency_low_normal)}名だった。
- High−Lowの中央値は **{statistics.median(agency_high_low):g}点**。Highで上昇したのは **{sum(d > 0 for d in agency_high_low)}/{len(subjects)}名**。sub05のみ逆方向だった。
- exact Friedman検定: Q={fmt(agency_f[0])}, p={fmt(agency_f[1], 4)}, Kendall W={fmt(agency_f[2])}。
- exact Wilcoxon: Low−Normal p={fmt(agency_ln[1], 4)}, rank-biserial={fmt(agency_ln[2])}（差0を除くn={agency_ln[3]}）；High−Low p={fmt(agency_hl[1], 4)}, rank-biserial={fmt(agency_hl[2])}（n={agency_hl[3]}）。

![アンケート指標の個人軌跡](figures/questionnaire_metrics.svg)

## 主観変化と客観指標・運動主体感の対応

| X | Y | Spearman ρ | exact p |
|---|---|---:|---:|
"""
    report += "\n".join(
        f"| {panel['xlabel']} | {panel['ylabel']} | {fmt(panel['rho'])} | {fmt(panel['p'], 4)} |"
        for panel in panels
    )
    report += """

相関はすべてn=5の探索値であり、同順位と1名の影響が大きい。因果的・確証的な結論には用いない。

![主観変化との対応](figures/questionnaire_relationships.svg)

## 解釈

Low条件では呼吸努力感が増え、High条件ではLowより減るという事前仮説の方向を個人内で概ね再現した。運動主体感もLowで低下しHighで回復する傾向を示したが、sub05はHighで低下した。

ただし、参加者数は5名で、条件順序はNormal→Low→Highに固定されている。したがって、ゲイン効果を時間・慣れ・順序効果から分離できない。MC20では有意差の有無を主結論にせず、個人軌跡、仮説方向の人数、変化量、効果量を中心に示す。

## 解析法

- Friedman検定: 参加者内の同順位を補正し、条件ラベルの全置換（6^5=7,776通り）で両側exact pを求めた。
- Wilcoxon符号付順位検定: 差0を除外し、符号の全置換で両側exact pを求めた。
- Spearman順位相関: 平均順位を用い、5!=120通りの全置換で両側exact pを求めた。
"""
    (OUT / "questionnaire_analysis_report.md").write_text(report, encoding="utf-8")

    print(f"参加者: {len(subjects)}名、回答: {len(rows)}件、欠損なし")
    print(f"呼吸努力感 Friedman exact: Q={effort_f[0]:.4f}, p={effort_f[1]:.4f}, W={effort_f[2]:.4f}")
    print(f"運動主体感 Friedman exact: Q={agency_f[0]:.4f}, p={agency_f[1]:.4f}, W={agency_f[2]:.4f}")
    print(f"出力: {OUT / 'questionnaire_analysis_report.md'}")
    print(f"図: {FIG / 'questionnaire_metrics.svg'}")
    print(f"図: {FIG / 'questionnaire_relationships.svg'}")


if __name__ == "__main__":
    main()
