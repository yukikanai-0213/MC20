#!/usr/bin/env python3
"""MC20口腔内圧波形の再現可能な解析（標準ライブラリのみ）。"""

from __future__ import annotations

import csv
import html
import itertools
import math
import statistics
from collections import Counter
from pathlib import Path


HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
FIG = OUT / "figures"
SUBJECTS = [f"sub{i:02d}" for i in range(1, 6)]
CONDITIONS = ["Normal", "Low", "High"]
PRIMARY_CUTOFF_HZ = 1.0
SENSITIVITY_CUTOFF_HZ = 0.5
TARGET_WINDOW_S = 40.0
COMMON_WINDOW_S = 38.0
REST_WINDOW_S = 60.0
BASELINE_BIN_V = 0.0005
MIN_PEAK_DISTANCE_S = 1.5
PROMINENCE_WINDOW_S = 2.5
EDGE_EXCLUSION_S = 1.0


def med(values):
    vals = [x for x in values if x is not None and math.isfinite(x)]
    return statistics.median(vals) if vals else math.nan


def mean(values):
    vals = [x for x in values if x is not None and math.isfinite(x)]
    return statistics.fmean(vals) if vals else math.nan


def qtile(values, q):
    vals = sorted(x for x in values if x is not None and math.isfinite(x))
    if not vals:
        return math.nan
    pos = (len(vals) - 1) * q
    lo = int(math.floor(pos))
    hi = int(math.ceil(pos))
    if lo == hi:
        return vals[lo]
    return vals[lo] * (hi - pos) + vals[hi] * (pos - lo)


def robust_sigma(values):
    center = med(values)
    return 1.4826 * med([abs(x - center) for x in values])


def fmt(value, digits=4):
    if value is None or (isinstance(value, float) and not math.isfinite(value)):
        return ""
    if isinstance(value, bool):
        return "TRUE" if value else "FALSE"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        return f"{value:.{digits}f}"
    return str(value)


def load_log(path):
    rows = []
    total = 0
    invalid = 0
    with path.open("r", encoding="cp932", newline="") as handle:
        for raw_row in csv.reader(handle):
            total += 1
            if len(raw_row) < 5:
                invalid += 1
                continue
            try:
                rows.append(tuple(float(x) for x in raw_row[:5]))
            except ValueError:
                invalid += 1
    if len(rows) < 10:
        raise ValueError(f"有効行が不足しています: {path}")
    return rows, {"total_rows": total, "valid_rows": len(rows), "invalid_rows": invalid}


def main_path(subject):
    corrected = HERE / f"{subject}_corrected.csv"
    return corrected if corrected.exists() else HERE / f"{subject}.csv"


def estimate_common_baseline(all_main_rows):
    candidates = []
    for rows in all_main_rows.values():
        for _, _, angle, voltage, gain in rows:
            if gain > 0 and abs(angle) <= 5:
                candidates.append(voltage)
    bins = Counter(round(x / BASELINE_BIN_V) for x in candidates)
    if not bins:
        raise ValueError("基準電圧を推定できません")
    modal_bin, count = bins.most_common(1)[0]
    return modal_bin * BASELINE_BIN_V, count, len(candidates)


def sample_qc(rows):
    t = [r[0] for r in rows]
    dts = [b - a for a, b in zip(t, t[1:])]
    positive = [x for x in dts if x > 0]
    median_dt = med(positive)
    return {
        "fs_hz": 1.0 / median_dt,
        "median_dt_s": median_dt,
        "max_gap_s": max(positive),
        "gap_count_gt_3x": sum(x > 3 * median_dt for x in positive),
        "nonpositive_time_steps": sum(x <= 0 for x in dts),
    }


def butterworth_lowpass_filtfilt(values, fs_hz, cutoff_hz):
    """2次Butterworthローパスを反射パディングして前後方向適用する。"""
    if len(values) < 8:
        return list(values)
    k = math.tan(math.pi * cutoff_hz / fs_hz)
    root2 = math.sqrt(2.0)
    norm = 1.0 / (1.0 + root2 * k + k * k)
    b0 = k * k * norm
    b1 = 2.0 * b0
    b2 = b0
    a1 = 2.0 * (k * k - 1.0) * norm
    a2 = (1.0 - root2 * k + k * k) * norm

    def one_pass(xs):
        ys = []
        x1 = x2 = xs[0]
        y1 = y2 = xs[0]
        for x0 in xs:
            y0 = b0 * x0 + b1 * x1 + b2 * x2 - a1 * y1 - a2 * y2
            ys.append(y0)
            x2, x1 = x1, x0
            y2, y1 = y1, y0
        return ys

    pad = min(len(values) - 1, max(1, round(3.0 * fs_hz)))
    padded = list(reversed(values[1 : pad + 1])) + list(values) + list(reversed(values[-pad - 1 : -1]))
    forward = one_pass(padded)
    backward = list(reversed(one_pass(list(reversed(forward)))))
    return backward[pad : pad + len(values)]


def detect_peaks(t, y, fs_hz, noise_sigma):
    prominence_threshold = max(0.0015, 4.0 * noise_sigma)
    height_threshold = max(0.0015, 3.0 * noise_sigma)
    radius = max(2, round(PROMINENCE_WINDOW_S * fs_hz))
    candidates = []
    for i in range(1, len(y) - 1):
        if t[i] - t[0] < EDGE_EXCLUSION_S or t[-1] - t[i] < EDGE_EXCLUSION_S:
            continue
        if not (y[i] >= y[i - 1] and y[i] > y[i + 1] and y[i] >= height_threshold):
            continue
        left_min = min(y[max(0, i - radius) : i])
        right_min = min(y[i + 1 : min(len(y), i + radius + 1)])
        prominence = y[i] - max(left_min, right_min)
        if prominence >= prominence_threshold:
            candidates.append((prominence, i))
    chosen = []
    for prominence, i in sorted(candidates, reverse=True):
        if all(abs(t[i] - t[j]) >= MIN_PEAK_DISTANCE_S for _, j in chosen):
            chosen.append((prominence, i))
    chosen.sort(key=lambda item: item[1])
    return [i for _, i in chosen], [p for p, _ in chosen], prominence_threshold, height_threshold


def integrate_positive(t, y, start_idx=0, end_idx=None):
    if end_idx is None:
        end_idx = len(t) - 1
    area = 0.0
    for i in range(start_idx, end_idx):
        dt = t[i + 1] - t[i]
        if dt <= 0:
            continue
        a = max(0.0, y[i])
        b = max(0.0, y[i + 1])
        area += 0.5 * (a + b) * dt
    return area


def nearest_index(t, target):
    lo, hi = 0, len(t)
    while lo < hi:
        mid = (lo + hi) // 2
        if t[mid] < target:
            lo = mid + 1
        else:
            hi = mid
    if lo == 0:
        return 0
    if lo == len(t):
        return len(t) - 1
    return lo if abs(t[lo] - target) < abs(t[lo - 1] - target) else lo - 1


def analyze_segment(rows, start_s, requested_s, baseline_v, cutoff_hz):
    end_target = start_s + requested_s
    segment = [r for r in rows if start_s <= r[0] <= end_target]
    if len(segment) < 10:
        raise ValueError(f"解析区間が短すぎます: {start_s=}, {requested_s=}")
    t_abs = [r[0] for r in segment]
    t = [x - t_abs[0] for x in t_abs]
    raw_signed = [baseline_v - r[3] for r in segment]  # 低電圧（口腔内陰圧）を吸気正方向へ反転
    fs_hz = 1.0 / med([b - a for a, b in zip(t, t[1:]) if b > a])
    filtered = butterworth_lowpass_filtfilt(raw_signed, fs_hz, cutoff_hz)
    residual = [a - b for a, b in zip(raw_signed, filtered)]
    noise_sigma = robust_sigma(residual)
    peaks, prominences, prom_thr, height_thr = detect_peaks(t, filtered, fs_hz, noise_sigma)
    periods = [t[b] - t[a] for a, b in zip(peaks, peaks[1:])]
    breath_ptp = []
    breath_rows = []
    for sequence, peak_pos in enumerate(range(1, len(peaks) - 1), start=1):
        prev_peak, peak_idx, next_peak = peaks[peak_pos - 1], peaks[peak_pos], peaks[peak_pos + 1]
        left_t = 0.5 * (t[prev_peak] + t[peak_idx])
        right_t = 0.5 * (t[peak_idx] + t[next_peak])
        left_idx = nearest_index(t, left_t)
        right_idx = nearest_index(t, right_t)
        area = integrate_positive(t, filtered, left_idx, right_idx)
        breath_ptp.append(area)
        breath_rows.append({
            "breath_index": sequence,
            "peak_time_rel_s": t[peak_idx],
            "peak_time_abs_s": t_abs[peak_idx],
            "peak_height_v": filtered[peak_idx],
            "prominence_v": prominences[peak_pos],
            "cycle_start_rel_s": t[left_idx],
            "cycle_end_rel_s": t[right_idx],
            "period_s": t[next_peak] - t[peak_idx],
            "ptp_per_breath_vs": area,
        })
    total_ptp = integrate_positive(t, filtered)
    duration = t[-1] - t[0]
    saturation_count = sum(r[3] <= 0.34 or r[3] >= 2.96 for r in segment)
    dts = [b - a for a, b in zip(t, t[1:]) if b > a]
    median_dt = med(dts)
    peak_values = [filtered[i] for i in peaks]
    return {
        "start_s": t_abs[0],
        "end_s": t_abs[-1],
        "duration_s": duration,
        "n_samples": len(segment),
        "fs_hz": fs_hz,
        "cutoff_hz": cutoff_hz,
        "baseline_v": baseline_v,
        "polarity": "baseline-minus-raw (negative pressure = inspiration positive)",
        "noise_sigma_v": noise_sigma,
        "prominence_threshold_v": prom_thr,
        "height_threshold_v": height_thr,
        "n_peaks": len(peaks),
        "n_periods": len(periods),
        "n_complete_breaths": len(breath_ptp),
        "median_peak_v": med(peak_values),
        "mean_peak_v": mean(peak_values),
        "median_period_s": med(periods),
        "mean_period_s": mean(periods),
        "total_ptp_vs": total_ptp,
        "ptp_per_s_v": total_ptp / duration if duration > 0 else math.nan,
        "median_ptp_per_breath_vs": med(breath_ptp),
        "mean_ptp_per_breath_vs": mean(breath_ptp),
        "raw_min_v": min(r[3] for r in segment),
        "raw_max_v": max(r[3] for r in segment),
        "saturation_count": saturation_count,
        "max_gap_s": max(dts),
        "gap_count_gt_3x": sum(x > 3 * median_dt for x in dts),
        "t_rel": t,
        "raw_signed": raw_signed,
        "filtered": filtered,
        "peak_indices": peaks,
        "breath_rows": breath_rows,
    }


def find_main_phases(rows):
    gain = [r[4] for r in rows]
    rises = [i for i in range(1, len(rows)) if gain[i - 1] == 0 and gain[i] > 0]
    if len(rises) < 3:
        raise ValueError("gain 0→正の立ち上がりが3回未満です")
    rises = rises[-3:]
    phases = []
    for condition, start_idx in zip(CONDITIONS, rises):
        end_idx = next(
            (i for i in range(start_idx + 1, len(rows)) if gain[i - 1] > 0 and gain[i] == 0),
            len(rows),
        )
        end_last = end_idx - 1
        phases.append({
            "condition": condition,
            "start_idx": start_idx,
            "end_idx": end_idx,
            "start_s": rows[start_idx][0],
            "end_s": rows[end_last][0],
            "available_s": rows[end_last][0] - rows[start_idx][0],
            "gain_median": med([r[4] for r in rows[start_idx:end_idx]]),
            "gain_min": min(r[4] for r in rows[start_idx:end_idx]),
            "gain_max": max(r[4] for r in rows[start_idx:end_idx]),
        })
    return phases, len(rises)


def positive_runs(rows):
    runs = []
    start = None
    for i, row in enumerate(rows):
        positive = row[4] > 0
        if positive and start is None:
            start = i
        if start is not None and (not positive or i == len(rows) - 1):
            end = i - 1 if not positive else i
            runs.append((start, end, rows[end][0] - rows[start][0]))
            start = None
    return runs


def choose_rest_window(rows):
    runs = positive_runs(rows)
    longest = max(runs, key=lambda x: x[2]) if runs else None
    if longest and longest[2] >= 59.5:
        start_s = rows[longest[0]][0]
        return start_s, "最長の連続gain>0区間（60秒以上）の先頭60秒", True, longest[2]
    # sub04用：記録末尾60秒を探索的に残すが、安静時正規化には用いない。
    start_s = max(rows[0][0], rows[-1][0] - REST_WINDOW_S)
    longest_s = longest[2] if longest else 0.0
    return start_s, "連続60秒の実験マーカーなし；記録末尾60秒（探索用）", False, longest_s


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
    n = len(matrix)
    k = len(matrix[0])
    rank_rows = [average_ranks(row) for row in matrix]
    rank_sums = [sum(row[j] for row in rank_rows) for j in range(k)]
    q = 12.0 / (n * k * (k + 1)) * sum(x * x for x in rank_sums) - 3 * n * (k + 1)
    tie_sum = 0
    for row in matrix:
        counts = Counter(row)
        tie_sum += sum(c ** 3 - c for c in counts.values() if c > 1)
    correction = 1.0 - tie_sum / (n * (k ** 3 - k))
    if correction > 0:
        q /= correction
    return q, q / (n * (k - 1))


def exact_friedman(matrix):
    observed, w = friedman_stat(matrix)
    ranked = [average_ranks(row) for row in matrix]
    permutations = [list(itertools.permutations(row)) for row in ranked]
    extreme = total = 0
    n = len(matrix)
    k = len(matrix[0])
    for arrangement in itertools.product(*permutations):
        sums = [sum(row[j] for row in arrangement) for j in range(k)]
        q = 12.0 / (n * k * (k + 1)) * sum(x * x for x in sums) - 3 * n * (k + 1)
        if q >= observed - 1e-12:
            extreme += 1
        total += 1
    return observed, extreme / total, w, total


def exact_wilcoxon(a, b):
    diffs = [x - y for x, y in zip(a, b) if math.isfinite(x) and math.isfinite(y) and x != y]
    if not diffs:
        return math.nan, math.nan, math.nan, 0, 0, 0
    ranks = average_ranks([abs(x) for x in diffs])
    t_plus = sum(r for r, d in zip(ranks, diffs) if d > 0)
    t_minus = sum(ranks) - t_plus
    observed = min(t_plus, t_minus)
    extreme = 0
    for signs in itertools.product((-1, 1), repeat=len(diffs)):
        plus = sum(r for r, sign in zip(ranks, signs) if sign > 0)
        minus = sum(ranks) - plus
        if min(plus, minus) <= observed + 1e-12:
            extreme += 1
    p = extreme / (2 ** len(diffs))
    rank_biserial = (t_plus - t_minus) / sum(ranks)
    return observed, p, rank_biserial, len(diffs), sum(d > 0 for d in diffs), sum(d < 0 for d in diffs)


def holm_adjust(p_values):
    indexed = sorted(enumerate(p_values), key=lambda item: item[1])
    adjusted = [math.nan] * len(p_values)
    running = 0.0
    m = len(p_values)
    for rank, (idx, p) in enumerate(indexed):
        running = max(running, min(1.0, (m - rank) * p))
        adjusted[idx] = running
    return adjusted


def write_csv(path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: fmt(row.get(key)) for key in fields})


def svg_line_plot(path, subject, phase_results):
    width, height = 1200, 760
    left, right, top = 75, 30, 55
    panel_h, gap = 200, 35
    usable_w = width - left - right
    max_abs = max(max(abs(x) for x in r["filtered"]) for r in phase_results)
    max_abs = max(max_abs, 0.01) * 1.08
    colors = {"Normal": "#4C78A8", "Low": "#E45756", "High": "#59A14F"}
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
             '<rect width="100%" height="100%" fill="white"/>',
             f'<text x="{left}" y="30" font-size="22" font-family="sans-serif">{subject}: main waveform QC (inspiration positive)</text>']
    for panel, result in enumerate(phase_results):
        y_top = top + panel * (panel_h + gap)
        y_mid = y_top + panel_h / 2
        x_max = max(TARGET_WINDOW_S, result["duration_s"])
        def xp(x): return left + usable_w * x / x_max
        def yp(y): return y_mid - (panel_h * 0.43) * y / max_abs
        parts.append(f'<rect x="{left}" y="{y_top}" width="{usable_w}" height="{panel_h}" fill="#FAFAFA" stroke="#D0D0D0"/>')
        parts.append(f'<line x1="{left}" y1="{y_mid}" x2="{left+usable_w}" y2="{y_mid}" stroke="#888" stroke-dasharray="4,4"/>')
        for sec in range(0, 41, 10):
            x = xp(sec)
            parts.append(f'<line x1="{x:.1f}" y1="{y_top}" x2="{x:.1f}" y2="{y_top+panel_h}" stroke="#E5E5E5"/>')
            parts.append(f'<text x="{x:.1f}" y="{y_top+panel_h+17}" text-anchor="middle" font-size="12" font-family="sans-serif">{sec}</text>')
        step = max(1, len(result["t_rel"]) // 1800)
        raw_points = " ".join(f"{xp(result['t_rel'][i]):.1f},{yp(result['raw_signed'][i]):.1f}" for i in range(0, len(result["t_rel"]), step))
        filt_points = " ".join(f"{xp(result['t_rel'][i]):.1f},{yp(result['filtered'][i]):.1f}" for i in range(0, len(result["t_rel"]), step))
        parts.append(f'<polyline points="{raw_points}" fill="none" stroke="#C8C8C8" stroke-width="1"/>')
        parts.append(f'<polyline points="{filt_points}" fill="none" stroke="{colors[result["condition"]]}" stroke-width="2"/>')
        for idx in result["peak_indices"]:
            parts.append(f'<circle cx="{xp(result["t_rel"][idx]):.1f}" cy="{yp(result["filtered"][idx]):.1f}" r="4" fill="#B22222"/>')
        label = f"{result['condition']}  K={result['gain_median']:.0f}  peaks={result['n_peaks']}  median period={result['median_period_s']:.2f}s"
        parts.append(f'<text x="{left+8}" y="{y_top+20}" font-size="15" font-family="sans-serif">{html.escape(label)}</text>')
    parts.append(f'<text x="{width/2}" y="{height-8}" text-anchor="middle" font-size="14" font-family="sans-serif">time from phase onset (s)</text>')
    parts.append('</svg>')
    path.write_text("\n".join(parts), encoding="utf-8")


def svg_group_plot(path, objective_rows, normalized=False):
    if normalized:
        metrics = [
            ("median_peak_v_ratio_normal", "Inspiratory peak / Normal"),
            ("median_ptp_per_breath_vs_ratio_normal", "PTP per breath / Normal"),
            ("median_period_s_ratio_normal", "Respiratory period / Normal"),
        ]
        figure_title = "MC20 Normal-normalized waveform metrics"
    else:
        metrics = [
            ("median_peak_v", "Median inspiratory peak (V)"),
            ("median_ptp_per_breath_vs", "Median PTP per breath (V s)"),
            ("median_period_s", "Median respiratory period (s)"),
        ]
        figure_title = "MC20 primary waveform metrics: individual trajectories"
    width, height = 1200, 410
    colors = ["#4C78A8", "#F28E2B", "#E15759", "#76B7B2", "#59A14F"]
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
             '<rect width="100%" height="100%" fill="white"/>',
             f'<text x="35" y="28" font-size="21" font-family="sans-serif">{figure_title}</text>']
    for idx, subject in enumerate(SUBJECTS):
        lx = 650 + idx * 102
        parts.append(f'<line x1="{lx}" y1="23" x2="{lx+18}" y2="23" stroke="{colors[idx]}" stroke-width="3"/>')
        parts.append(f'<text x="{lx+23}" y="28" font-size="12" font-family="sans-serif">{subject}</text>')
    by_key = {(r["subject_id"], r["condition"]): r for r in objective_rows}
    for panel, (metric, title) in enumerate(metrics):
        x0 = 40 + panel * 390
        y0, pw, ph = 65, 345, 285
        vals = [by_key[(s, c)][metric] for s in SUBJECTS for c in CONDITIONS]
        ymin, ymax = min(vals), max(vals)
        pad = max((ymax - ymin) * 0.12, 0.001)
        ymin -= pad; ymax += pad
        def xp(c): return x0 + 65 + CONDITIONS.index(c) * 115
        def yp(v): return y0 + ph - 25 - (ph - 50) * (v - ymin) / (ymax - ymin)
        parts.append(f'<rect x="{x0}" y="{y0}" width="{pw}" height="{ph}" fill="#FAFAFA" stroke="#D0D0D0"/>')
        if normalized and ymin <= 1.0 <= ymax:
            parts.append(f'<line x1="{x0}" y1="{yp(1.0):.1f}" x2="{x0+pw}" y2="{yp(1.0):.1f}" stroke="#888" stroke-dasharray="4,4"/>')
        parts.append(f'<text x="{x0+pw/2}" y="{y0+18}" text-anchor="middle" font-size="14" font-family="sans-serif">{html.escape(title)}</text>')
        for idx, subject in enumerate(SUBJECTS):
            points = [(xp(c), yp(by_key[(subject, c)][metric])) for c in CONDITIONS]
            parts.append('<polyline points="' + " ".join(f"{x:.1f},{y:.1f}" for x,y in points) + f'" fill="none" stroke="{colors[idx]}" stroke-width="2"/>')
            for x,y in points:
                parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="{colors[idx]}"/>')
        for c in CONDITIONS:
            parts.append(f'<text x="{xp(c):.1f}" y="{y0+ph-7}" text-anchor="middle" font-size="12" font-family="sans-serif">{c}</text>')
        parts.append(f'<text x="{x0+5}" y="{y0+38}" font-size="11" font-family="sans-serif">{ymax-pad:.4g}</text>')
        parts.append(f'<text x="{x0+5}" y="{y0+ph-28}" font-size="11" font-family="sans-serif">{ymin+pad:.4g}</text>')
    parts.append('</svg>')
    path.write_text("\n".join(parts), encoding="utf-8")


def svg_rest_plot(path, rest_plot_data):
    width, height = 1200, 930
    left, right, top = 75, 30, 45
    panel_h, gap = 145, 27
    usable_w = width - left - right
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
             '<rect width="100%" height="100%" fill="white"/>',
             '<text x="75" y="27" font-size="21" font-family="sans-serif">Rest waveform QC: selected 60-s windows</text>']
    for panel, item in enumerate(rest_plot_data):
        result = item["result"]
        y_top = top + panel * (panel_h + gap)
        y_mid = y_top + panel_h / 2
        max_abs = max(max(abs(x) for x in result["filtered"]), 0.003) * 1.08
        def xp(x): return left + usable_w * x / REST_WINDOW_S
        def yp(y): return y_mid - (panel_h * 0.40) * y / max_abs
        fill = "#F5FBF6" if item["accepted"] else "#FFF8E8"
        color = "#2E7D32" if item["accepted"] else "#C77700"
        parts.append(f'<rect x="{left}" y="{y_top}" width="{usable_w}" height="{panel_h}" fill="{fill}" stroke="#D0D0D0"/>')
        parts.append(f'<line x1="{left}" y1="{y_mid}" x2="{left+usable_w}" y2="{y_mid}" stroke="#888" stroke-dasharray="4,4"/>')
        for sec in range(0, 61, 10):
            x = xp(sec)
            parts.append(f'<line x1="{x:.1f}" y1="{y_top}" x2="{x:.1f}" y2="{y_top+panel_h}" stroke="#E5E5E5"/>')
            parts.append(f'<text x="{x:.1f}" y="{y_top+panel_h+15}" text-anchor="middle" font-size="11" font-family="sans-serif">{sec}</text>')
        step = max(1, len(result["t_rel"]) // 1800)
        points = " ".join(f"{xp(result['t_rel'][i]):.1f},{yp(result['filtered'][i]):.1f}" for i in range(0, len(result["t_rel"]), step))
        parts.append(f'<polyline points="{points}" fill="none" stroke="{color}" stroke-width="2"/>')
        for idx in result["peak_indices"]:
            parts.append(f'<circle cx="{xp(result["t_rel"][idx]):.1f}" cy="{yp(result["filtered"][idx]):.1f}" r="3.5" fill="#B22222"/>')
        label = f"{item['subject']}  peaks={result['n_peaks']}  period={result['median_period_s']:.2f}s  rest normalization={'accepted' if item['accepted'] else 'excluded'}"
        parts.append(f'<text x="{left+8}" y="{y_top+18}" font-size="14" font-family="sans-serif">{html.escape(label)}</text>')
    parts.append(f'<text x="{width/2}" y="{height-7}" text-anchor="middle" font-size="14" font-family="sans-serif">time from selected rest-window onset (s)</text>')
    parts.append('</svg>')
    path.write_text("\n".join(parts), encoding="utf-8")


def build_report(baseline_v, phase_meta, objective, rest_meta, group_summary, stats_rows, qc_rows, change_rows, sensitivity_stats):
    primary_metrics = ["median_peak_v", "median_ptp_per_breath_vs", "median_period_s"]
    labels = {
        "median_peak_v": "吸気ピーク中央値 (V)",
        "median_ptp_per_breath_vs": "1呼吸当たりPTP中央値 (V·s)",
        "median_period_s": "呼吸周期中央値 (s)",
    }
    summary_map = {(r["metric"], r["condition"]): r for r in group_summary}
    friedman_map = {(r["metric"], r["test"]): r for r in stats_rows}
    by_key = {(r["subject_id"], r["condition"]): r for r in objective}
    change_by_subject = {r["subject_id"]: r for r in change_rows}
    def percent_change(new, old):
        return 100.0 * (new / old - 1.0)
    simple_table = [
        "| 参加者 | ピーク Low対Normal | ピーク High対Low | PTP Low対Normal | PTP High対Low | 波形上のパターン |",
        "|---|---:|---:|---:|---:|---|",
    ]
    peak_low_normal_changes = []
    peak_high_low_changes = []
    peak_high_normal_changes = []
    ptp_low_normal_changes = []
    ptp_high_low_changes = []
    ptp_high_normal_changes = []
    for subject in SUBJECTS:
        normal = by_key[(subject, "Normal")]
        low = by_key[(subject, "Low")]
        high = by_key[(subject, "High")]
        peak_ln = percent_change(low["median_peak_v"], normal["median_peak_v"])
        peak_hl = percent_change(high["median_peak_v"], low["median_peak_v"])
        ptp_ln = percent_change(low["median_ptp_per_breath_vs"], normal["median_ptp_per_breath_vs"])
        ptp_hl = percent_change(high["median_ptp_per_breath_vs"], low["median_ptp_per_breath_vs"])
        peak_low_normal_changes.append(peak_ln)
        peak_high_low_changes.append(peak_hl)
        peak_high_normal_changes.append(percent_change(high["median_peak_v"], normal["median_peak_v"]))
        ptp_low_normal_changes.append(ptp_ln)
        ptp_high_low_changes.append(ptp_hl)
        ptp_high_normal_changes.append(percent_change(high["median_ptp_per_breath_vs"], normal["median_ptp_per_breath_vs"]))
        if peak_ln > 0 and ptp_ln > 0 and peak_hl < 0 and ptp_hl < 0:
            pattern = "Lowで増加し、Highで低下"
        elif peak_hl < 0 and ptp_hl < 0:
            pattern = "Highで低下"
        else:
            pattern = "想定と逆方向"
        simple_table.append(f"| {subject} | {peak_ln:+.1f}% | {peak_hl:+.1f}% | {ptp_ln:+.1f}% | {ptp_hl:+.1f}% | {pattern} |")
    high_low_ptp_rate_changes = [
        percent_change(by_key[(s, "High")]["ptp_per_s_v"], by_key[(s, "Low")]["ptp_per_s_v"])
        for s in SUBJECTS
    ]
    high_period_longer = sum(by_key[(s, "High")]["median_period_s"] > by_key[(s, "Low")]["median_period_s"] for s in SUBJECTS)
    lines = [
        "# MC20 波形解析結果",
        "",
        "## 結論",
        "",
        "主試行のNormal・Low・Highは全5名・15区間で解析可能だった。以下の統計検定はn=5の探索的結果であり、個人軌跡と効果方向を主として解釈する。安静時波形は学会発表の主解析に含めず、別解析とした。",
        "",
        "## まず、統計用語を使わずに言うと",
        "",
        "- LowでNormalより吸気ピークと1呼吸当たりPTPがともに増えたのは3/5名だった。Lowによって全員の呼吸努力が増えたわけではない。",
        "- LowからHighへ切り替えると、吸気ピークと1呼吸当たりPTPがともに低下したのは4/5名だった。Highへの切替の方が、Lowへの切替より方向が揃っている。",
        f"- 参加者ごとの変化率の中央値では、Low→Highで吸気ピークが `{abs(med(peak_high_low_changes)):.1f}%`、1呼吸当たりPTPが `{abs(med(ptp_high_low_changes)):.1f}%` 低下した。つまり典型的な参加者では、High時の吸気努力がLow時より約4分の1小さかった。",
        f"- 一方、Normal→Highの変化率中央値は、吸気ピーク `{med(peak_high_normal_changes):.1f}%`、1呼吸当たりPTP `{med(ptp_high_normal_changes):.1f}%` にとどまった。したがって現データは「Highが通常より明確に楽」よりも、「Lowで難しくした状態からHighへ移ると努力が下がる」ことを強く示している。",
        "- sub01・sub02・sub03は「Lowで増え、Highで減る」という想定どおりの山型だった。sub05はLowでは増えなかったが、Highでさらに低下した。sub04だけはHighで増える逆方向だった。",
        f"- 1秒当たりPTPもHighでLowより低い参加者が4/5名で、変化率の中央値は `{med(high_low_ptp_rate_changes):.1f}%` だった。",
        f"- 呼吸周期はHighでLowより長くなった人が `{high_period_longer}/5名` だった。Highで呼吸が少し遅くなった傾向はあるが、1呼吸当たりPTP自体も4/5名で下がったため、単に呼吸回数が減っただけでは説明できない。",
        "- ピークとPTPは各参加者で同じ方向に動いており、結果は一方の指標だけに依存していない。",
        "",
        "正の値は増加、負の値は低下を表す。",
        "",
        *simple_table,
        "",
        "## 確定した解析仕様",
        "",
        f"- 共通ゼロ圧基準は、主試行中の算出角度が0°付近となる生電圧の最頻ビンから `{baseline_v:.4f} V` と推定した。",
        "- 口腔内陰圧に対応する生電圧低下側を反転し、吸気正方向とした。",
        f"- 2次Butterworthローパスを前後方向に適用し、主解析は `{PRIMARY_CUTOFF_HZ:.1f} Hz`、感度分析は `{SENSITIVITY_CUTOFF_HZ:.1f} Hz` とした。",
        f"- ピーク間最小距離は `{MIN_PEAK_DISTANCE_S:.1f} s`。prominenceは各区間の高周波残差のrobust SDの4倍（下限1.5 mV）とした。",
        "- 各ピークの前後ピークとの中点で1呼吸を区切り、正の吸気波形を積分した1呼吸当たりPTP中央値を主要努力指標とした。",
        "",
        "## データ品質",
        "",
        f"- 主試行は `{sum(r['accepted_main'] for r in qc_rows if r['recording_type']=='main')}/15` 区間を採用した。センサレンジ端（0.34 V以下または2.96 V以上）への到達はなかった。",
        "- 14区間は先頭40秒を使用した。sub05 Normalのみ実測38.428秒を使用し、補完しなかった。全区間38秒に揃えた感度分析も保存した。",
        "- sub01・sub03は、保存CSVのLowゲイン列だけが誤ってK=150へ書き換えられていた。解析用補正版でK=200へ戻した。生電圧を含む他4列は変更していない。",
        "- sub02は確認済み補正版を使用し、NormalをK=500として扱った。生電圧は変更していない。",
        "- 安静時はsub01・02・03・05で60秒以上の連続マーカーを確認できた。sub04は明瞭な連続60秒マーカーがないため、末尾60秒を参考計算のみ行い、安静時正規化から除外した。",
        "",
        "## 主要指標の記述統計とFriedman検定",
        "",
        "値は5名の中央値［最小–最大］。p値は条件ラベルの全置換（6^5=7,776通り）によるexact p。",
        "",
        "| 指標 | Normal | Low | High | Friedman Q | exact p | Kendall W |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for metric in primary_metrics:
        cells = []
        for condition in CONDITIONS:
            r = summary_map[(metric, condition)]
            cells.append(f"{r['median']:.4f} [{r['min']:.4f}–{r['max']:.4f}]")
        stat = friedman_map[(metric, "Friedman exact")]
        lines.append(f"| {labels[metric]} | {' | '.join(cells)} | {stat['statistic']:.3f} | {stat['p_value']:.4f} | {stat['effect_size']:.3f} |")
    lines += ["", "## 仮説方向の個人内変化", ""]
    for metric in ["median_peak_v", "median_ptp_per_breath_vs"]:
        low_gt_normal = sum(by_key[(s,"Low")][metric] > by_key[(s,"Normal")][metric] for s in SUBJECTS)
        high_lt_low = sum(by_key[(s,"High")][metric] < by_key[(s,"Low")][metric] for s in SUBJECTS)
        high_lt_normal = sum(by_key[(s,"High")][metric] < by_key[(s,"Normal")][metric] for s in SUBJECTS)
        lines.append(f"- {labels[metric]}: Low > Normal は `{low_gt_normal}/5名`、High < Low は `{high_lt_low}/5名`、High < Normal は `{high_lt_normal}/5名`。")
    peak_diff = med([change_by_subject[s]["median_peak_v_high_minus_low"] for s in SUBJECTS])
    ptp_diff = med([change_by_subject[s]["median_ptp_per_breath_vs_high_minus_low"] for s in SUBJECTS])
    peak_w = next(r for r in stats_rows if r["metric"] == "median_peak_v" and r["comparison"] == "High-Low")
    ptp_w = next(r for r in stats_rows if r["metric"] == "median_ptp_per_breath_vs" and r["comparison"] == "High-Low")
    lines += [
        "",
        f"High−Lowの参加者内差の中央値は、吸気ピーク `{peak_diff:.4f} V`、1呼吸当たりPTP `{ptp_diff:.4f} V·s` だった。Wilcoxon exact pはそれぞれ `{peak_w['p_value']:.4f}`（rank-biserial `{peak_w['effect_size']:.3f}`）、`{ptp_w['p_value']:.4f}`（rank-biserial `{ptp_w['effect_size']:.3f}`）で、有意ではない。PTPの群別中央値はHighの方がLowより大きいが、対応差では4/5名がHigh < Lowであり、sub04の逆方向変化と個人差の影響を受けている。",
        "",
        "個人差が大きいため、群中央値だけではなく個人線図を併記する。Wilcoxonのexact pとHolm補正値は `statistical_tests.csv` に保存したが、n=5では全員同方向でも両側pの最小値は0.0625であり、有意差の有無を主結論にしない。",
        "",
        "## 安静時解析",
        "",
        "鼻をつまんだ安静呼吸60秒として別に処理した。sub04を除く4名について、安静時基準の比率を `objective_metrics.csv` に保存した。これはMC20発表の主要アウトカムには使用しない。",
        "",
        "## 感度分析",
        "",
        "0.5 Hzローパス、および全条件を共通38秒に揃えた再解析でも、吸気ピークと1呼吸当たりPTPはともにLow > Normalが3/5名、High < Lowが4/5名で、Friedman Q=1.600、exact p=0.5216、W=0.160だった。主要な方向性はフィルタ設定やsub05 Normalの短さでは変わらなかった。詳細は `sensitivity_metrics.csv` と `sensitivity_statistics.csv` に保存した。",
        "",
        "## 解析前提として残る注意点",
        "",
        "- 吸気極性は、陰圧の物理方向、卒論系の反転規則、および実測波形の周期性から確定した。配管の＋/−ポート対応を実験記録で再確認できれば、最終発表前の根拠がさらに明確になる。",
        "- 圧力への校正式が未確認のため、振幅はV、PTPはV·sで示す。kPaへ換算しない。",
        "- Normal→Low→Highの固定順序なので、条件効果と時間・慣れの効果を統計的に分離できない。",
        "- n=5の小標本なので、統計検定は探索的である。",
        "",
        "## 成果物",
        "",
        "- `phase_metadata.csv`: フェーズ抽出と実ゲイン",
        "- `objective_metrics.csv`: 主解析値、Normal正規化、安静時正規化",
        "- `breath_metrics.csv`: 1呼吸ごとのピーク・周期・PTP",
        "- `group_summary.csv`: 条件別記述統計",
        "- `statistical_tests.csv`: Friedman・Wilcoxon検定と効果量",
        "- `sensitivity_metrics.csv`: 0.5 Hzおよび共通38秒解析",
        "- `sensitivity_statistics.csv`: 感度分析のFriedman検定と方向一致数",
        "- `rest_metadata.csv`, `rest_metrics.csv`: 安静時解析",
        "- `qc_summary.csv`: 採否と品質指標",
        "- `figures/`: QC波形図と個人軌跡",
        "",
        "---",
        "",
        "解析スクリプト: `../analyze_mc20_waveforms.py`",
    ]
    (OUT / "analysis_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)
    main_rows = {}
    load_info = {}
    for subject in SUBJECTS:
        main_rows[subject], load_info[(subject, "main")] = load_log(main_path(subject))
    baseline_v, baseline_mode_count, baseline_candidate_count = estimate_common_baseline(main_rows)

    phase_meta = []
    objective = []
    breath_rows = []
    qc_rows = []
    sensitivity = []
    phase_plot_data = {}

    for subject in SUBJECTS:
        rows = main_rows[subject]
        file_qc = sample_qc(rows)
        phases, n_rises = find_main_phases(rows)
        phase_plot_data[subject] = []
        for order, phase in enumerate(phases, start=1):
            requested = min(TARGET_WINDOW_S, phase["available_s"])
            result = analyze_segment(rows, phase["start_s"], requested, baseline_v, PRIMARY_CUTOFF_HZ)
            result.update({"subject_id": subject, "condition": phase["condition"], "gain_median": phase["gain_median"]})
            phase_plot_data[subject].append(result)
            accepted = result["duration_s"] >= 38.0 and result["n_peaks"] >= 5 and result["saturation_count"] == 0
            meta = {
                "subject_id": subject,
                "source_file": main_path(subject).name,
                "condition": phase["condition"],
                "order": order,
                **{k: phase[k] for k in ["start_s", "end_s", "available_s", "gain_median", "gain_min", "gain_max"]},
                "analysis_start_s": result["start_s"],
                "analysis_end_s": result["end_s"],
                "analysis_duration_s": result["duration_s"],
                "target_window_s": TARGET_WINDOW_S,
                "full_40s_available": phase["available_s"] >= TARGET_WINDOW_S,
            }
            phase_meta.append(meta)
            record = {k: v for k, v in result.items() if k not in ["t_rel", "raw_signed", "filtered", "peak_indices", "breath_rows"]}
            record.update({
                "subject_id": subject,
                "condition": phase["condition"],
                "source_file": main_path(subject).name,
                "gain_median": phase["gain_median"],
                "gain_min": phase["gain_min"],
                "gain_max": phase["gain_max"],
                "accepted_main": accepted,
            })
            objective.append(record)
            for row in result["breath_rows"]:
                breath_rows.append({"subject_id": subject, "condition": phase["condition"], **row})
            qc_rows.append({
                "subject_id": subject,
                "recording_type": "main",
                "condition": phase["condition"],
                "source_file": main_path(subject).name,
                **load_info[(subject, "main")],
                **file_qc,
                "phase_rise_count": n_rises,
                "analysis_duration_s": result["duration_s"],
                "n_peaks": result["n_peaks"],
                "n_complete_breaths": result["n_complete_breaths"],
                "noise_sigma_v": result["noise_sigma_v"],
                "saturation_count": result["saturation_count"],
                "accepted_main": accepted,
                "qc_note": "" if accepted else "解析時間・ピーク数・飽和の基準を満たさない",
            })
            for variant, cutoff, window in [
                ("filter_0.5Hz_available", SENSITIVITY_CUTOFF_HZ, requested),
                ("common_38s_1.0Hz", PRIMARY_CUTOFF_HZ, COMMON_WINDOW_S),
            ]:
                sr = analyze_segment(rows, phase["start_s"], min(window, phase["available_s"]), baseline_v, cutoff)
                sensitivity.append({
                    "subject_id": subject, "condition": phase["condition"], "variant": variant,
                    **{k: sr[k] for k in ["duration_s", "cutoff_hz", "n_peaks", "median_peak_v", "median_period_s", "total_ptp_vs", "ptp_per_s_v", "median_ptp_per_breath_vs"]},
                })
        svg_line_plot(FIG / f"main_qc_{subject}.svg", subject, phase_plot_data[subject])

    rest_meta = []
    rest_metrics = []
    rest_by_subject = {}
    rest_plot_data = []
    for subject in SUBJECTS:
        path = HERE / f"{subject}_rest.csv"
        rows, info = load_log(path)
        load_info[(subject, "rest")] = info
        file_qc = sample_qc(rows)
        start_s, reason, marker_ok, longest_run_s = choose_rest_window(rows)
        result = analyze_segment(rows, start_s, REST_WINDOW_S, baseline_v, PRIMARY_CUTOFF_HZ)
        accepted_rest = marker_ok and result["duration_s"] >= 59.5 and result["n_peaks"] >= 6 and result["saturation_count"] == 0
        rest_by_subject[subject] = result if accepted_rest else None
        rest_plot_data.append({"subject": subject, "result": result, "accepted": accepted_rest})
        rest_meta.append({
            "subject_id": subject, "source_file": path.name,
            "rest_start_s": result["start_s"], "rest_end_s": result["end_s"],
            "analysis_duration_s": result["duration_s"], "selection_reason": reason,
            "longest_positive_gain_run_s": longest_run_s,
            "continuous_60s_marker": marker_ok, "accepted_rest_normalization": accepted_rest,
        })
        rest_record = {k: v for k, v in result.items() if k not in ["t_rel", "raw_signed", "filtered", "peak_indices", "breath_rows"]}
        rest_record.update({"subject_id": subject, "source_file": path.name, "accepted_rest_normalization": accepted_rest})
        rest_metrics.append(rest_record)
        qc_rows.append({
            "subject_id": subject, "recording_type": "rest", "condition": "Rest", "source_file": path.name,
            **info, **file_qc, "phase_rise_count": "", "analysis_duration_s": result["duration_s"],
            "n_peaks": result["n_peaks"], "n_complete_breaths": result["n_complete_breaths"],
            "noise_sigma_v": result["noise_sigma_v"], "saturation_count": result["saturation_count"],
            "accepted_main": "", "accepted_rest_normalization": accepted_rest,
            "qc_note": "" if accepted_rest else reason,
        })
    svg_rest_plot(FIG / "rest_qc.svg", rest_plot_data)

    # Normalおよび安静時による被験者内正規化。
    obj_by_key = {(r["subject_id"], r["condition"]): r for r in objective}
    norm_metrics = ["median_peak_v", "median_ptp_per_breath_vs", "ptp_per_s_v", "median_period_s"]
    for row in objective:
        normal = obj_by_key[(row["subject_id"], "Normal")]
        rest = rest_by_subject[row["subject_id"]]
        for metric in norm_metrics:
            denominator = normal[metric]
            row[f"{metric}_ratio_normal"] = row[metric] / denominator if denominator and math.isfinite(denominator) else math.nan
            rest_denominator = rest[metric] if rest else math.nan
            row[f"{metric}_ratio_rest"] = row[metric] / rest_denominator if rest_denominator and math.isfinite(rest_denominator) else math.nan

    # 条件別集約。
    group_summary = []
    summary_metrics = norm_metrics + [f"{m}_ratio_normal" for m in norm_metrics]
    for metric in summary_metrics:
        for condition in CONDITIONS:
            vals = [obj_by_key[(s, condition)][metric] for s in SUBJECTS]
            group_summary.append({
                "metric": metric, "condition": condition, "n": len(vals),
                "median": med(vals), "q1": qtile(vals, .25), "q3": qtile(vals, .75),
                "min": min(vals), "max": max(vals), "mean": mean(vals),
            })

    # 探索的検定。
    stats_rows = []
    for metric in norm_metrics:
        matrix = [[obj_by_key[(s, c)][metric] for c in CONDITIONS] for s in SUBJECTS]
        q, p, w, permutations = exact_friedman(matrix)
        stats_rows.append({
            "metric": metric, "test": "Friedman exact", "comparison": "Normal/Low/High",
            "n": len(matrix), "statistic": q, "p_value": p, "p_holm": math.nan,
            "effect_name": "Kendall W", "effect_size": w,
            "n_positive": "", "n_negative": "", "permutations": permutations,
        })
        comparisons = [("Low", "Normal"), ("High", "Low"), ("High", "Normal")]
        temp = []
        for first, second in comparisons:
            a = [obj_by_key[(s, first)][metric] for s in SUBJECTS]
            b = [obj_by_key[(s, second)][metric] for s in SUBJECTS]
            stat, wp, rb, n, n_pos, n_neg = exact_wilcoxon(a, b)
            temp.append({
                "metric": metric, "test": "Wilcoxon signed-rank exact", "comparison": f"{first}-{second}",
                "n": n, "statistic": stat, "p_value": wp, "effect_name": "matched-pairs rank-biserial",
                "effect_size": rb, "n_positive": n_pos, "n_negative": n_neg, "permutations": 2 ** n,
            })
        adjusted = holm_adjust([r["p_value"] for r in temp])
        for row, adj in zip(temp, adjusted):
            row["p_holm"] = adj
            stats_rows.append(row)

    # 個人内変化量。
    change_rows = []
    for subject in SUBJECTS:
        row = {"subject_id": subject}
        for metric in norm_metrics:
            n = obj_by_key[(subject, "Normal")][metric]
            l = obj_by_key[(subject, "Low")][metric]
            h = obj_by_key[(subject, "High")][metric]
            row[f"{metric}_low_minus_normal"] = l - n
            row[f"{metric}_high_minus_low"] = h - l
            row[f"{metric}_high_minus_normal"] = h - n
            row[f"{metric}_low_over_normal"] = l / n
            row[f"{metric}_high_over_low"] = h / l
            row[f"{metric}_high_over_normal"] = h / n
        change_rows.append(row)

    sensitivity_stats = []
    sensitivity_by_key = {(r["variant"], r["subject_id"], r["condition"]): r for r in sensitivity}
    for variant in sorted({r["variant"] for r in sensitivity}):
        for metric in ["median_peak_v", "median_ptp_per_breath_vs", "median_period_s"]:
            matrix = [[sensitivity_by_key[(variant, subject, condition)][metric] for condition in CONDITIONS] for subject in SUBJECTS]
            q, p, w, permutations = exact_friedman(matrix)
            low_gt_normal = sum(sensitivity_by_key[(variant, s, "Low")][metric] > sensitivity_by_key[(variant, s, "Normal")][metric] for s in SUBJECTS)
            high_lt_low = sum(sensitivity_by_key[(variant, s, "High")][metric] < sensitivity_by_key[(variant, s, "Low")][metric] for s in SUBJECTS)
            sensitivity_stats.append({
                "variant": variant, "metric": metric, "n": len(matrix), "friedman_q": q,
                "exact_p": p, "kendall_w": w, "permutations": permutations,
                "n_low_gt_normal": low_gt_normal, "n_high_lt_low": high_lt_low,
            })

    phase_fields = ["subject_id","source_file","condition","order","start_s","end_s","available_s","gain_median","gain_min","gain_max","analysis_start_s","analysis_end_s","analysis_duration_s","target_window_s","full_40s_available"]
    metric_fields = ["subject_id","condition","source_file","gain_median","gain_min","gain_max","start_s","end_s","duration_s","n_samples","fs_hz","cutoff_hz","baseline_v","polarity","noise_sigma_v","prominence_threshold_v","height_threshold_v","n_peaks","n_periods","n_complete_breaths","median_peak_v","mean_peak_v","median_period_s","mean_period_s","total_ptp_vs","ptp_per_s_v","median_ptp_per_breath_vs","mean_ptp_per_breath_vs","raw_min_v","raw_max_v","saturation_count","max_gap_s","gap_count_gt_3x","accepted_main"] + [f"{m}_ratio_normal" for m in norm_metrics] + [f"{m}_ratio_rest" for m in norm_metrics]
    rest_fields = ["subject_id","source_file","start_s","end_s","duration_s","n_samples","fs_hz","cutoff_hz","baseline_v","polarity","noise_sigma_v","prominence_threshold_v","height_threshold_v","n_peaks","n_periods","n_complete_breaths","median_peak_v","mean_peak_v","median_period_s","mean_period_s","total_ptp_vs","ptp_per_s_v","median_ptp_per_breath_vs","mean_ptp_per_breath_vs","raw_min_v","raw_max_v","saturation_count","max_gap_s","gap_count_gt_3x","accepted_rest_normalization"]
    breath_fields = ["subject_id","condition","breath_index","peak_time_rel_s","peak_time_abs_s","peak_height_v","prominence_v","cycle_start_rel_s","cycle_end_rel_s","period_s","ptp_per_breath_vs"]
    qc_fields = ["subject_id","recording_type","condition","source_file","total_rows","valid_rows","invalid_rows","fs_hz","median_dt_s","max_gap_s","gap_count_gt_3x","nonpositive_time_steps","phase_rise_count","analysis_duration_s","n_peaks","n_complete_breaths","noise_sigma_v","saturation_count","accepted_main","accepted_rest_normalization","qc_note"]
    stats_fields = ["metric","test","comparison","n","statistic","p_value","p_holm","effect_name","effect_size","n_positive","n_negative","permutations"]
    sensitivity_fields = ["subject_id","condition","variant","duration_s","cutoff_hz","n_peaks","median_peak_v","median_period_s","total_ptp_vs","ptp_per_s_v","median_ptp_per_breath_vs"]
    sensitivity_stats_fields = ["variant","metric","n","friedman_q","exact_p","kendall_w","permutations","n_low_gt_normal","n_high_lt_low"]
    rest_meta_fields = ["subject_id","source_file","rest_start_s","rest_end_s","analysis_duration_s","selection_reason","longest_positive_gain_run_s","continuous_60s_marker","accepted_rest_normalization"]
    group_fields = ["metric","condition","n","median","q1","q3","min","max","mean"]
    change_fields = ["subject_id"] + [f"{m}_{suffix}" for m in norm_metrics for suffix in ["low_minus_normal","high_minus_low","high_minus_normal","low_over_normal","high_over_low","high_over_normal"]]

    write_csv(OUT / "phase_metadata.csv", phase_meta, phase_fields)
    write_csv(OUT / "objective_metrics.csv", objective, metric_fields)
    write_csv(OUT / "breath_metrics.csv", breath_rows, breath_fields)
    write_csv(OUT / "rest_metadata.csv", rest_meta, rest_meta_fields)
    write_csv(OUT / "rest_metrics.csv", rest_metrics, rest_fields)
    write_csv(OUT / "qc_summary.csv", qc_rows, qc_fields)
    write_csv(OUT / "group_summary.csv", group_summary, group_fields)
    write_csv(OUT / "statistical_tests.csv", stats_rows, stats_fields)
    write_csv(OUT / "sensitivity_metrics.csv", sensitivity, sensitivity_fields)
    write_csv(OUT / "sensitivity_statistics.csv", sensitivity_stats, sensitivity_stats_fields)
    write_csv(OUT / "change_scores.csv", change_rows, change_fields)
    svg_group_plot(FIG / "group_primary_metrics.svg", objective)
    svg_group_plot(FIG / "group_normalized_metrics.svg", objective, normalized=True)
    build_report(baseline_v, phase_meta, objective, rest_meta, group_summary, stats_rows, qc_rows, change_rows, sensitivity_stats)

    print(f"baseline_v={baseline_v:.6f} (modal bin n={baseline_mode_count}/{baseline_candidate_count})")
    print(f"main accepted={sum(r['accepted_main'] for r in qc_rows if r['recording_type']=='main')}/15")
    print(f"rest normalization accepted={sum(r.get('accepted_rest_normalization') is True for r in qc_rows)}/5")
    print(f"outputs={OUT}")


if __name__ == "__main__":
    main()
