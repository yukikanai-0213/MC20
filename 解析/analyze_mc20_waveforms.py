#!/usr/bin/env python3
"""MC20口腔内圧波形の再現可能な解析（PNG出力のみPillowを使用）。"""

from __future__ import annotations

import csv
import html
import itertools
import math
import statistics
from collections import Counter
from pathlib import Path

from figure_style import (
    ANNOTATION_SIZE,
    AXIS_TITLE_SIZE,
    BORDER,
    CONDITION_COLORS,
    EXCLUDED_COLOR,
    EXPIRATION_COLOR,
    FONT_FAMILY,
    INK,
    INSPIRATION_COLOR,
    LEGEND_SIZE,
    LIGHT,
    MUTED,
    PANEL_TITLE_SIZE,
    RAW,
    SUBJECT_MARKERS,
    TICK_SIZE,
    TITLE_SIZE,
    VALID_COLOR,
    ZERO,
    format_tick,
    linear_ticks,
    marker_svg,
    render_individual_trajectories,
    svg_start,
    svg_to_png,
)


HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
WAVEFORM_OUT = OUT / "waveform"
STATISTICS_OUT = OUT / "statistics"
SENSOR_OUT = OUT / "sensor_device"
REST_OUT = OUT / "rest"
QC_OUT = OUT / "qc"
WAVEFORM_FIG = WAVEFORM_OUT / "figures"
INSPIRATION_FIG = WAVEFORM_OUT / "inspiration" / "figures"
EXPIRATION_FIG = WAVEFORM_OUT / "expiration" / "figures"
SENSOR_FIG = SENSOR_OUT / "figures"
REST_FIG = REST_OUT / "figures"
QC_FIG = QC_OUT / "figures"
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
SENSOR_OUTPUT_MIN_V = 0.33
SENSOR_OUTPUT_MAX_V = 2.97
SENSOR_SENSITIVITY_V_PER_KPA = 0.528
DRIFT_WINDOW_S = 10.0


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


def coefficient_of_variation(values):
    vals = [x for x in values if x is not None and math.isfinite(x)]
    if len(vals) < 2:
        return math.nan
    center = mean(vals)
    if center == 0:
        return math.nan
    return statistics.stdev(vals) / abs(center)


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


def integrate_negative_magnitude(t, y, start_idx=0, end_idx=None):
    return integrate_positive(t, [-x for x in y], start_idx, end_idx)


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
    troughs, trough_prominences, trough_prom_thr, trough_height_thr = detect_peaks(
        t, [-x for x in filtered], fs_hz, noise_sigma
    )
    trough_prominence_by_index = dict(zip(troughs, trough_prominences))
    periods = [t[b] - t[a] for a, b in zip(peaks, peaks[1:])]
    breath_ptp = []
    expiratory_areas = []
    breath_total_areas = []  # 1呼吸あたりの吸気＋呼気の面積（先行研究の「PTP＝吸気面積」を双方向へ拡張）
    paired_expiratory_depths = []
    breath_rows = []
    for sequence, peak_pos in enumerate(range(1, len(peaks) - 1), start=1):
        prev_peak, peak_idx, next_peak = peaks[peak_pos - 1], peaks[peak_pos], peaks[peak_pos + 1]
        left_t = 0.5 * (t[prev_peak] + t[peak_idx])
        right_t = 0.5 * (t[peak_idx] + t[next_peak])
        left_idx = nearest_index(t, left_t)
        right_idx = nearest_index(t, right_t)
        area = integrate_positive(t, filtered, left_idx, right_idx)
        expiratory_area = integrate_negative_magnitude(t, filtered, left_idx, right_idx)
        interval_troughs = [idx for idx in troughs if peak_idx < idx < next_peak]
        trough_idx = min(interval_troughs, key=lambda idx: filtered[idx]) if interval_troughs else None
        expiratory_depth = -filtered[trough_idx] if trough_idx is not None else math.nan
        breath_ptp.append(area)
        expiratory_areas.append(expiratory_area)
        breath_total_areas.append(area + expiratory_area)
        if math.isfinite(expiratory_depth):
            paired_expiratory_depths.append(expiratory_depth)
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
            "expiratory_trough_time_rel_s": t[trough_idx] if trough_idx is not None else math.nan,
            "expiratory_trough_time_abs_s": t_abs[trough_idx] if trough_idx is not None else math.nan,
            "expiratory_depth_v": expiratory_depth,
            "expiratory_prominence_v": trough_prominence_by_index.get(trough_idx, math.nan),
            "expiratory_area_vs": expiratory_area,
            "total_area_vs": area + expiratory_area,
            "paired_bidirectional": trough_idx is not None,
        })
    total_ptp = integrate_positive(t, filtered)
    total_expiratory_area = integrate_negative_magnitude(t, filtered)
    duration = t[-1] - t[0]
    saturation_low_count = sum(r[3] <= 0.34 for r in segment)
    saturation_high_count = sum(r[3] >= 2.96 for r in segment)
    saturation_count = saturation_low_count + saturation_high_count
    dts = [b - a for a, b in zip(t, t[1:]) if b > a]
    median_dt = med(dts)
    peak_values = [filtered[i] for i in peaks]
    trough_depths = [-filtered[i] for i in troughs]
    paired_cycles = sum(
        any(a < trough < b for trough in troughs)
        for a, b in zip(peaks, peaks[1:])
    )
    pairable_cycles = max(0, len(peaks) - 1)
    raw_voltage = [r[3] for r in segment]
    start_values = [v for tt, v in zip(t, raw_voltage) if tt <= DRIFT_WINDOW_S]
    end_values = [v for tt, v in zip(t, raw_voltage) if tt >= duration - DRIFT_WINDOW_S]
    center_start_v = med(start_values)
    center_end_v = med(end_values)
    estimated_center_drift_v = center_end_v - center_start_v
    raw_min_v = min(raw_voltage)
    raw_max_v = max(raw_voltage)
    inspiration_snr = med(peak_values) / noise_sigma if noise_sigma > 0 else math.nan
    expiration_snr = med(trough_depths) / noise_sigma if noise_sigma > 0 else math.nan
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
        "expiratory_prominence_threshold_v": trough_prom_thr,
        "expiratory_height_threshold_v": trough_height_thr,
        "n_peaks": len(peaks),
        "n_expiratory_troughs": len(troughs),
        "n_pairable_cycles": pairable_cycles,
        "n_paired_cycles": paired_cycles,
        "bidirectional_pairing_rate": paired_cycles / pairable_cycles if pairable_cycles else math.nan,
        "n_periods": len(periods),
        "n_complete_breaths": len(breath_ptp),
        "median_peak_v": med(peak_values),
        "mean_peak_v": mean(peak_values),
        "median_expiratory_depth_v": med(trough_depths),
        "mean_expiratory_depth_v": mean(trough_depths),
        "median_paired_expiratory_depth_v": med(paired_expiratory_depths),
        "median_expiratory_area_vs": med(expiratory_areas),
        "mean_expiratory_area_vs": mean(expiratory_areas),
        "median_period_s": med(periods),
        "mean_period_s": mean(periods),
        "total_ptp_vs": total_ptp,
        "ptp_per_s_v": total_ptp / duration if duration > 0 else math.nan,
        "total_expiratory_area_vs": total_expiratory_area,
        "expiratory_area_per_s_v": total_expiratory_area / duration if duration > 0 else math.nan,
        "median_ptp_per_breath_vs": med(breath_ptp),
        "mean_ptp_per_breath_vs": mean(breath_ptp),
        "median_total_area_vs": med(breath_total_areas),
        "mean_total_area_vs": mean(breath_total_areas),
        "median_inspiratory_peak_kpa_nominal": med(peak_values) / SENSOR_SENSITIVITY_V_PER_KPA,
        "median_expiratory_depth_kpa_nominal": med(trough_depths) / SENSOR_SENSITIVITY_V_PER_KPA,
        "median_inspiratory_ptp_kpas_nominal": med(breath_ptp) / SENSOR_SENSITIVITY_V_PER_KPA,
        "median_expiratory_area_kpas_nominal": med(expiratory_areas) / SENSOR_SENSITIVITY_V_PER_KPA,
        "inspiration_peak_snr": inspiration_snr,
        "expiration_trough_snr": expiration_snr,
        "inspiration_peak_cv": coefficient_of_variation(peak_values),
        "expiration_trough_cv": coefficient_of_variation(trough_depths),
        "respiratory_period_cv": coefficient_of_variation(periods),
        "center_start_v": center_start_v,
        "center_end_v": center_end_v,
        "estimated_center_drift_v": estimated_center_drift_v,
        "estimated_center_drift_abs_mv": abs(estimated_center_drift_v) * 1000.0,
        "raw_min_v": raw_min_v,
        "raw_max_v": raw_max_v,
        "raw_span_v": raw_max_v - raw_min_v,
        "lower_headroom_v": raw_min_v - SENSOR_OUTPUT_MIN_V,
        "upper_headroom_v": SENSOR_OUTPUT_MAX_V - raw_max_v,
        "minimum_headroom_v": min(raw_min_v - SENSOR_OUTPUT_MIN_V, SENSOR_OUTPUT_MAX_V - raw_max_v),
        "used_sensor_output_span_pct": 100.0 * (raw_max_v - raw_min_v) / (SENSOR_OUTPUT_MAX_V - SENSOR_OUTPUT_MIN_V),
        "saturation_low_count": saturation_low_count,
        "saturation_high_count": saturation_high_count,
        "saturation_count": saturation_count,
        "bidirectional_detected": len(peaks) >= 5 and len(troughs) >= 5 and paired_cycles >= 5 and saturation_count == 0,
        "max_gap_s": max(dts),
        "gap_count_gt_3x": sum(x > 3 * median_dt for x in dts),
        "t_rel": t,
        "raw_signed": raw_signed,
        "filtered": filtered,
        "peak_indices": peaks,
        "trough_indices": troughs,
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
    width, height = 1200, 800
    left, right, top = 105, 30, 66
    panel_h, gap = 205, 38
    usable_w = width - left - right
    max_abs = max(max(abs(x) for x in r["filtered"]) for r in phase_results)
    max_abs = max(max_abs, 0.01) * 1.08
    title = f"{subject}：主試行波形の品質確認"
    parts = svg_start(width, height, title, "Normal、Low、Highの40秒呼吸波形。灰色が未平滑化波形、色線が平滑化波形、上向き三角が吸気ピーク、ひし形が呼気ピーク。")
    parts.append(f'<text x="{left}" y="31" font-size="{TITLE_SIZE}" font-weight="bold" fill="{INK}">{html.escape(title)}</text>')
    parts.append(f'<line x1="850" y1="26" x2="875" y2="26" stroke="{RAW}" stroke-width="1.5"/><text x="882" y="31" font-size="{LEGEND_SIZE}" fill="{INK}">未平滑化</text>')
    parts.append(marker_svg("triangle", 965, 26, INSPIRATION_COLOR, size=4.5))
    parts.append(f'<text x="977" y="31" font-size="{LEGEND_SIZE}" fill="{INK}">吸気</text>')
    parts.append(marker_svg("diamond", 1055, 26, EXPIRATION_COLOR, size=4.5))
    parts.append(f'<text x="1067" y="31" font-size="{LEGEND_SIZE}" fill="{INK}">呼気</text>')
    for panel, result in enumerate(phase_results):
        y_top = top + panel * (panel_h + gap)
        y_mid = y_top + panel_h / 2
        x_max = max(TARGET_WINDOW_S, result["duration_s"])
        def xp(x): return left + usable_w * x / x_max
        def yp(y): return y_mid - (panel_h * 0.43) * y / max_abs
        parts.append(f'<line x1="{left}" y1="{y_top}" x2="{left}" y2="{y_top+panel_h}" stroke="{INK}"/>')
        parts.append(f'<line x1="{left}" y1="{y_top+panel_h}" x2="{left+usable_w}" y2="{y_top+panel_h}" stroke="{INK}"/>')
        parts.append(f'<line x1="{left}" y1="{y_mid}" x2="{left+usable_w}" y2="{y_mid}" stroke="{ZERO}" stroke-dasharray="6,5"/>')
        for sec in range(0, 41, 10):
            x = xp(sec)
            parts.append(f'<line x1="{x:.1f}" y1="{y_top+panel_h}" x2="{x:.1f}" y2="{y_top+panel_h+5}" stroke="{INK}"/>')
            parts.append(f'<text x="{x:.1f}" y="{y_top+panel_h+21}" text-anchor="middle" font-size="{TICK_SIZE}" fill="{INK}">{sec}</text>')
        for value in (-max_abs, 0.0, max_abs):
            y = yp(value)
            parts.append(f'<line x1="{left-5}" y1="{y:.1f}" x2="{left}" y2="{y:.1f}" stroke="{INK}"/>')
            parts.append(f'<text x="{left-9}" y="{y+4:.1f}" text-anchor="end" font-size="{TICK_SIZE}" fill="{INK}">{format_tick(value)}</text>')
        step = max(1, len(result["t_rel"]) // 1800)
        raw_points = " ".join(f"{xp(result['t_rel'][i]):.1f},{yp(result['raw_signed'][i]):.1f}" for i in range(0, len(result["t_rel"]), step))
        filt_points = " ".join(f"{xp(result['t_rel'][i]):.1f},{yp(result['filtered'][i]):.1f}" for i in range(0, len(result["t_rel"]), step))
        parts.append(f'<polyline points="{raw_points}" fill="none" stroke="{RAW}" stroke-width="1"/>')
        parts.append(f'<polyline points="{filt_points}" fill="none" stroke="{CONDITION_COLORS[result["condition"]]}" stroke-width="2.2"/>')
        for idx in result["peak_indices"]:
            parts.append(marker_svg("triangle", xp(result["t_rel"][idx]), yp(result["filtered"][idx]), INSPIRATION_COLOR, size=4.2))
        for idx in result["trough_indices"]:
            parts.append(marker_svg("diamond", xp(result["t_rel"][idx]), yp(result["filtered"][idx]), EXPIRATION_COLOR, size=4.2))
        label = f"{result['condition']}（K = {result['gain_median']:.0f}）｜吸気 {result['n_peaks']}回｜呼気 {result['n_expiratory_troughs']}回｜呼吸周期中央値 {result['median_period_s']:.2f} s"
        parts.append(f'<text x="{left+9}" y="{y_top+20}" font-size="{ANNOTATION_SIZE}" fill="{INK}">{html.escape(label)}</text>')
    parts.append(f'<text transform="translate(26 {height/2}) rotate(-90)" text-anchor="middle" font-size="{AXIS_TITLE_SIZE}" fill="{INK}">補正センサ出力（V、吸気＋）</text>')
    parts.append(f'<text x="{left+usable_w/2}" y="{height-8}" text-anchor="middle" font-size="{AXIS_TITLE_SIZE}" fill="{INK}">条件開始からの時間（s）</text>')
    parts.append('</svg>')
    path.write_text("\n".join(parts), encoding="utf-8")
    svg_to_png(path)


def svg_sensor_bidirectional_plot(path, result):
    width, height = 1200, 545
    left, right, top, bottom = 105, 35, 92, 70
    plot_w, plot_h = width - left - right, height - top - bottom
    t = result["t_rel"]
    raw_signal = result["raw_signed"]
    filtered_signal = result["filtered"]
    max_abs = max(max(abs(x) for x in filtered_signal), 0.03) * 1.12
    x_max = max(TARGET_WINDOW_S, result["duration_s"])

    def xp(x):
        return left + plot_w * x / x_max

    def yp(y):
        return top + plot_h / 2 - (plot_h * 0.45) * y / max_abs

    title = f"呼吸圧波形の双方向検出（{result['subject_id']}, {result['condition']}）"
    parts = svg_start(width, height, title, "灰色が未平滑化波形、黒線が平滑化波形。上向き三角が吸気ピーク、下向きマーカーが呼気ピーク。")
    parts.append(f'<text x="{left}" y="31" font-size="{TITLE_SIZE}" font-weight="bold" fill="{INK}">{html.escape(title)}</text>')
    parts.append(f'<line x1="{left}" y1="57" x2="{left+25}" y2="57" stroke="{RAW}" stroke-width="1.5"/><text x="{left+32}" y="62" font-size="{LEGEND_SIZE}" fill="{INK}">未平滑化</text>')
    parts.append(f'<line x1="{left+132}" y1="57" x2="{left+157}" y2="57" stroke="{INK}" stroke-width="2.2"/><text x="{left+164}" y="62" font-size="{LEGEND_SIZE}" fill="{INK}">平滑化</text>')
    parts.append(marker_svg("triangle", left+275, 57, INSPIRATION_COLOR, size=4.6))
    parts.append(f'<text x="{left+287}" y="62" font-size="{LEGEND_SIZE}" fill="{INK}">吸気ピーク</text>')
    parts.append(marker_svg("diamond", left+400, 57, EXPIRATION_COLOR, size=4.6))
    parts.append(f'<text x="{left+412}" y="62" font-size="{LEGEND_SIZE}" fill="{INK}">呼気ピーク</text>')
    parts.append(f'<line x1="{left}" y1="{top}" x2="{left}" y2="{top+plot_h}" stroke="{INK}" stroke-width="1.2"/>')
    parts.append(f'<line x1="{left}" y1="{top+plot_h}" x2="{left+plot_w}" y2="{top+plot_h}" stroke="{INK}" stroke-width="1.2"/>')
    for sec in range(0, 41, 5):
        x = xp(sec)
        parts.append(f'<line x1="{x:.1f}" y1="{top+plot_h}" x2="{x:.1f}" y2="{top+plot_h+5}" stroke="{INK}"/>')
        parts.append(f'<text x="{x:.1f}" y="{top+plot_h+22}" text-anchor="middle" font-size="{TICK_SIZE}" fill="{INK}">{sec}</text>')
    for fraction in [-1.0, -0.5, 0.0, 0.5, 1.0]:
        value = fraction * max_abs
        y = yp(value)
        if fraction == 0:
            parts.append(f'<line x1="{left}" y1="{y:.1f}" x2="{left+plot_w}" y2="{y:.1f}" stroke="{ZERO}" stroke-dasharray="6,5"/>')
        parts.append(f'<line x1="{left-5}" y1="{y:.1f}" x2="{left}" y2="{y:.1f}" stroke="{INK}"/>')
        parts.append(f'<text x="{left-9}" y="{y+4:.1f}" text-anchor="end" font-size="{TICK_SIZE}" fill="{INK}">{format_tick(value)}</text>')
    step = max(1, len(t) // 2200)
    raw_points = " ".join(f"{xp(t[i]):.1f},{yp(raw_signal[i]):.1f}" for i in range(0, len(t), step))
    filt_points = " ".join(f"{xp(t[i]):.1f},{yp(filtered_signal[i]):.1f}" for i in range(0, len(t), step))
    parts.append(f'<polyline points="{raw_points}" fill="none" stroke="{RAW}" stroke-width="1"/>')
    parts.append(f'<polyline points="{filt_points}" fill="none" stroke="{INK}" stroke-width="2.2"/>')
    for idx in result["peak_indices"]:
        parts.append(marker_svg("triangle", xp(t[idx]), yp(filtered_signal[idx]), INSPIRATION_COLOR, size=4.6))
    for idx in result["trough_indices"]:
        parts.append(marker_svg("diamond", xp(t[idx]), yp(filtered_signal[idx]), EXPIRATION_COLOR, size=4.6))
    parts.extend([
        f'<text x="{left+plot_w/2}" y="{height-16}" text-anchor="middle" font-size="{AXIS_TITLE_SIZE}" fill="{INK}">条件開始からの時間（s）</text>',
        f'<text transform="translate(26 {top+plot_h/2}) rotate(-90)" text-anchor="middle" font-size="{AXIS_TITLE_SIZE}" fill="{INK}">補正センサ出力（V、吸気＋）</text>',
        f'<text x="{left+15}" y="{top+25}" font-size="{ANNOTATION_SIZE}" fill="{INK}">吸気 {result["n_peaks"]}回｜呼気 {result["n_expiratory_troughs"]}回｜対応率 {100*result["bidirectional_pairing_rate"]:.1f}%</text>',
        '</svg>',
    ])
    path.write_text("\n".join(parts), encoding="utf-8")
    svg_to_png(path)


def svg_sensor_performance_summary(path, sensor_rows):
    width, height = 1260, 650
    title = "センサデバイス性能（5名×3条件）"
    parts = svg_start(width, height, title, "全15フェーズのピーク対ノイズ比、生電圧範囲、前後10秒の中央値差。色は吸気と呼気、形は条件を表す。")
    parts.append(f'<text x="35" y="31" font-size="{TITLE_SIZE}" font-weight="bold" fill="{INK}">{title}</text>')
    condition_shapes = {"Normal": "circle", "Low": "square", "High": "triangle"}
    parts.append(marker_svg("circle", 650, 27, INSPIRATION_COLOR, size=4.5))
    parts.append(f'<text x="662" y="32" font-size="{LEGEND_SIZE}" fill="{INK}">吸気</text>')
    parts.append(marker_svg("circle", 718, 27, EXPIRATION_COLOR, size=4.5))
    parts.append(f'<text x="730" y="32" font-size="{LEGEND_SIZE}" fill="{INK}">呼気</text>')
    for idx, condition in enumerate(CONDITIONS):
        x = 805 + idx * 105
        parts.append(marker_svg(condition_shapes[condition], x, 27, INK, size=4.5))
        parts.append(f'<text x="{x+12}" y="32" font-size="{LEGEND_SIZE}" fill="{INK}">{condition}</text>')

    panel_y, panel_h, panel_w, gap = 72, 515, 375, 35
    panel_xs = [35, 445, 855]
    subject_centers = [1, 4, 7, 10, 13]

    def draw_axes(x0, ymin, ymax, ylabel, title_text, zero_reference=None, custom_ticks=None):
        plot_left, plot_right = x0 + 62, x0 + panel_w - 15
        plot_top, plot_bottom = panel_y + 52, panel_y + panel_h - 62
        parts.append(f'<line x1="{plot_left}" y1="{plot_top}" x2="{plot_left}" y2="{plot_bottom}" stroke="{INK}" stroke-width="1.2"/>')
        parts.append(f'<line x1="{plot_left}" y1="{plot_bottom}" x2="{plot_right}" y2="{plot_bottom}" stroke="{INK}" stroke-width="1.2"/>')
        parts.append(f'<text x="{x0}" y="{panel_y+19}" font-size="{PANEL_TITLE_SIZE}" font-weight="bold" fill="{INK}">{chr(ord("a")+panel_xs.index(x0))}</text>')
        parts.append(f'<text x="{x0+24}" y="{panel_y+19}" font-size="{PANEL_TITLE_SIZE}" fill="{INK}">{title_text}</text>')
        def yp(value): return plot_bottom - (plot_bottom - plot_top) * (value - ymin) / (ymax - ymin)
        ticks = custom_ticks if custom_ticks is not None else linear_ticks(ymin, ymax, 5)
        for value in ticks:
            y = yp(value)
            parts.append(f'<line x1="{plot_left-5}" y1="{y:.1f}" x2="{plot_left}" y2="{y:.1f}" stroke="{INK}"/>')
            tick_label = f"{value:.2f}" if custom_ticks is not None else format_tick(value)
            parts.append(f'<text x="{plot_left-9}" y="{y+4:.1f}" text-anchor="end" font-size="{TICK_SIZE}" fill="{INK}">{tick_label}</text>')
        if zero_reference is not None and ymin <= zero_reference <= ymax:
            y = yp(zero_reference)
            parts.append(f'<line x1="{plot_left}" y1="{y:.1f}" x2="{plot_right}" y2="{y:.1f}" stroke="{ZERO}" stroke-dasharray="6,5"/>')
        for subject_index, center_index in enumerate(subject_centers):
            x = plot_left + center_index * (plot_right - plot_left) / 14
            parts.append(f'<line x1="{x:.1f}" y1="{plot_bottom}" x2="{x:.1f}" y2="{plot_bottom+5}" stroke="{INK}"/>')
            parts.append(f'<text x="{x:.1f}" y="{plot_bottom+23}" text-anchor="middle" font-size="{TICK_SIZE}" fill="{INK}">sub{subject_index+1:02d}</text>')
        parts.append(f'<text transform="translate({x0+17} {(plot_top+plot_bottom)/2:.1f}) rotate(-90)" text-anchor="middle" font-size="{AXIS_TITLE_SIZE}" fill="{INK}">{ylabel}</text>')
        parts.append(f'<text x="{(plot_left+plot_right)/2:.1f}" y="{panel_y+panel_h-10}" text-anchor="middle" font-size="{AXIS_TITLE_SIZE}" fill="{INK}">参加者</text>')
        return plot_left, plot_right, plot_top, plot_bottom, yp

    snr_max = max(max(r["inspiration_peak_snr"], r["expiration_trough_snr"]) for r in sensor_rows) * 1.12
    pl, pr, pt, pb, snr_y = draw_axes(panel_xs[0], 0, snr_max, "ピーク／ノイズ比（無次元）", "ピーク対ノイズ比")
    for i, row in enumerate(sensor_rows):
        x = pl + i * (pr - pl) / 14
        yi, ye = snr_y(row["inspiration_peak_snr"]), snr_y(row["expiration_trough_snr"])
        shape = condition_shapes[row["condition"]]
        parts.append(f'<line x1="{x:.1f}" y1="{yi:.1f}" x2="{x:.1f}" y2="{ye:.1f}" stroke="{LIGHT}"/>')
        parts.append(marker_svg(shape, x-3, yi, INSPIRATION_COLOR, size=4.0))
        parts.append(marker_svg(shape, x+3, ye, EXPIRATION_COLOR, size=4.0))

    voltage_min, voltage_max = 0.25, 3.05
    pl, pr, pt, pb, voltage_y = draw_axes(panel_xs[1], voltage_min, voltage_max, "センサ生電圧（V）", "観測電圧範囲", custom_ticks=[SENSOR_OUTPUT_MIN_V, 1.65, SENSOR_OUTPUT_MAX_V])
    for bound in (SENSOR_OUTPUT_MIN_V, SENSOR_OUTPUT_MAX_V):
        y = voltage_y(bound)
        parts.append(f'<line x1="{pl}" y1="{y:.1f}" x2="{pr}" y2="{y:.1f}" stroke="{ZERO}" stroke-dasharray="6,5"/>')
    for i, row in enumerate(sensor_rows):
        x = pl + i * (pr - pl) / 14
        y1, y2 = voltage_y(row["raw_min_v"]), voltage_y(row["raw_max_v"])
        parts.append(f'<line x1="{x:.1f}" y1="{y1:.1f}" x2="{x:.1f}" y2="{y2:.1f}" stroke="{VALID_COLOR}" stroke-width="3"/>')
        parts.append(marker_svg(condition_shapes[row["condition"]], x, (y1+y2)/2, VALID_COLOR, size=3.7))

    drift_max = max(max(abs(r["estimated_center_drift_v"] * 1000) for r in sensor_rows) * 1.15, 5.0)
    pl, pr, pt, pb, drift_y = draw_axes(panel_xs[2], -drift_max, drift_max, "中央値差（mV）", "前後10秒の波形中心差", zero_reference=0)
    for i, row in enumerate(sensor_rows):
        x = pl + i * (pr - pl) / 14
        parts.append(marker_svg(condition_shapes[row["condition"]], x, drift_y(row["estimated_center_drift_v"] * 1000), INK, size=4.3))

    parts.append(f'<text x="35" y="625" font-size="{ANNOTATION_SIZE}" fill="{MUTED}">波形中心差は参加者の呼吸変動を含む参考値であり、センサ単体のゼロ点ドリフトではない。</text>')
    parts.append('</svg>')
    path.write_text("\n".join(parts), encoding="utf-8")
    svg_to_png(path)


def svg_group_plot(path, objective_rows, normalized=False, direction="inspiration"):
    by_key = {(r["subject_id"], r["condition"]): r for r in objective_rows}
    if direction == "expiration" and normalized:
        definitions = [
            ("median_expiratory_depth_v_ratio_normal", "呼気ピーク深さ", "Normal比（無次元）"),
            ("median_expiratory_area_vs_ratio_normal", "1呼吸当たり呼気面積", "Normal比（無次元）"),
            ("median_period_s_ratio_normal", "呼吸周期", "Normal比（無次元）"),
        ]
        figure_title = "呼気波形指標の個人内変化（Normal基準）"
    elif direction == "expiration":
        definitions = [
            ("median_expiratory_depth_v", "呼気ピーク深さ", "中央値（V）"),
            ("median_expiratory_area_vs", "1呼吸当たり呼気面積", "中央値（V·s）"),
            ("median_period_s", "呼吸周期", "中央値（s）"),
        ]
        figure_title = "呼気波形指標の個人内変化"
    elif normalized:
        definitions = [
            ("median_peak_v_ratio_normal", "吸気ピーク", "Normal比（無次元）"),
            ("median_ptp_per_breath_vs_ratio_normal", "1呼吸当たり吸気PTP", "Normal比（無次元）"),
            ("median_period_s_ratio_normal", "呼吸周期", "Normal比（無次元）"),
        ]
        figure_title = "呼吸波形指標の個人内変化（Normal基準）"
    else:
        definitions = [
            ("median_peak_v", "吸気ピーク", "中央値（V）"),
            ("median_ptp_per_breath_vs", "1呼吸当たり吸気PTP", "中央値（V·s）"),
            ("median_period_s", "呼吸周期", "中央値（s）"),
        ]
        figure_title = "呼吸波形指標の個人内変化"
    panels = []
    for metric, title, ylabel in definitions:
        panels.append({
            "title": title,
            "ylabel": ylabel,
            "values": [[by_key[(subject, condition)][metric] for condition in CONDITIONS] for subject in SUBJECTS],
            "reference": 1.0 if normalized else None,
        })
    render_individual_trajectories(path, SUBJECTS, CONDITIONS, panels, figure_title, normalized=normalized)


def svg_bidirectional_normalized_plot(path, objective_rows):
    """吸気と呼気の変化方向を同一尺度で比較する補助図。"""
    by_key = {(r["subject_id"], r["condition"]): r for r in objective_rows}
    definitions = [
        ("mean_peak_v_ratio_normal", "吸気ピーク平均"),
        ("mean_expiratory_depth_v_ratio_normal", "呼気ピーク深さ平均"),
        ("mean_total_area_vs_ratio_normal", "面積平均／呼吸"),
    ]
    panels = [
        {
            "title": title,
            "ylabel": "Normal比（無次元）",
            "values": [[by_key[(subject, condition)][metric] for condition in CONDITIONS] for subject in SUBJECTS],
            "reference": 1.0,
        }
        for metric, title in definitions
    ]
    render_individual_trajectories(
        path,
        SUBJECTS,
        CONDITIONS,
        panels,
        "吸気・呼気指標の個人内変化（Normal基準）",
        normalized=True,
    )


def svg_rest_plot(path, rest_plot_data):
    width, height = 1200, 965
    left, right, top = 105, 30, 58
    panel_h, gap = 150, 32
    usable_w = width - left - right
    title = "安静時波形の品質確認（選択した60 s区間）"
    parts = svg_start(width, height, title, "鼻をつまんだ安静呼吸の60秒波形。上向き三角が吸気ピーク、ひし形が呼気ピーク。sub04は正規化から除外。")
    parts.append(f'<text x="{left}" y="31" font-size="{TITLE_SIZE}" font-weight="bold" fill="{INK}">{title}</text>')
    for panel, item in enumerate(rest_plot_data):
        result = item["result"]
        y_top = top + panel * (panel_h + gap)
        y_mid = y_top + panel_h / 2
        max_abs = max(max(abs(x) for x in result["filtered"]), 0.003) * 1.08
        def xp(x): return left + usable_w * x / REST_WINDOW_S
        def yp(y): return y_mid - (panel_h * 0.40) * y / max_abs
        color = VALID_COLOR if item["accepted"] else EXCLUDED_COLOR
        parts.append(f'<line x1="{left}" y1="{y_top}" x2="{left}" y2="{y_top+panel_h}" stroke="{INK}"/>')
        parts.append(f'<line x1="{left}" y1="{y_top+panel_h}" x2="{left+usable_w}" y2="{y_top+panel_h}" stroke="{INK}"/>')
        parts.append(f'<line x1="{left}" y1="{y_mid}" x2="{left+usable_w}" y2="{y_mid}" stroke="{ZERO}" stroke-dasharray="6,5"/>')
        for sec in range(0, 61, 10):
            x = xp(sec)
            parts.append(f'<line x1="{x:.1f}" y1="{y_top+panel_h}" x2="{x:.1f}" y2="{y_top+panel_h+5}" stroke="{INK}"/>')
            parts.append(f'<text x="{x:.1f}" y="{y_top+panel_h+21}" text-anchor="middle" font-size="{TICK_SIZE}" fill="{INK}">{sec}</text>')
        for value in (-max_abs, 0.0, max_abs):
            y = yp(value)
            parts.append(f'<line x1="{left-5}" y1="{y:.1f}" x2="{left}" y2="{y:.1f}" stroke="{INK}"/>')
            parts.append(f'<text x="{left-9}" y="{y+4:.1f}" text-anchor="end" font-size="{TICK_SIZE}" fill="{INK}">{format_tick(value)}</text>')
        step = max(1, len(result["t_rel"]) // 1800)
        points = " ".join(f"{xp(result['t_rel'][i]):.1f},{yp(result['filtered'][i]):.1f}" for i in range(0, len(result["t_rel"]), step))
        parts.append(f'<polyline points="{points}" fill="none" stroke="{color}" stroke-width="2.2"/>')
        for idx in result["peak_indices"]:
            parts.append(marker_svg("triangle", xp(result["t_rel"][idx]), yp(result["filtered"][idx]), INSPIRATION_COLOR, size=3.8))
        for idx in result["trough_indices"]:
            parts.append(marker_svg("diamond", xp(result["t_rel"][idx]), yp(result["filtered"][idx]), EXPIRATION_COLOR, size=3.8))
        status = "採用" if item["accepted"] else "除外"
        label = f"{item['subject']}｜吸気 {result['n_peaks']}回｜呼気 {result['n_expiratory_troughs']}回｜呼吸周期中央値 {result['median_period_s']:.2f} s｜安静時正規化：{status}"
        parts.append(f'<text x="{left+9}" y="{y_top+19}" font-size="{ANNOTATION_SIZE}" fill="{INK}">{html.escape(label)}</text>')
    parts.append(f'<text transform="translate(26 {height/2}) rotate(-90)" text-anchor="middle" font-size="{AXIS_TITLE_SIZE}" fill="{INK}">補正センサ出力（V、吸気＋）</text>')
    parts.append(f'<text x="{left+usable_w/2}" y="{height-8}" text-anchor="middle" font-size="{AXIS_TITLE_SIZE}" fill="{INK}">選択区間開始からの時間（s）</text>')
    parts.append('</svg>')
    path.write_text("\n".join(parts), encoding="utf-8")
    svg_to_png(path)


def build_sensor_device_report(baseline_v, sensor_rows, representative):
    bidirectional_n = sum(r["bidirectional_detected"] for r in sensor_rows)
    total_inspiration = sum(r["n_peaks"] for r in sensor_rows)
    total_expiration = sum(r["n_expiratory_troughs"] for r in sensor_rows)
    total_pairable = sum(r["n_pairable_cycles"] for r in sensor_rows)
    total_paired = sum(r["n_paired_cycles"] for r in sensor_rows)
    weighted_pairing = total_paired / total_pairable if total_pairable else math.nan
    insp_snr = [r["inspiration_peak_snr"] for r in sensor_rows]
    exp_snr = [r["expiration_trough_snr"] for r in sensor_rows]
    drift_abs = [r["estimated_center_drift_abs_mv"] for r in sensor_rows]
    insp_cv = [r["inspiration_peak_cv"] for r in sensor_rows]
    exp_cv = [r["expiration_trough_cv"] for r in sensor_rows]
    raw_min = min(r["raw_min_v"] for r in sensor_rows)
    raw_max = max(r["raw_max_v"] for r in sensor_rows)
    min_headroom = min(r["minimum_headroom_v"] for r in sensor_rows)
    saturation_total = sum(r["saturation_count"] for r in sensor_rows)
    max_gap = max(r["max_gap_s"] for r in sensor_rows)
    fs_values = [r["fs_hz"] for r in sensor_rows]

    lines = [
        "# MC20 センサデバイス性能解析",
        "",
        "## 対象範囲",
        "",
        "本解析は、マウスピース・空気圧回路・差圧センサ・DAQに記録された生電圧までをセンサデバイスとして評価する。`算出角度`、LabVIEWのゲイン処理、UnityおよびHMD表示は対象外とする。",
        "",
        "## 結論",
        "",
        f"- 全5名・15条件のうち `{bidirectional_n}/15区間` で、吸気ピークと呼気ピークをそれぞれ5回以上検出し、少なくとも5呼吸で吸気―呼気の対応を確認した。",
        f"- 合計で吸気ピーク `{total_inspiration}` 個、呼気ピーク `{total_expiration}` 個を検出した。連続する吸気間 `{total_pairable}` 区間のうち `{total_paired}` 区間に呼気ピークがあり、対応率は `{100*weighted_pairing:.1f}%` だった。",
        f"- 吸気ピーク／ノイズ比は `{min(insp_snr):.1f}～{max(insp_snr):.1f}`、呼気ピーク／ノイズ比は `{min(exp_snr):.1f}～{max(exp_snr):.1f}` だった。両方向ともノイズより十分大きい周期信号として検出された。",
        f"- 生電圧は全主試行を通じて `{raw_min:.4f}～{raw_max:.4f} V` であり、センサ公称出力範囲 `0.33～2.97 V` 内だった。飽和判定は合計 `{saturation_total}` サンプル、最小ヘッドルームは `{min_headroom:.3f} V` だった。",
        f"- 記録周波数は `{min(fs_values):.2f}～{max(fs_values):.2f} Hz`、解析窓内の最大サンプル間隔は `{max_gap*1000:.1f} ms` だった。",
        f"- 前後10秒の生電圧中央値差の絶対値は中央値 `{med(drift_abs):.1f} mV`、最大 `{max(drift_abs):.1f} mV` だった。ただし、これは無圧記録ではなく呼吸中の中央値なので、センサだけのゼロ点ドリフトではなく呼吸様式の変化も含む。",
        "",
        "以上より、現有データからは、新しい差圧センサデバイスが主試行全区間で吸気と呼気の両方向を、飽和せず、ノイズから分離可能な波形として記録できたと判断する。",
        "",
        "## 指標の定義",
        "",
        f"- 共通ゼロ圧基準は `{baseline_v:.4f} V`。`基準電圧－生電圧` を吸気正方向とした。",
        f"- 公称圧力換算はHoneywell SSCDRRN025MDAA3の感度 `{SENSOR_SENSITIVITY_V_PER_KPA:.3f} V/kPa` を用いた。個別の無圧校正値がないため、換算値は校正済み絶対圧ではない。",
        "- 呼気ピークは、吸気正方向波形を反転して吸気と同じノイズ適応型基準で検出した谷である。",
        "- 吸気―呼気対応率は、連続する吸気ピークの間に検出呼気ピークが1個以上ある区間の割合である。",
        f"- 推定中心変化は、各40秒区間の最初と最後の `{DRIFT_WINDOW_S:.0f}秒` における生電圧中央値の差である。真のゼロ点ドリフトとは区別する。",
        "- 呼吸間CVは自然な呼吸の変動、姿勢、リーク、センサ変動を合わせた値であり、センサ単体の再現性ではない。",
        "",
        "## 参加者・条件別結果",
        "",
        "| 参加者 | 条件 | 吸気数 | 呼気数 | 対応率 | 吸気ピーク | 呼気ピーク | 吸気SNR | 呼気SNR | 中心差 | 吸気CV | 呼気CV | 飽和 |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for row in sensor_rows:
        lines.append(
            f"| {row['subject_id']} | {row['condition']} | {row['n_peaks']} | {row['n_expiratory_troughs']} | "
            f"{100*row['bidirectional_pairing_rate']:.1f}% | {row['median_inspiratory_peak_kpa_nominal']:.3f} kPa | "
            f"{row['median_expiratory_depth_kpa_nominal']:.3f} kPa | {row['inspiration_peak_snr']:.1f} | "
            f"{row['expiration_trough_snr']:.1f} | {row['estimated_center_drift_v']*1000:+.1f} mV | "
            f"{100*row['inspiration_peak_cv']:.1f}% | {100*row['expiration_trough_cv']:.1f}% | {row['saturation_count']} |"
        )
    lines.extend([
        "",
        "呼吸間変動の参加者・条件中央値は、吸気ピークCV "
        f"`{100*med(insp_cv):.1f}%`、呼気ピークCV `{100*med(exp_cv):.1f}%` だった。これは計測波形の反復性を表す記述値であり、既知の同一圧力を繰り返し入力したセンサ校正値ではない。",
        "",
        "## 代表波形",
        "",
        f"代表波形には `{representative['subject_id']} {representative['condition']}` を用いた。全15区間のうち、吸気・呼気の小さい方のSNRが中央値に最も近い区間を機械的に選び、見栄えによる恣意的選択を避けた。`figures/sensor_bidirectional_representative.svg` では橙色の三角が吸気ピーク、青色のひし形が呼気ピークである。縦軸は校正済み絶対圧と誤解されないよう、実測に基づく補正センサ出力（V）とした。",
        "",
        "## 現有データから証明できないこと",
        "",
        "- 既知圧力を入力したときの絶対精度・直線性・ヒステリシス",
        "- 無圧状態だけを連続記録した真のゼロ点ドリフト",
        "- 配管単体の定量的リーク率",
        "- センサ単体の1 ms応答や空気圧回路全体の応答時間の実測",
        "",
        "これらは追加のベンチ試験がない限り、公称仕様または未確認事項として扱う。",
        "",
        "## 出力ファイル",
        "",
        "- `sensor_device_metrics.csv`: 参加者×条件のセンサ性能指標",
        "- `sensor_breath_pairs.csv`: 1呼吸ごとの吸気・呼気対応",
        "- `figures/sensor_bidirectional_representative.svg`: 吸気・呼気の代表波形",
        "- `figures/sensor_device_performance.svg`: 全15区間の性能要約",
    ])
    (SENSOR_OUT / "sensor_device_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def build_report(baseline_v, phase_meta, objective, rest_meta, group_summary, stats_rows, qc_rows, change_rows, sensitivity_stats, sensor_rows):
    primary_metrics = [
        "median_peak_v",
        "median_ptp_per_breath_vs",
        "median_expiratory_depth_v",
        "median_expiratory_area_vs",
        "median_period_s",
    ]
    labels = {
        "median_peak_v": "吸気ピーク中央値 (V)",
        "median_ptp_per_breath_vs": "1呼吸当たり吸気PTP中央値 (V·s)",
        "median_expiratory_depth_v": "呼気ピーク深さ中央値 (V)",
        "median_expiratory_area_vs": "1呼吸当たり呼気面積中央値 (V·s)",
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
    exp_peak_low_normal_changes = []
    exp_peak_high_low_changes = []
    exp_peak_high_normal_changes = []
    exp_area_low_normal_changes = []
    exp_area_high_low_changes = []
    exp_area_high_normal_changes = []
    expiration_table = [
        "| 参加者 | 呼気ピーク Low対Normal | 呼気ピーク High対Low | 呼気面積 Low対Normal | 呼気面積 High対Low | 波形上のパターン |",
        "|---|---:|---:|---:|---:|---|",
    ]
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
        exp_peak_ln = percent_change(low["median_expiratory_depth_v"], normal["median_expiratory_depth_v"])
        exp_peak_hl = percent_change(high["median_expiratory_depth_v"], low["median_expiratory_depth_v"])
        exp_area_ln = percent_change(low["median_expiratory_area_vs"], normal["median_expiratory_area_vs"])
        exp_area_hl = percent_change(high["median_expiratory_area_vs"], low["median_expiratory_area_vs"])
        exp_peak_low_normal_changes.append(exp_peak_ln)
        exp_peak_high_low_changes.append(exp_peak_hl)
        exp_peak_high_normal_changes.append(percent_change(high["median_expiratory_depth_v"], normal["median_expiratory_depth_v"]))
        exp_area_low_normal_changes.append(exp_area_ln)
        exp_area_high_low_changes.append(exp_area_hl)
        exp_area_high_normal_changes.append(percent_change(high["median_expiratory_area_vs"], normal["median_expiratory_area_vs"]))
        if peak_ln > 0 and ptp_ln > 0 and peak_hl < 0 and ptp_hl < 0:
            pattern = "Lowで増加し、Highで低下"
        elif peak_hl < 0 and ptp_hl < 0:
            pattern = "Highで低下"
        else:
            pattern = "想定と逆方向"
        simple_table.append(f"| {subject} | {peak_ln:+.1f}% | {peak_hl:+.1f}% | {ptp_ln:+.1f}% | {ptp_hl:+.1f}% | {pattern} |")
        if exp_peak_ln > 0 and exp_area_ln > 0 and exp_peak_hl < 0 and exp_area_hl < 0:
            exp_pattern = "Lowで増加し、Highで低下"
        elif exp_peak_hl < 0 and exp_area_hl < 0:
            exp_pattern = "Highで低下"
        else:
            exp_pattern = "想定と逆方向"
        expiration_table.append(
            f"| {subject} | {exp_peak_ln:+.1f}% | {exp_peak_hl:+.1f}% | "
            f"{exp_area_ln:+.1f}% | {exp_area_hl:+.1f}% | {exp_pattern} |"
        )
    high_low_ptp_rate_changes = [
        percent_change(by_key[(s, "High")]["ptp_per_s_v"], by_key[(s, "Low")]["ptp_per_s_v"])
        for s in SUBJECTS
    ]
    high_period_longer = sum(by_key[(s, "High")]["median_period_s"] > by_key[(s, "Low")]["median_period_s"] for s in SUBJECTS)
    bidirectional_low_normal_increase = sum(
        all(by_key[(s, "Low")][metric] > by_key[(s, "Normal")][metric] for metric in [
            "median_peak_v", "median_ptp_per_breath_vs", "median_expiratory_depth_v", "median_expiratory_area_vs"
        ])
        for s in SUBJECTS
    )
    bidirectional_high_low_decrease = sum(
        all(by_key[(s, "High")][metric] < by_key[(s, "Low")][metric] for metric in [
            "median_peak_v", "median_ptp_per_breath_vs", "median_expiratory_depth_v", "median_expiratory_area_vs"
        ])
        for s in SUBJECTS
    )
    lines = [
        "# MC20 波形解析結果",
        "",
        "## 結論",
        "",
        "主試行のNormal・Low・Highは全5名・15区間で解析可能だった。吸気と呼気を対等な主解析対象とし、両相に同じ条件比較・正規化・感度分析を適用した。以下の統計検定はn=5の探索的結果であり、個人軌跡と効果方向を主として解釈する。安静時波形は学会発表の主解析に含めず、別解析とした。",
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
        f"- 呼気では、Low→Highで呼気ピーク深さの変化率中央値が `{med(exp_peak_high_low_changes):.1f}%`、1呼吸当たり呼気面積が `{med(exp_area_high_low_changes):.1f}%` だった。",
        f"- 吸気ピーク・吸気PTP・呼気ピーク・呼気面積の4指標がすべて同じ想定方向だったのは、Normal→Lowで `{bidirectional_low_normal_increase}/5名`、Low→Highで `{bidirectional_high_low_decrease}/5名` だった。吸気と呼気を合算すると相殺が起こり得るため、統計値は別々に示し、Normal比の比較図で同時に読む。",
        "",
        "正の値は増加、負の値は低下を表す。",
        "",
        *simple_table,
        "",
        "### 呼気側",
        "",
        *expiration_table,
        "",
        "## 確定した解析仕様",
        "",
        f"- 共通ゼロ圧基準は、主試行中の算出角度が0°付近となる生電圧の最頻ビンから `{baseline_v:.4f} V` と推定した。",
        "- 口腔内陰圧に対応する生電圧低下側を反転し、吸気正方向とした。",
        f"- 2次Butterworthローパスを前後方向に適用し、主解析は `{PRIMARY_CUTOFF_HZ:.1f} Hz`、感度分析は `{SENSITIVITY_CUTOFF_HZ:.1f} Hz` とした。",
        f"- ピーク間最小距離は `{MIN_PEAK_DISTANCE_S:.1f} s`。prominenceは各区間の高周波残差のrobust SDの4倍（下限1.5 mV）とした。",
        "- 各吸気ピークの前後ピークとの中点で1呼吸を区切り、正の吸気波形を積分した1呼吸当たり吸気PTPと、負の呼気波形の絶対値を積分した1呼吸当たり呼気面積を求めた。",
        "- 呼気ピーク深さは、吸気正方向波形の負側にある谷の絶対値とした。吸気と呼気の振幅・面積は別指標として同じ統計手順で解析した。",
        "",
        "## データ品質",
        "",
        f"- 主試行は `{sum(r['accepted_main'] for r in qc_rows if r['recording_type']=='main')}/15` 区間を採用した。センサレンジ端（0.34 V以下または2.96 V以上）への到達はなかった。",
        f"- 双方向評価では吸気ピーク{sum(r['n_peaks'] for r in sensor_rows)}個、呼気ピーク{sum(r['n_expiratory_troughs'] for r in sensor_rows)}個を検出し、評価可能な{sum(r['n_paired_cycles'] for r in sensor_rows)}/{sum(r['n_pairable_cycles'] for r in sensor_rows)}区間で吸気と呼気が対応した。吸気・呼気を含むデバイス評価の詳細は [センサデバイス性能レポート](../sensor_device/sensor_device_report.md) に示す。",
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
    for metric in ["median_peak_v", "median_ptp_per_breath_vs", "median_expiratory_depth_v", "median_expiratory_area_vs"]:
        low_gt_normal = sum(by_key[(s,"Low")][metric] > by_key[(s,"Normal")][metric] for s in SUBJECTS)
        high_lt_low = sum(by_key[(s,"High")][metric] < by_key[(s,"Low")][metric] for s in SUBJECTS)
        high_lt_normal = sum(by_key[(s,"High")][metric] < by_key[(s,"Normal")][metric] for s in SUBJECTS)
        lines.append(f"- {labels[metric]}: Low > Normal は `{low_gt_normal}/5名`、High < Low は `{high_lt_low}/5名`、High < Normal は `{high_lt_normal}/5名`。")
    peak_diff = med([change_by_subject[s]["median_peak_v_high_minus_low"] for s in SUBJECTS])
    ptp_diff = med([change_by_subject[s]["median_ptp_per_breath_vs_high_minus_low"] for s in SUBJECTS])
    peak_w = next(r for r in stats_rows if r["metric"] == "median_peak_v" and r["comparison"] == "High-Low")
    ptp_w = next(r for r in stats_rows if r["metric"] == "median_ptp_per_breath_vs" and r["comparison"] == "High-Low")
    exp_peak_diff = med([change_by_subject[s]["median_expiratory_depth_v_high_minus_low"] for s in SUBJECTS])
    exp_area_diff = med([change_by_subject[s]["median_expiratory_area_vs_high_minus_low"] for s in SUBJECTS])
    exp_peak_w = next(r for r in stats_rows if r["metric"] == "median_expiratory_depth_v" and r["comparison"] == "High-Low")
    exp_area_w = next(r for r in stats_rows if r["metric"] == "median_expiratory_area_vs" and r["comparison"] == "High-Low")
    lines += [
        "",
        f"High−Lowの参加者内差の中央値は、吸気ピーク `{peak_diff:.4f} V`、1呼吸当たりPTP `{ptp_diff:.4f} V·s` だった。Wilcoxon exact pはそれぞれ `{peak_w['p_value']:.4f}`（rank-biserial `{peak_w['effect_size']:.3f}`）、`{ptp_w['p_value']:.4f}`（rank-biserial `{ptp_w['effect_size']:.3f}`）で、有意ではない。PTPの群別中央値はHighの方がLowより大きいが、対応差では4/5名がHigh < Lowであり、sub04の逆方向変化と個人差の影響を受けている。",
        f"呼気側のHigh−Low差の中央値は、呼気ピーク深さ `{exp_peak_diff:.4f} V`、1呼吸当たり呼気面積 `{exp_area_diff:.4f} V·s` だった。Wilcoxon exact pはそれぞれ `{exp_peak_w['p_value']:.4f}`（rank-biserial `{exp_peak_w['effect_size']:.3f}`）、`{exp_area_w['p_value']:.4f}`（rank-biserial `{exp_area_w['effect_size']:.3f}`）だった。",
        "",
        "個人差が大きいため、群中央値だけではなく個人線図を併記する。Wilcoxonのexact pとHolm補正値は `../statistics/statistical_tests.csv` に保存したが、n=5では全員同方向でも両側pの最小値は0.0625であり、有意差の有無を主結論にしない。",
        "",
        "## 安静時解析",
        "",
        "鼻をつまんだ安静呼吸60秒として別に処理した。sub04を除く4名について、安静時基準の比率を `objective_metrics.csv` に保存した。安静時固有の結果は `../rest/` に分けた。これはMC20発表の主要アウトカムには使用しない。",
        "",
        "## 感度分析",
        "",
        "0.5 Hzローパス、および全条件を共通38秒に揃えた再解析を、主図の3指標（吸気ピーク平均・呼気ピーク深さ平均・面積平均）と従来の中央値系指標のすべてに適用した。各条件の方向一致数とFriedman検定結果は `../statistics/sensitivity_statistics.csv`、再計算値は `../statistics/sensitivity_metrics.csv` に保存した。",
        "",
        "## 解析前提として残る注意点",
        "",
        "- 吸気極性は、陰圧の物理方向、卒論系の反転規則、および実測波形の周期性から確定した。配管の＋/−ポート対応を実験記録で再確認できれば、最終発表前の根拠がさらに明確になる。",
        "- 設計書から公称感度0.528 V/kPaを確認した。主解析は実測値のV・V·sで示し、kPa・kPa·sへ換算する場合は、独立した実機校正値ではなく「公称感度と推定ゼロ点による概算値」と明記する。",
        "- Normal→Low→Highの固定順序なので、条件効果と時間・慣れの効果を統計的に分離できない。",
        "- n=5の小標本なので、統計検定は探索的である。",
        "",
        "## 成果物",
        "",
        "- `phase_metadata.csv`: フェーズ抽出と実ゲイン",
        "- `objective_metrics.csv`: 吸気・呼気の主解析値、Normal正規化、安静時正規化",
        "- `breath_metrics.csv`: 1呼吸ごとの吸気・呼気ピーク、周期、吸気PTP、呼気面積",
        "- `inspiration/figures/`: 吸気だけの実測値・Normal比（PNG・SVG）",
        "- `expiration/figures/`: 呼気だけの実測値・Normal比（PNG・SVG）",
        "- `figures/group_bidirectional_normalized_metrics.*`: 吸気・呼気を同時に見る補助図",
        "- `../statistics/`: 記述統計、検定、感度分析、変化量",
        "- `../rest/`: 安静時解析",
        "- `../sensor_device/`: センサ性能解析",
        "- `../qc/`: 採否・品質指標と参加者別QC波形",
        "",
        "---",
        "",
        "解析スクリプト: `../../analyze_mc20_waveforms.py`",
    ]
    (WAVEFORM_OUT / "analysis_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    for directory in [WAVEFORM_OUT, STATISTICS_OUT, SENSOR_OUT, REST_OUT, QC_OUT,
                      WAVEFORM_FIG, INSPIRATION_FIG, EXPIRATION_FIG,
                      SENSOR_FIG, REST_FIG, QC_FIG]:
        directory.mkdir(parents=True, exist_ok=True)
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
    sensor_rows = []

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
            record = {k: v for k, v in result.items() if k not in ["t_rel", "raw_signed", "filtered", "peak_indices", "trough_indices", "breath_rows"]}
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
                breath_rows.append({
                    "subject_id": subject,
                    "condition": phase["condition"],
                    **row,
                    "peak_height_kpa_nominal": row["peak_height_v"] / SENSOR_SENSITIVITY_V_PER_KPA,
                    "expiratory_depth_kpa_nominal": row["expiratory_depth_v"] / SENSOR_SENSITIVITY_V_PER_KPA if math.isfinite(row["expiratory_depth_v"]) else math.nan,
                    "ptp_per_breath_kpas_nominal": row["ptp_per_breath_vs"] / SENSOR_SENSITIVITY_V_PER_KPA,
                    "expiratory_area_kpas_nominal": row["expiratory_area_vs"] / SENSOR_SENSITIVITY_V_PER_KPA,
                })
            sensor_record = {
                k: v for k, v in result.items()
                if k not in ["t_rel", "raw_signed", "filtered", "peak_indices", "trough_indices", "breath_rows"]
            }
            sensor_record.update({
                "subject_id": subject,
                "condition": phase["condition"],
                "source_file": main_path(subject).name,
            })
            sensor_rows.append(sensor_record)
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
                    **{k: sr[k] for k in [
                        "duration_s", "cutoff_hz", "n_peaks", "n_expiratory_troughs",
                        "median_peak_v", "median_expiratory_depth_v", "median_period_s",
                        "total_ptp_vs", "ptp_per_s_v", "median_ptp_per_breath_vs",
                        "total_expiratory_area_vs", "expiratory_area_per_s_v", "median_expiratory_area_vs",
                        "mean_peak_v", "mean_expiratory_depth_v", "mean_total_area_vs",
                    ]},
                })
        svg_line_plot(QC_FIG / f"main_qc_{subject}.svg", subject, phase_plot_data[subject])

    quality_values = [min(r["inspiration_peak_snr"], r["expiration_trough_snr"]) for r in sensor_rows]
    representative_quality = med(quality_values)
    representative_row = min(
        sensor_rows,
        key=lambda r: abs(min(r["inspiration_peak_snr"], r["expiration_trough_snr"]) - representative_quality),
    )
    representative_result = next(
        result
        for result in phase_plot_data[representative_row["subject_id"]]
        if result["condition"] == representative_row["condition"]
    )
    svg_sensor_bidirectional_plot(SENSOR_FIG / "sensor_bidirectional_representative.svg", representative_result)
    svg_sensor_performance_summary(SENSOR_FIG / "sensor_device_performance.svg", sensor_rows)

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
        rest_record = {k: v for k, v in result.items() if k not in ["t_rel", "raw_signed", "filtered", "peak_indices", "trough_indices", "breath_rows"]}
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
    svg_rest_plot(REST_FIG / "rest_qc.svg", rest_plot_data)

    # Normalおよび安静時による被験者内正規化。
    obj_by_key = {(r["subject_id"], r["condition"]): r for r in objective}
    norm_metrics = [
        "mean_peak_v",
        "mean_expiratory_depth_v",
        "mean_total_area_vs",
        "median_total_area_vs",
        "median_peak_v",
        "median_ptp_per_breath_vs",
        "ptp_per_s_v",
        "median_expiratory_depth_v",
        "median_expiratory_area_vs",
        "expiratory_area_per_s_v",
        "median_period_s",
    ]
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
        for metric in [
            "mean_peak_v",
            "mean_expiratory_depth_v",
            "mean_total_area_vs",
            "median_peak_v",
            "median_ptp_per_breath_vs",
            "median_expiratory_depth_v",
            "median_expiratory_area_vs",
            "median_period_s",
        ]:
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
    metric_fields = ["subject_id","condition","source_file","gain_median","gain_min","gain_max","start_s","end_s","duration_s","n_samples","fs_hz","cutoff_hz","baseline_v","polarity","noise_sigma_v","prominence_threshold_v","height_threshold_v","expiratory_prominence_threshold_v","expiratory_height_threshold_v","n_peaks","n_expiratory_troughs","n_periods","n_complete_breaths","median_peak_v","mean_peak_v","median_expiratory_depth_v","mean_expiratory_depth_v","median_period_s","mean_period_s","total_ptp_vs","ptp_per_s_v","median_ptp_per_breath_vs","mean_ptp_per_breath_vs","median_total_area_vs","mean_total_area_vs","total_expiratory_area_vs","expiratory_area_per_s_v","median_expiratory_area_vs","mean_expiratory_area_vs","raw_min_v","raw_max_v","saturation_count","max_gap_s","gap_count_gt_3x","accepted_main"] + [f"{m}_ratio_normal" for m in norm_metrics] + [f"{m}_ratio_rest" for m in norm_metrics]
    rest_fields = ["subject_id","source_file","start_s","end_s","duration_s","n_samples","fs_hz","cutoff_hz","baseline_v","polarity","noise_sigma_v","prominence_threshold_v","height_threshold_v","expiratory_prominence_threshold_v","expiratory_height_threshold_v","n_peaks","n_expiratory_troughs","n_periods","n_complete_breaths","median_peak_v","mean_peak_v","median_expiratory_depth_v","mean_expiratory_depth_v","median_period_s","mean_period_s","total_ptp_vs","ptp_per_s_v","median_ptp_per_breath_vs","mean_ptp_per_breath_vs","total_expiratory_area_vs","expiratory_area_per_s_v","median_expiratory_area_vs","mean_expiratory_area_vs","raw_min_v","raw_max_v","saturation_count","max_gap_s","gap_count_gt_3x","accepted_rest_normalization"]
    breath_fields = ["subject_id","condition","breath_index","peak_time_rel_s","peak_time_abs_s","peak_height_v","peak_height_kpa_nominal","prominence_v","expiratory_trough_time_rel_s","expiratory_trough_time_abs_s","expiratory_depth_v","expiratory_depth_kpa_nominal","expiratory_prominence_v","cycle_start_rel_s","cycle_end_rel_s","period_s","ptp_per_breath_vs","ptp_per_breath_kpas_nominal","expiratory_area_vs","expiratory_area_kpas_nominal","paired_bidirectional"]
    sensor_fields = ["subject_id","condition","source_file","start_s","end_s","duration_s","n_samples","fs_hz","baseline_v","noise_sigma_v","n_peaks","n_expiratory_troughs","n_pairable_cycles","n_paired_cycles","bidirectional_pairing_rate","bidirectional_detected","median_peak_v","median_inspiratory_peak_kpa_nominal","median_expiratory_depth_v","median_expiratory_depth_kpa_nominal","median_inspiratory_ptp_kpas_nominal","median_expiratory_area_kpas_nominal","inspiration_peak_snr","expiration_trough_snr","inspiration_peak_cv","expiration_trough_cv","respiratory_period_cv","center_start_v","center_end_v","estimated_center_drift_v","estimated_center_drift_abs_mv","raw_min_v","raw_max_v","raw_span_v","lower_headroom_v","upper_headroom_v","minimum_headroom_v","used_sensor_output_span_pct","saturation_low_count","saturation_high_count","saturation_count","max_gap_s","gap_count_gt_3x"]
    qc_fields = ["subject_id","recording_type","condition","source_file","total_rows","valid_rows","invalid_rows","fs_hz","median_dt_s","max_gap_s","gap_count_gt_3x","nonpositive_time_steps","phase_rise_count","analysis_duration_s","n_peaks","n_complete_breaths","noise_sigma_v","saturation_count","accepted_main","accepted_rest_normalization","qc_note"]
    stats_fields = ["metric","test","comparison","n","statistic","p_value","p_holm","effect_name","effect_size","n_positive","n_negative","permutations"]
    sensitivity_fields = ["subject_id","condition","variant","duration_s","cutoff_hz","n_peaks","n_expiratory_troughs","median_peak_v","median_expiratory_depth_v","median_period_s","total_ptp_vs","ptp_per_s_v","median_ptp_per_breath_vs","total_expiratory_area_vs","expiratory_area_per_s_v","median_expiratory_area_vs"]
    sensitivity_stats_fields = ["variant","metric","n","friedman_q","exact_p","kendall_w","permutations","n_low_gt_normal","n_high_lt_low"]
    rest_meta_fields = ["subject_id","source_file","rest_start_s","rest_end_s","analysis_duration_s","selection_reason","longest_positive_gain_run_s","continuous_60s_marker","accepted_rest_normalization"]
    group_fields = ["metric","condition","n","median","q1","q3","min","max","mean"]
    change_fields = ["subject_id"] + [f"{m}_{suffix}" for m in norm_metrics for suffix in ["low_minus_normal","high_minus_low","high_minus_normal","low_over_normal","high_over_low","high_over_normal"]]

    write_csv(WAVEFORM_OUT / "phase_metadata.csv", phase_meta, phase_fields)
    write_csv(WAVEFORM_OUT / "objective_metrics.csv", objective, metric_fields)
    write_csv(WAVEFORM_OUT / "breath_metrics.csv", breath_rows, breath_fields)
    write_csv(SENSOR_OUT / "sensor_breath_pairs.csv", breath_rows, breath_fields)
    write_csv(SENSOR_OUT / "sensor_device_metrics.csv", sensor_rows, sensor_fields)
    write_csv(REST_OUT / "rest_metadata.csv", rest_meta, rest_meta_fields)
    write_csv(REST_OUT / "rest_metrics.csv", rest_metrics, rest_fields)
    write_csv(QC_OUT / "qc_summary.csv", qc_rows, qc_fields)
    write_csv(STATISTICS_OUT / "group_summary.csv", group_summary, group_fields)
    write_csv(STATISTICS_OUT / "statistical_tests.csv", stats_rows, stats_fields)
    write_csv(STATISTICS_OUT / "sensitivity_metrics.csv", sensitivity, sensitivity_fields)
    write_csv(STATISTICS_OUT / "sensitivity_statistics.csv", sensitivity_stats, sensitivity_stats_fields)
    write_csv(STATISTICS_OUT / "change_scores.csv", change_rows, change_fields)
    svg_group_plot(WAVEFORM_FIG / "group_primary_metrics.svg", objective)
    svg_group_plot(WAVEFORM_FIG / "group_normalized_metrics.svg", objective, normalized=True)
    svg_group_plot(WAVEFORM_FIG / "group_expiratory_metrics.svg", objective, direction="expiration")
    svg_group_plot(WAVEFORM_FIG / "group_expiratory_normalized_metrics.svg", objective, normalized=True, direction="expiration")
    svg_bidirectional_normalized_plot(WAVEFORM_FIG / "group_bidirectional_normalized_metrics.svg", objective)
    svg_group_plot(INSPIRATION_FIG / "inspiratory_individual_metrics.svg", objective)
    svg_group_plot(INSPIRATION_FIG / "inspiratory_normalized_metrics.svg", objective, normalized=True)
    svg_group_plot(EXPIRATION_FIG / "expiratory_individual_metrics.svg", objective, direction="expiration")
    svg_group_plot(EXPIRATION_FIG / "expiratory_normalized_metrics.svg", objective, normalized=True, direction="expiration")
    build_report(baseline_v, phase_meta, objective, rest_meta, group_summary, stats_rows, qc_rows, change_rows, sensitivity_stats, sensor_rows)
    build_sensor_device_report(baseline_v, sensor_rows, representative_row)

    print(f"baseline_v={baseline_v:.6f} (modal bin n={baseline_mode_count}/{baseline_candidate_count})")
    print(f"main accepted={sum(r['accepted_main'] for r in qc_rows if r['recording_type']=='main')}/15")
    print(f"rest normalization accepted={sum(r.get('accepted_rest_normalization') is True for r in qc_rows)}/5")
    print(f"bidirectional detected={sum(r['bidirectional_detected'] for r in sensor_rows)}/15")
    print(f"outputs={OUT}")


if __name__ == "__main__":
    main()
