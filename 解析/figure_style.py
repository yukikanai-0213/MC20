#!/usr/bin/env python3
"""MC20の学術図で共有する配色・文字・個人軌跡レンダラー。"""

from __future__ import annotations

import html
import math
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path


FONT_FAMILY = "Arial, 'Yu Gothic', 'Meiryo', sans-serif"
# ポスターは遠くから読まれるため、細字を使わず全体を太字で統一する。
FONT_WEIGHT = "bold"
INK = "#222222"
MUTED = "#555555"
BORDER = "#9A9A9A"
LIGHT = "#D0D0D0"
RAW = "#B8B8B8"
ZERO = "#6F6F6F"

# Okabe-Ito系の色覚多様性に配慮した配色。色だけに依存せず形も変える。
SUBJECT_COLORS = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#D55E00"]
SUBJECT_MARKERS = ["circle", "square", "triangle", "diamond", "cross"]
CONDITION_COLORS = {"Normal": "#4D4D4D", "Low": "#0072B2", "High": "#D55E00"}
INSPIRATION_COLOR = "#D55E00"
EXPIRATION_COLOR = "#0072B2"
VALID_COLOR = "#009E73"
EXCLUDED_COLOR = "#E69F00"

TITLE_SIZE = 24
PANEL_TITLE_SIZE = 17
AXIS_TITLE_SIZE = 15
TICK_SIZE = 13
LEGEND_SIZE = 13
ANNOTATION_SIZE = 13


def svg_start(width, height, title, description):
    """編集可能なテキストとアクセシビリティ情報を持つSVG先頭部。"""
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" font-family="{FONT_FAMILY}" font-weight="{FONT_WEIGHT}">',
        f'<title>{html.escape(title)}</title>',
        f'<desc>{html.escape(description)}</desc>',
        '<rect width="100%" height="100%" fill="white"/>',
    ]


PNG_SCALE = 3.0  # A0ポスター貼付を想定した拡大率。1200pxのSVGが3600pxになる。

_CHROME_CANDIDATES = (
    os.environ.get("CHROME_PATH"),
    "C:/Program Files/Google/Chrome/Application/chrome.exe",
    "C:/Program Files (x86)/Google/Chrome/Application/chrome.exe",
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "google-chrome",
    "chromium",
)
_SVG_SIZE = re.compile(r'<svg\b[^>]*?\bwidth="([\d.]+)"[^>]*?\bheight="([\d.]+)"')


def _chrome_path():
    for candidate in _CHROME_CANDIDATES:
        if not candidate:
            continue
        if os.path.isfile(candidate):
            return candidate
        resolved = shutil.which(candidate)
        if resolved:
            return resolved
    raise RuntimeError("Chromeが見つからない。環境変数 CHROME_PATH で実行ファイルを指定する。")


def svg_to_png(svg_path, scale=PNG_SCALE):
    """SVGを唯一の定義元として、宣言サイズちょうどのPNGを書き出す。

    ウィンドウサイズをSVGのwidth/heightに一致させるのが要点。固定サイズで撮ると
    小さいSVGでは下部に余白が残り、大きいSVGでは下端が切れる。
    """
    svg_path = Path(svg_path)
    match = _SVG_SIZE.search(svg_path.read_text(encoding="utf-8")[:600])
    if not match:
        raise ValueError(f"SVGのwidth/heightを読み取れない: {svg_path}")
    width, height = round(float(match.group(1))), round(float(match.group(2)))
    png_path = svg_path.with_suffix(".png")
    with tempfile.TemporaryDirectory(prefix="mc20-chrome-", ignore_cleanup_errors=True) as profile:
        subprocess.run(
            [
                _chrome_path(),
                "--headless=new",
                "--disable-gpu",
                "--no-sandbox",
                "--hide-scrollbars",
                "--default-background-color=FFFFFFFF",
                f"--force-device-scale-factor={scale}",
                f"--window-size={width},{height}",
                f"--screenshot={png_path.resolve()}",
                f"--user-data-dir={profile}",
                svg_path.resolve().as_uri(),
            ],
            check=True,
            capture_output=True,
        )
    return png_path


def marker_svg(shape, x, y, color, size=4.5, stroke_width=1.5):
    """色に加えて形でも系列を識別できるマーカーを返す。"""
    if shape == "square":
        return f'<rect x="{x-size:.1f}" y="{y-size:.1f}" width="{2*size:.1f}" height="{2*size:.1f}" fill="{color}"/>'
    if shape == "triangle":
        points = f"{x:.1f},{y-size-0.8:.1f} {x-size-0.8:.1f},{y+size:.1f} {x+size+0.8:.1f},{y+size:.1f}"
        return f'<polygon points="{points}" fill="{color}"/>'
    if shape == "diamond":
        points = f"{x:.1f},{y-size-0.8:.1f} {x+size+0.8:.1f},{y:.1f} {x:.1f},{y+size+0.8:.1f} {x-size-0.8:.1f},{y:.1f}"
        return f'<polygon points="{points}" fill="{color}"/>'
    if shape == "cross":
        return (
            f'<line x1="{x-size:.1f}" y1="{y:.1f}" x2="{x+size:.1f}" y2="{y:.1f}" stroke="{color}" stroke-width="{stroke_width+1}"/>'
            f'<line x1="{x:.1f}" y1="{y-size:.1f}" x2="{x:.1f}" y2="{y+size:.1f}" stroke="{color}" stroke-width="{stroke_width+1}"/>'
        )
    return f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{size:.1f}" fill="{color}"/>'


def linear_ticks(vmin, vmax, count=5):
    if count < 2 or vmax <= vmin:
        return [vmin]
    return [vmin + i * (vmax - vmin) / (count - 1) for i in range(count)]


def format_tick(value, normalized=False):
    if abs(value) < 1e-10:
        return "0"
    if normalized:
        return f"{value:.2f}"
    magnitude = abs(value)
    if magnitude >= 10:
        return f"{value:.0f}"
    if magnitude >= 1:
        return f"{value:.1f}"
    if magnitude >= 0.1:
        return f"{value:.2f}"
    return f"{value:.3f}"


def render_individual_trajectories(path, subjects, conditions, panels, figure_title, normalized=False):
    """波形指標とアンケート指標で共通利用する個人軌跡図。"""
    width, height = 1200, 460
    outer, gap = 35, 28
    panel_w = (width - 2 * outer - gap * (len(panels) - 1)) / len(panels)
    y0, panel_h = 82, 330
    parts = svg_start(
        width,
        height,
        figure_title,
        "参加者ごとにNormal、Low、High条件の値を線で結んだ個人内変化図。色とマーカー形状の両方で参加者を区別する。",
    )
    parts.append(f'<text x="{outer}" y="31" font-size="{TITLE_SIZE}" font-weight="bold" fill="{INK}">{html.escape(figure_title)}</text>')

    legend_start = 585
    for idx, subject in enumerate(subjects):
        x = legend_start + idx * 115
        color = SUBJECT_COLORS[idx % len(SUBJECT_COLORS)]
        shape = SUBJECT_MARKERS[idx % len(SUBJECT_MARKERS)]
        parts.append(f'<line x1="{x}" y1="27" x2="{x+20}" y2="27" stroke="{color}" stroke-width="2"/>')
        parts.append(marker_svg(shape, x + 10, 27, color, size=4.2))
        parts.append(f'<text x="{x+27}" y="32" font-size="{LEGEND_SIZE}" fill="{INK}">{html.escape(subject)}</text>')

    for panel_index, panel in enumerate(panels):
        x0 = outer + panel_index * (panel_w + gap)
        plot_left, plot_right = x0 + 72, x0 + panel_w - 18
        plot_top, plot_bottom = y0 + 48, y0 + panel_h - 52
        values = [value for row in panel["values"] for value in row if math.isfinite(value)]
        ymin, ymax = panel.get("ymin", min(values)), panel.get("ymax", max(values))
        pad = max((ymax - ymin) * 0.12, panel.get("min_pad", 0.001))
        if "ymin" not in panel:
            ymin -= pad
        if "ymax" not in panel:
            ymax += pad
        if ymax <= ymin:
            ymax = ymin + 1.0

        def xp(condition):
            return plot_left + conditions.index(condition) * (plot_right - plot_left) / (len(conditions) - 1)

        def yp(value):
            return plot_bottom - (plot_bottom - plot_top) * (value - ymin) / (ymax - ymin)

        panel_letter = chr(ord("a") + panel_index)
        parts.append(f'<text x="{x0}" y="{y0+19}" font-size="{PANEL_TITLE_SIZE}" font-weight="bold" fill="{INK}">{panel_letter}</text>')
        parts.append(f'<text x="{x0+24}" y="{y0+19}" font-size="{PANEL_TITLE_SIZE}" fill="{INK}">{html.escape(panel["title"])}</text>')
        parts.append(f'<line x1="{plot_left}" y1="{plot_top}" x2="{plot_left}" y2="{plot_bottom}" stroke="{INK}" stroke-width="1.2"/>')
        parts.append(f'<line x1="{plot_left}" y1="{plot_bottom}" x2="{plot_right}" y2="{plot_bottom}" stroke="{INK}" stroke-width="1.2"/>')

        ticks = panel.get("yticks") or linear_ticks(ymin, ymax, 5)
        tick_label = panel.get("ytick_label") or (lambda value: format_tick(value, normalized))
        for value in ticks:
            y = yp(value)
            parts.append(f'<line x1="{plot_left-5}" y1="{y:.1f}" x2="{plot_left}" y2="{y:.1f}" stroke="{INK}"/>')
            parts.append(f'<text x="{plot_left-9}" y="{y+4:.1f}" text-anchor="end" font-size="{TICK_SIZE}" fill="{INK}">{tick_label(value)}</text>')
        for condition in conditions:
            x = xp(condition)
            parts.append(f'<line x1="{x:.1f}" y1="{plot_bottom}" x2="{x:.1f}" y2="{plot_bottom+5}" stroke="{INK}"/>')
            parts.append(f'<text x="{x:.1f}" y="{plot_bottom+23}" text-anchor="middle" font-size="{TICK_SIZE}" fill="{INK}">{html.escape(condition)}</text>')

        reference = panel.get("reference")
        if reference is not None and ymin <= reference <= ymax:
            y = yp(reference)
            parts.append(f'<line x1="{plot_left}" y1="{y:.1f}" x2="{plot_right}" y2="{y:.1f}" stroke="{ZERO}" stroke-width="1.2" stroke-dasharray="6,5"/>')

        for subject_index, row in enumerate(panel["values"]):
            color = SUBJECT_COLORS[subject_index % len(SUBJECT_COLORS)]
            shape = SUBJECT_MARKERS[subject_index % len(SUBJECT_MARKERS)]
            points = [(xp(condition), yp(row[i])) for i, condition in enumerate(conditions)]
            parts.append('<polyline points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in points) + f'" fill="none" stroke="{color}" stroke-width="2"/>')
            for x, y in points:
                parts.append(marker_svg(shape, x, y, color, size=4.5))

        parts.append(f'<text transform="translate({x0+18} {(plot_top+plot_bottom)/2:.1f}) rotate(-90)" text-anchor="middle" font-size="{AXIS_TITLE_SIZE}" fill="{INK}">{html.escape(panel["ylabel"])}</text>')
        parts.append(f'<text x="{(plot_left+plot_right)/2:.1f}" y="{y0+panel_h-8}" text-anchor="middle" font-size="{AXIS_TITLE_SIZE}" fill="{INK}">条件</text>')

    parts.append('</svg>')
    path.write_text("\n".join(parts), encoding="utf-8")
    svg_to_png(path)
