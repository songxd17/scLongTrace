#!/usr/bin/env python3

import argparse
import csv
import os
import textwrap
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


def truthy(value):
    return str(value).strip().lower() in {"true", "1", "yes", "y"}


def load_font(size, bold=False):
    candidates = [
        "C:/Windows/Fonts/arialbd.ttf" if bold else "C:/Windows/Fonts/arial.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf" if bold else "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
    ]
    for path in candidates:
        if path and os.path.exists(path):
            return ImageFont.truetype(path, size=size)
    return ImageFont.load_default()


def read_registry(path):
    figures = []
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if truthy(row.get("include", "true")):
                figures.append(row)
    return figures


def resolve_path(project_root, value):
    path = Path(value)
    if path.is_absolute():
        return path
    return project_root / path


def wrap_text(draw, text, font, max_width):
    if not text:
        return []
    words = str(text).split()
    lines = []
    current = ""
    for word in words:
        trial = f"{current} {word}".strip()
        bbox = draw.textbbox((0, 0), trial, font=font)
        if bbox[2] - bbox[0] <= max_width or not current:
            current = trial
        else:
            lines.append(current)
            current = word
    if current:
        lines.append(current)
    return lines


def resize_to_width(image, width):
    scale = width / image.width
    height = max(1, int(image.height * scale))
    return image.resize((width, height), Image.Resampling.LANCZOS)


def build_collection(figures, project_root, registry_label, output, panel_width, columns, margin, gap):
    title_font = load_font(30, bold=True)
    panel_font = load_font(24, bold=True)
    caption_font = load_font(18)
    meta_font = load_font(16)

    panels = []
    scratch = Image.new("RGB", (10, 10), "white")
    draw = ImageDraw.Draw(scratch)

    for idx, fig in enumerate(figures):
        figure_path = resolve_path(project_root, fig["figure_path"])
        if not figure_path.exists():
            raise FileNotFoundError(f"missing figure: {figure_path}")
        image = Image.open(figure_path).convert("RGB")
        image = resize_to_width(image, panel_width)

        panel_title = fig.get("panel_title") or fig.get("figure_id") or figure_path.name
        caption = fig.get("caption", "")
        title_lines = wrap_text(draw, f"{chr(65 + idx)}. {panel_title}", panel_font, panel_width)
        caption_lines = wrap_text(draw, caption, caption_font, panel_width)

        text_height = len(title_lines) * 30 + 12 + len(caption_lines) * 23 + 18
        panel = Image.new("RGB", (panel_width, image.height + text_height), "white")
        panel_draw = ImageDraw.Draw(panel)
        y = 0
        for line in title_lines:
            panel_draw.text((0, y), line, font=panel_font, fill="#111111")
            y += 30
        y += 8
        panel.paste(image, (0, y))
        y += image.height + 10
        for line in caption_lines:
            panel_draw.text((0, y), line, font=caption_font, fill="#333333")
            y += 23
        panels.append(panel)

    if not panels:
        raise SystemExit("no included figures in registry")

    columns = max(1, min(columns, len(panels)))
    rows = (len(panels) + columns - 1) // columns
    cell_width = panel_width
    row_heights = []
    for row_idx in range(rows):
        row_panels = panels[row_idx * columns:(row_idx + 1) * columns]
        row_heights.append(max(panel.height for panel in row_panels))

    header_height = 86
    canvas_width = margin * 2 + columns * cell_width + (columns - 1) * gap
    canvas_height = margin * 2 + header_height + sum(row_heights) + (rows - 1) * gap
    canvas = Image.new("RGB", (canvas_width, canvas_height), "white")
    canvas_draw = ImageDraw.Draw(canvas)

    canvas_draw.text((margin, margin), "scLongTrace result figure collection", font=title_font, fill="#111111")
    canvas_draw.text(
        (margin, margin + 42),
        f"{len(panels)} included figure(s); source registry: {registry_label}",
        font=meta_font,
        fill="#555555",
    )

    y = margin + header_height
    panel_idx = 0
    for row_idx in range(rows):
        x = margin
        for _col_idx in range(columns):
            if panel_idx >= len(panels):
                break
            canvas.paste(panels[panel_idx], (x, y))
            x += cell_width + gap
            panel_idx += 1
        y += row_heights[row_idx] + gap

    output.parent.mkdir(parents=True, exist_ok=True)
    canvas.save(output)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--registry", default="config/result_figure_registry.tsv")
    parser.add_argument("--project-root", default=".")
    parser.add_argument("--output", default="results/figure_collections/scLongTrace_result_figure_collection.png")
    parser.add_argument("--panel-width", type=int, default=1350)
    parser.add_argument("--columns", type=int, default=1)
    parser.add_argument("--margin", type=int, default=70)
    parser.add_argument("--gap", type=int, default=60)
    args = parser.parse_args()

    project_root = Path(args.project_root).resolve()
    registry = resolve_path(project_root, args.registry)
    output = resolve_path(project_root, args.output)
    figures = read_registry(registry)
    build_collection(figures, project_root, args.registry, output, args.panel_width, args.columns, args.margin, args.gap)
    print(output)


if __name__ == "__main__":
    main()
