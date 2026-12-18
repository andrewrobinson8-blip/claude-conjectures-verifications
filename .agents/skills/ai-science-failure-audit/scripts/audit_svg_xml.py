#!/usr/bin/env python3
"""Inspect SVG XML geometry (bars, lines, circles, text labels) for quantitative audits."""

from __future__ import annotations

import argparse
import json
import pathlib
import xml.etree.ElementTree as ET


def strip_ns(tag: str) -> str:
    return tag.split("}", 1)[-1] if "}" in tag else tag


def parse_svg(svg_path: pathlib.Path) -> dict:
    tree = ET.parse(svg_path)
    root = tree.getroot()
    summary = {
        "file": str(svg_path),
        "viewBox": root.attrib.get("viewBox"),
        "width": root.attrib.get("width"),
        "height": root.attrib.get("height"),
        "counts": {"rect": 0, "line": 0, "circle": 0, "path": 0, "text": 0},
        "rects": [],
        "texts": [],
    }
    for el in root.iter():
        tag = strip_ns(el.tag)
        if tag in summary["counts"]:
            summary["counts"][tag] += 1
        if tag == "rect":
            w = el.attrib.get("width")
            h = el.attrib.get("height")
            x = el.attrib.get("x")
            y = el.attrib.get("y")
            fill = el.attrib.get("fill") or el.attrib.get("style", "")
            summary["rects"].append({"x": x, "y": y, "width": w, "height": h, "fill": fill})
        elif tag == "text":
            txt = "".join(el.itertext()).strip()
            if txt:
                summary["texts"].append(
                    {"x": el.attrib.get("x"), "y": el.attrib.get("y"), "text": txt}
                )
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description="Extract exact geometry & labels from SVG files.")
    parser.add_argument("paths", nargs="+", type=pathlib.Path)
    parser.add_argument("--json", action="store_true", help="Output full JSON summary")
    args = parser.parse_args()

    results = []
    for p in args.paths:
        if p.is_dir():
            for svg in sorted(p.glob("*.svg")):
                results.append(parse_svg(svg))
        else:
            results.append(parse_svg(p))

    if args.json:
        print(json.dumps(results, indent=2))
    else:
        for r in results:
            print(
                f"{pathlib.Path(r['file']).name}: viewBox={r['viewBox']} "
                f"rects={r['counts']['rect']} lines={r['counts']['line']} "
                f"circles={r['counts']['circle']} texts={r['counts']['text']}"
            )
            sample_labels = [t["text"] for t in r["texts"][:12]]
            print(f"  sample labels: {sample_labels}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
