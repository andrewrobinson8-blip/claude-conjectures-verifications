#!/usr/bin/env python3
"""Validate feedback character limits, peer-review sync, and relative markdown links."""

from __future__ import annotations

import argparse
import pathlib
import re
import sys


def extract_last_fenced_block(text: str) -> str | None:
    blocks = re.findall(r"```(?:text|markdown)?\n(.*?)```", text, re.S)
    if not blocks:
        return None
    return blocks[-1].rstrip("\n")


def check_feedback(root: pathlib.Path, max_chars: int) -> list[str]:
    errors: list[str] = []
    fb_dir = root / "feedback"
    if not fb_dir.exists():
        return errors

    for fb_path in sorted(fb_dir.glob("*.md")):
        fb_note = extract_last_fenced_block(fb_path.read_text(encoding="utf-8"))
        if fb_note is None:
            errors.append(f"{fb_path}: no fenced text block found")
            continue
        length = len(fb_note)
        status = "OK"
        if length >= max_chars:
            errors.append(f"{fb_path}: {length} chars >= {max_chars} limit")
            status = "OVER_LIMIT"

        m = re.search(r"(\d+)", fb_path.stem)
        match_str = "n/a"
        if m:
            pr_path = root / "reports" / f"c{m.group(1)}_peer_reviewer.md"
            if pr_path.exists():
                pr_note = extract_last_fenced_block(pr_path.read_text(encoding="utf-8"))
                matched = fb_note == pr_note
                match_str = str(matched)
        print(f"{fb_path.name:22s} | len={length:4d}/{max_chars} | peer_review_match={match_str:5s} | {status}")
    return errors


def check_links(root: pathlib.Path, files: list[pathlib.Path]) -> list[str]:
    errors: list[str] = []
    for md in files:
        if not md.exists():
            continue
        txt = md.read_text(encoding="utf-8")
        for label, target in re.findall(r"\[([^\]]+)\]\(([^)]+)\)", txt):
            if target.startswith(("http://", "https://", "mailto:", "#", "file://")):
                continue
            clean = target.split("#")[0]
            if not clean:
                continue
            resolved = (md.parent / clean).resolve()
            if not resolved.exists():
                errors.append(f"{md}: broken link [{label}]({target})")
    return errors


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=pathlib.Path, default=pathlib.Path("."))
    parser.add_argument("--max-chars", type=int, default=3500)
    args = parser.parse_args()

    root = args.root.resolve()
    errors = check_feedback(root, args.max_chars)
    md_targets = [
        root / "README.md",
        root / "reports" / "grave_digger_cross_audit.md",
        root / "reports" / "mock_grader_scorecard.md",
    ]
    errors.extend(check_links(root, md_targets))

    if errors:
        print("\nFAILED:")
        for e in errors:
            print(f"  - {e}")
        return 1
    print("\nALL CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
