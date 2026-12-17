# SPDX-License-Identifier: Apache-2.0
"""Run the repository's offline checks without regenerating published files.

Usage: python3 verify.py [--web]
The optional web checks require Node.js. The NumPy/SciPy research runs are
separate because some regenerate data, see the root and cold READMEs.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import re
import shutil
import subprocess
import sys
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parent

CHECKS = [
    ("generations/test_generations.py",),
    ("generations/radii.py",),
    ("generations/tables.py", "--check"),
    ("generations/site.py", "--check"),
    ("generations/reader.py", "--check"),
    ("bridge/kerr.py", "--check"),
    ("bridge/resonator.py", "--check"),
    ("bridge/charge.py",),
    ("bridge/disk.py",),
    ("bridge/tumble.py",),
    ("bridge/attitude.py",),
    ("bridge/coherent.py", "--check"),
    ("bridge/certificate.py",),
    ("bridge/neutral.py",),
    ("bridge/ions.py",),
    ("bridge/mass.py",),
    ("bridge/isobars.py", "--check"),
    ("bridge/material.py",),
    ("bridge/forces.py",),
    ("bridge/build.py", "--check"),
    ("bridge/reader.py", "--check"),
    ("bridge/test_bridge.py",),
    ("elements/formation.py", "--check"),
    ("elements/bounds.py",),
    ("elements/signals.py",),
    ("elements/compare.py",),
    ("elements/contact.py", "--check"),
    ("elements/contact_proof.py",),
    ("elements/dimer.py",),
    ("elements/test_model.py",),
    ("elements/build.py", "--check"),
    ("elements/book.py", "--check"),
    ("cluster/exact.py",),
    ("cluster/hurwitz.py",),
    ("cluster/coexist.py",),
    ("cluster/tables.py", "--check"),
    ("cluster/test_model.py",),
    ("cluster/figures.py", "--check"),
    ("relics/model.py", "--check"),
    ("relics/test_model.py",),
    ("relics/stability.py",),
    ("relics/figures.py", "--check"),
    ("rotation/test_model.py",),
    ("aeons/model.py", "--check"),
    ("aeons/test_model.py",),
    ("cold/simplex_exact.py",),
    ("cold/breakup_bound.py",),
    ("demo/build.py", "--check"),
]
WEB = ["generations/check.mjs", "bridge/check.mjs", "bridge/track.mjs", "elements/check.mjs", "cluster/check.mjs",
       "relics/check.mjs", "aeons/check.mjs", "demo/check.mjs"]


def local_references():
    paths = [ROOT/"README.md", ROOT/"docs/targets.md"]
    paths.extend(sorted((ROOT/"cluster").glob("*.md")))
    paths.extend(sorted((ROOT/"elements").glob("*.md")))
    paths.extend(sorted((ROOT/"bridge").glob("*.md")))
    paths.extend(sorted((ROOT/"generations").glob("*.md")))
    paths.append(ROOT/"aeons"/"README.md")
    count = 0
    for page in paths:
        content = page.read_text(encoding="utf8")
        # Ignore products of bracketed expressions inside math and code.
        content = re.sub(r"^```[^\n]*\n.*?^```$", "", content, flags=re.M | re.S)
        content = re.sub(r"`[^`\n]*`", "", content)
        for raw in re.findall(r"\]\(([^)\n]+)\)", content):
            link = urlsplit(raw)
            if link.scheme or link.netloc:
                continue
            target = page.parent/unquote(link.path) if link.path else page
            if not target.is_file():
                raise ValueError(f"Missing reference in {page.name}: {raw}")
            if link.fragment and target.suffix == ".md":
                # The anchors used here are plain Chinese or ASCII headings.
                text = target.read_text(encoding="utf8")
                headings = re.findall(r"^#+ (.+)$", text, re.MULTILINE)
                anchors = [h.lower().replace(" ", "-") for h in headings]
                if unquote(link.fragment) not in anchors:
                    raise ValueError(f"Missing heading in {target.name}: {raw}")
            count += 1
    print(f"Checked {count} local references from {len(paths)} documents.", flush=True)


def run(command, *args):
    print("\n>", command, *args, flush=True)
    subprocess.run([command, *args], cwd=ROOT, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--web", action="store_true", help="also test the eight offline pages")
    args = parser.parse_args()
    if sys.version_info < (3, 10):
        parser.error("Python 3.10 or newer required")
    node = shutil.which("node")
    if args.web and not node:
        parser.error("Install Node.js or omit --web for the standard-library tests")
    local_references()
    for cmd in CHECKS:
        run(sys.executable, "-B", *cmd)
    if args.web:
        for page in WEB:
            args_for_page = [sys.executable] if page.startswith(("elements/","bridge/","generations/")) else []
            run(node, page, *args_for_page)
    print("\nAll requested checks passed.")


if __name__ == "__main__":
    main()
