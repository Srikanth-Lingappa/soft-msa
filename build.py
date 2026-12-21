#!/usr/bin/env python3
"""Assemble the single-file viewer (index.html) from the parts in src/.

Usage:  python build.py
No dependencies beyond the Python standard library.
"""
from pathlib import Path

root = Path(__file__).parent
src = root / "src"
read = lambda p: Path(p).read_text()

js = "".join(read(src / f) + "\n" for f in ("js1.js", "js2.js", "js3.js", "js4.js", "js5.js"))
js = js.replace("DEMOFASTA", read(root / "examples" / "demo.fasta").strip())
js = js.replace("BLOSUMDATA", read(src / "blosum62.txt"))
html = read(src / "head.html") + read(src / "body.html") + "<script>\n" + js + "</script></body></html>"
(root / "index.html").write_text(html)
print(f"wrote index.html ({len(html) / 1024:.0f} KB)")
