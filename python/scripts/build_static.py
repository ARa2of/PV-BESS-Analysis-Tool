"""Build the static (Pyodide) web demo into ``python/build/static``.

The demo runs the Python engine entirely in the browser, so it can be hosted
on GitHub Pages for free.  It needs a built wheel of the package:

    python -m build . --wheel --outdir dist
    python scripts/build_static.py
"""

from __future__ import annotations

import shutil
from pathlib import Path

PYODIDE_VERSION = "0.29.3"


def main() -> int:
    root = Path(__file__).resolve().parents[1]  # python/
    source = root / "pvbess" / "webui"
    output = root / "build" / "static"

    wheels = sorted((root / "dist").glob("pvbess-*.whl"))
    if not wheels:
        raise SystemExit("No wheel found in python/dist - build the package first.")
    wheel = wheels[-1]

    if output.exists():
        shutil.rmtree(output)
    output.mkdir(parents=True)

    for name in ("app.js", "style.css", "logo-header.png"):
        shutil.copy2(source / name, output / name)
    shutil.copy2(wheel, output / wheel.name)

    boot = (root / "static" / "pyodide-boot.js").read_text(encoding="utf-8")
    boot = boot.replace("__PYODIDE_VERSION__", PYODIDE_VERSION).replace(
        "__WHEEL__", wheel.name
    )
    (output / "pyodide-boot.js").write_text(boot, encoding="utf-8")

    html = (source / "index.html").read_text(encoding="utf-8")
    injection = (
        f'  <script src="https://cdn.jsdelivr.net/pyodide/v{PYODIDE_VERSION}/full/pyodide.js"></script>\n'
        f'  <script src="pyodide-boot.js"></script>\n'
        f'  <script src="app.js"></script>'
    )
    if '  <script src="app.js"></script>' not in html:
        raise SystemExit("Could not find the app.js script tag in index.html")
    html = html.replace('  <script src="app.js"></script>', injection)
    (output / "index.html").write_text(html, encoding="utf-8")

    print(f"Static demo ready in {output} (wheel {wheel.name}, Pyodide {PYODIDE_VERSION})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
