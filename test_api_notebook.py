#!/usr/bin/env python
"""
API Notebook Test
=================

Runs every code cell of notebooks/api_tutorial.ipynb, in order, in one namespace. The notebook has
`check(...)` lines, so a wrong result stops the run. This file prints [OK] or [ERROR] for each cell,
and then the public API names that the notebook never calls.

It does not need Jupyter: it reads the notebook as JSON and runs the code with exec. The sample
data is in docs_data/, which is part of the repository.

Run:
    python test_api_notebook.py
"""

import json
import os
import re
import sys
import time
import traceback
from pathlib import Path

# A headless backend, so plt.show() in the notebook does not block.
os.environ.setdefault("MPLBACKEND", "Agg")

ROOT = Path(__file__).resolve().parent
NOTEBOOK = ROOT / "notebooks" / "api_tutorial.ipynb"


def main():
    """Run the notebook and report the result of each code cell.

    Args:
        None

    Returns:
        None
    """
    # The stats text has characters like the superscript minus, which a Windows console or a file cannot print.
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.path.insert(0, str(ROOT))
    cells = json.loads(NOTEBOOK.read_text(encoding="utf-8"))["cells"]
    namespace = {"__name__": "__main__"}
    heading = "start"
    failed = []
    all_code = []
    for number, cell in enumerate(cells, start=1):
        source = "".join(cell["source"])
        if cell["cell_type"] == "markdown":
            found = re.findall(r"^#+ (.+)$", source, flags=re.M)
            heading = found[0] if found else heading
            continue
        all_code.append(source)
        print("\n" + "=" * 70)
        print(f" cell {number}: {heading}")
        print("=" * 70)
        started = time.time()
        try:
            exec(compile(source, f"api_tutorial.ipynb cell {number}", "exec"), namespace)
        except Exception:
            traceback.print_exc()
            print(f"[ERROR] cell {number} ({heading})")
            failed.append((number, heading))
            break
        # A notebook closes the figures that plt.show() has shown. This runner does the same.
        import matplotlib.pyplot as plt
        plt.close("all")
        print(f"[OK] cell {number} in {time.time() - started:.1f} s")

    import cube_explorer.api as api
    code = "\n".join(all_code)
    not_called = [name for name in api.__all__ if not re.search(rf"\bapi\.{re.escape(name)}\b", code)]
    print("\n" + "=" * 70)
    print(f"{len(api.__all__) - len(not_called)} of {len(api.__all__)} public names are called in the notebook.")
    print("Not called:", ", ".join(not_called) if not_called else "none")
    if failed:
        print(f"\n[ERROR] the notebook stopped at cell {failed[0][0]} ({failed[0][1]})")
        sys.exit(1)
    print("\n[OK] every cell of the notebook ran")


if __name__ == "__main__":
    main()
