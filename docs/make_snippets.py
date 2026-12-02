#!/usr/bin/env python
"""
Make the code examples of the user guide
========================================

The code of the user guide is not written by hand. It comes from the cells of
notebooks/api_tutorial.ipynb, which test_api_notebook.py runs, so an example cannot become wrong
without a test failing.

A cell goes into the guide when it has the tag "docs:<name>" (in Jupyter: View > Cell Toolbar > Tags).
A cell can have several tags. The tool makes one file for each name, with the code of its cells in
the order of the notebook. The pages of the guide include these files with `literalinclude`.

The tool removes the test lines from a snippet: the `check(...)` calls, and the comment lines right
above them. A `for` or `if` block that holds only `check(...)` calls goes too.

Two kinds of files are in docs/_snippets/:
    <name>.py        the code. docs/conf.py makes these files at every docs build, so they are always the
                     code of the notebook. They are not committed (see .gitignore)
    <name>.out.txt   the lines that the cells print. These come from a run of the notebook, which takes
                     about 10 minutes, so they are committed. Make them again when the notebook changes

Run:
    python docs/make_snippets.py             write docs/_snippets/<name>.py (the docs build does this)
    python docs/make_snippets.py --outputs   run the notebook and write docs/_snippets/<name>.out.txt
    python docs/make_snippets.py --check     write nothing. Exit with 1 if a page includes a snippet that has
                                             no tagged cell, or an output file that does not exist, or has a
                                             `code-block:: python` that someone wrote by hand
"""

import argparse
import ast
import json
import os
import re
import sys
import time
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
NOTEBOOK = ROOT / "notebooks" / "api_tutorial.ipynb"
SNIPPETS = ROOT / "docs" / "_snippets"
PAGES = (sorted((ROOT / "docs").glob("*.rst")) + sorted((ROOT / "docs" / "user_guide").glob("*.rst"))
         + sorted((ROOT / "docs" / "reference").glob("*.rst")))
TAG_PREFIX = "docs:"
# Snippets whose printed lines are not saved. The setup cell prints the output folder, a path of this computer.
NO_OUTPUT = {"setup"}


def load_cells():
    """Read the cells of the tutorial notebook.

    Args:
        None

    Returns:
        list: The cells, as dicts of the notebook file.
    """
    return json.loads(NOTEBOOK.read_text(encoding="utf-8"))["cells"]


def snippet_names(cell):
    """Give the snippet names in the tags of a cell.

    Args:
        cell (dict): A cell of the notebook.

    Returns:
        list: The names, without the "docs:" prefix. Empty if the cell has no such tag.
    """
    tags = cell.get("metadata", {}).get("tags", [])
    return [tag[len(TAG_PREFIX):] for tag in tags if tag.startswith(TAG_PREFIX)]


def is_test_only(node):
    """Tell if a statement is only for the test.

    Args:
        node (ast.stmt): A statement of the top level of a cell.

    Returns:
        bool: True for a `check(...)` call, and for a `for`, `while`, `if` or `with` block that holds only such calls.
    """
    if isinstance(node, ast.Expr) and isinstance(node.value, ast.Call):
        return isinstance(node.value.func, ast.Name) and node.value.func.id == "check"
    if isinstance(node, (ast.For, ast.While, ast.If, ast.With)) and not getattr(node, "orelse", None):
        return all(is_test_only(child) for child in node.body)
    return False


def strip_checks(source):
    """Remove the test lines from the code of a cell.

    Args:
        source (str): The code of the cell.

    Returns:
        str: The code without the `check(...)` statements and the comment lines right above them.
    """
    lines = source.splitlines()
    dropped = set()
    for node in ast.parse(source).body:
        if is_test_only(node):
            first = node.lineno
            while first > 1 and lines[first - 2].lstrip().startswith("#"):
                first -= 1
            dropped.update(range(first, node.end_lineno + 1))
    text = "\n".join(line for number, line in enumerate(lines, start=1) if number not in dropped)
    return re.sub(r"\n{3,}", "\n\n", text).strip("\n") + "\n"


def build_snippets(cells):
    """Build the text of every snippet.

    Args:
        cells (list): The cells of the notebook.

    Returns:
        dict: {name: code}. The code of a name is the code of its cells, in the order of the notebook.
    """
    parts = {}
    for cell in cells:
        if cell["cell_type"] == "code":
            for name in snippet_names(cell):
                parts.setdefault(name, []).append(strip_checks("".join(cell["source"])))
    return {name: "\n".join(texts) for name, texts in parts.items()}


def run_notebook(cells):
    """Run the cells of the notebook and collect the lines that the tagged cells print.

    Args:
        cells (list): The cells of the notebook.

    Returns:
        dict: {name: text}. Only the `print` calls of the cell are in the text, not the log lines of the library.

    Raises:
        RuntimeError: if a cell fails, or a text has the path of this computer in it.
    """
    os.environ.setdefault("MPLBACKEND", "Agg")
    sys.path.insert(0, str(ROOT))
    import matplotlib.pyplot as plt

    namespace = {"__name__": "__main__"}
    collected = {}
    for number, cell in enumerate(cells, start=1):
        if cell["cell_type"] != "code":
            continue
        printed = []

        def captured_print(*args, sep=" ", end="\n", **kwargs):
            # The "[OK] ..." lines of check() are for the test, not for the guide.
            if sys._getframe(1).f_code.co_name == "check":
                return
            printed.append(sep.join(str(arg) for arg in args) + end)

        namespace["print"] = captured_print
        started = time.time()
        try:
            exec(compile("".join(cell["source"]), f"api_tutorial.ipynb cell {number}", "exec"), namespace)
        except Exception as error:
            traceback.print_exc()
            raise RuntimeError(f"cell {number} failed") from error
        plt.close("all")
        print(f"[OK] cell {number} in {time.time() - started:.1f} s", file=sys.stderr)
        for name in snippet_names(cell):
            if name not in NO_OUTPUT:
                collected.setdefault(name, []).append("".join(printed))
    texts = {}
    for name, chunks in collected.items():
        text = "".join(chunks).rstrip("\n")
        if not text:
            continue
        if str(ROOT) in text or "Users" in text:
            raise RuntimeError(f"The output of '{name}' has a path of this computer in it.")
        texts[name] = text + "\n"
    return texts


def write_code(snippets):
    """Write the .py snippet files, and remove the .py files of names that no longer exist.

    Args:
        snippets (dict): {name: code}.

    Returns:
        None
    """
    SNIPPETS.mkdir(exist_ok=True)
    for name, code in snippets.items():
        (SNIPPETS / f"{name}.py").write_text(code, encoding="utf-8", newline="\n")
    for path in SNIPPETS.glob("*.py"):
        if path.stem not in snippets:
            path.unlink()


def generate_code():
    """Make the .py snippet files from the notebook. docs/conf.py calls this at the start of every docs build.

    Args:
        None

    Returns:
        dict: {name: code} of the snippets that were written.

    Raises:
        FileNotFoundError: if the notebook does not exist.
    """
    snippets = build_snippets(load_cells())
    write_code(snippets)
    return snippets


def included_outputs():
    """Find the output files that the pages include.

    Args:
        None

    Returns:
        set: The names (without ".out.txt") that a `literalinclude` of a page uses.
    """
    names = set()
    for page in PAGES:
        for target in re.findall(r"^\s*\.\. literalinclude:: (\S+\.out\.txt)", page.read_text(encoding="utf-8"), flags=re.M):
            names.add(Path(target).name[: -len(".out.txt")])
    return names


def write_outputs(outputs):
    """Write the .out.txt files that a page includes, and remove all the other .out.txt files.

    Args:
        outputs (dict): {name: text} of the printed lines of every tagged cell.

    Returns:
        list: The names that were written. A name that a page includes but that printed nothing is not in it.
    """
    SNIPPETS.mkdir(exist_ok=True)
    for path in SNIPPETS.glob("*.out.txt"):
        path.unlink()
    used = included_outputs()
    written = []
    for name, text in outputs.items():
        if name in used:
            (SNIPPETS / f"{name}.out.txt").write_text(text, encoding="utf-8", newline="\n")
            written.append(name)
    return written


def find_problems(snippets):
    """Look for the faults that --check reports.

    Args:
        snippets (dict): {name: code} that the notebook gives now.

    Returns:
        list: One text for each fault.
    """
    problems = []
    for page in PAGES:
        label = page.relative_to(ROOT)
        text = page.read_text(encoding="utf-8")
        if re.search(r"^\s*\.\. (code-block|code|sourcecode):: python", text, flags=re.M):
            problems.append(f"{label} has a hand-written python code block. Use a snippet.")
        for target in re.findall(r"^\s*\.\. literalinclude:: (\S+)", text, flags=re.M):
            path = (page.parent / target).resolve()
            if path.parent != SNIPPETS.resolve():
                if not path.exists():
                    problems.append(f"{label} includes {target}, which does not exist.")
                continue
            is_output = path.name.endswith(".out.txt")
            name = path.name[: -len(".out.txt")] if is_output else path.stem
            if name not in snippets:
                problems.append(f"{label} includes {target}, but no cell of the notebook has the tag docs:{name}.")
            elif is_output and not path.exists():
                problems.append(f"{label} includes {target}, which does not exist. Run docs/make_snippets.py --outputs.")
    used = included_outputs()
    for path in SNIPPETS.glob("*.out.txt"):
        name = path.name[: -len(".out.txt")]
        if name not in snippets:
            problems.append(f"docs/_snippets/{path.name} has no tagged cell in the notebook.")
        elif name not in used:
            problems.append(f"docs/_snippets/{path.name} is not included by any page. Delete it.")
    return problems


def main():
    """Make the snippet files, or check them.

    Args:
        None

    Returns:
        None
    """
    parser = argparse.ArgumentParser(description="Make the code examples of the user guide from the tutorial notebook.")
    parser.add_argument("--outputs", action="store_true", help="run the notebook and write the printed lines")
    parser.add_argument("--check", action="store_true", help="write nothing, and report the faults")
    arguments = parser.parse_args()

    cells = load_cells()
    snippets = build_snippets(cells)
    if arguments.check:
        problems = find_problems(snippets)
        for problem in problems:
            print(f"[ERROR] {problem}")
        if problems:
            sys.exit(1)
        print(f"[OK] the pages use {len(snippets)} snippets of the notebook, and have no hand-written python code.")
        return
    if arguments.outputs:
        written = write_outputs(run_notebook(cells))
        print(f"[OK] wrote {len(written)} output files, the ones that the pages include")
        return
    write_code(snippets)
    print(f"[OK] wrote {len(snippets)} snippets")


if __name__ == "__main__":
    main()
