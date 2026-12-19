"""Every function of balsel and of the helper scripts has a docstring that says what it does and
describes each of its inputs in an "Args:" section (Google style).
"""

import ast
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
FILES = sorted(
    [
        *ROOT.glob("src/balsel/*.py"),
        *ROOT.glob("scripts/**/*.py"),
        *ROOT.glob("example/build/*.py"),
        ROOT / "tests/unit/balsel_helpers.py",
    ]
)


def documented_args(doc: str) -> set[str]:
    """Names listed in the "Args:" section of a Google-style docstring.

    Args:
        doc: the docstring.
    """
    match = re.search(
        r"^\s*Args:\s*\n(.*?)(?:^\s*\n|^\s*(?:Returns|Yields|Raises|Note|Example)s?:|\Z)", doc, re.S | re.M
    )
    if not match:
        return set()
    return {
        m.group(1).lstrip("*") for m in re.finditer(r"^\s+(\*{0,2}\w+)(?: \([^)]*\))?:", match.group(1), re.M)
    }


def functions(path: Path):
    """Every function and method defined in ``path``, nested ones included.

    Args:
        path: a Python file.
    """
    tree = ast.parse(path.read_text(encoding="utf-8"))
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            yield node


def parameters(func) -> list[str]:
    """Parameter names of a function definition, without ``self`` and ``cls``.

    Args:
        func: an ``ast.FunctionDef``.
    """
    a = func.args
    names = [p.arg for p in (*a.posonlyargs, *a.args, *a.kwonlyargs)]
    names += [p.arg for p in (a.vararg, a.kwarg) if p is not None]
    return [n for n in names if n not in ("self", "cls")]


@pytest.mark.parametrize("path", FILES, ids=lambda p: str(p.relative_to(ROOT)))
def test_every_function_documents_its_inputs(path):
    problems = []
    for func in functions(path):
        doc = ast.get_docstring(func)
        where = f"{path.relative_to(ROOT)}:{func.lineno} {func.name}"
        if not doc:
            problems.append(f"{where}: no docstring")
            continue
        missing = [p for p in parameters(func) if p not in documented_args(doc)]
        if missing:
            problems.append(f"{where}: inputs not described: {', '.join(missing)}")
    assert not problems, "\n".join(problems)
