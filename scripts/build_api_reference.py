#!/usr/bin/env python3
"""Write docs/api.md, the API reference, from the code itself.

Every name ``sigmutselcovs`` exports (``__all__``), grouped by module,
with its signature read by ``inspect.signature`` (so every default is
the code's) and its docstring.

Usage::

    python scripts/build_api_reference.py          # rewrite docs/api.md
    python scripts/build_api_reference.py --check  # exit 1 if stale
"""

import argparse
import inspect
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
OUTPUT = REPO_ROOT / "docs" / "api.md"

# Workflow order of the modules; an exported name of another module
# goes at the end.
MODULE_ORDER = [
    ("Fetching published matrices", ["fetch", "basis"]),
    ("Building from raw data", ["registry", "download", "builder", "paths"]),
    ("Checking", ["validate", "covariates_checks", "updates"]),
    ("Publishing (maintainers)", ["pca_artifact", "publish"]),
]


def signature_of(name, obj):
    target = obj.__init__ if inspect.isclass(obj) else obj
    try:
        sig = inspect.signature(target)
    except (TypeError, ValueError):
        return name
    params = [
        p for p in sig.parameters.values() if p.name not in ("self", "cls")
    ]
    sig = sig.replace(parameters=params, return_annotation=sig.empty)
    text = f"{name}{sig}"
    if len(text) <= 70:
        return text
    return "\n".join([f"{name}("] + [f"    {p}," for p in params] + [")"])


def render():
    import sigmutselcovs

    by_module = {}
    for name in sorted(sigmutselcovs.__all__):
        obj = getattr(sigmutselcovs, name)
        if not (inspect.isclass(obj) or inspect.isfunction(obj)):
            continue
        module = obj.__module__.removeprefix("sigmutselcovs.")
        by_module.setdefault(module, []).append((name, obj))
    out = [
        "# sigmutselcovs API reference",
        "",
        "Generated from the code by `scripts/build_api_reference.py`; "
        "do not edit by hand. Every exported name, with its signature "
        "(defaults as the code has them) and docstring.",
        "",
    ]
    placed = set()
    sections = [
        (title, [m for m in mods if m in by_module])
        for title, mods in MODULE_ORDER
    ]
    rest = sorted(set(by_module) - {m for _, ms in MODULE_ORDER for m in ms})
    if rest:
        sections.append(("Other", rest))
    for title, modules in sections:
        out += [f"## {title}", ""]
        for module in modules:
            for name, obj in by_module[module]:
                placed.add(name)
                out += [
                    f"### `{name}` (`sigmutselcovs.{module}`)",
                    "",
                    "```python",
                    signature_of(name, obj),
                    "```",
                    "",
                    "```text",
                    (inspect.getdoc(obj) or "(no docstring)").rstrip(),
                    "```",
                    "",
                ]
    return "\n".join(out).rstrip() + "\n"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args(argv)
    text = render()
    if args.check:
        if not OUTPUT.exists() or OUTPUT.read_text() != text:
            print(
                f"{OUTPUT.relative_to(REPO_ROOT)} is stale: run "
                "python scripts/build_api_reference.py"
            )
            return 1
        return 0
    OUTPUT.parent.mkdir(exist_ok=True)
    OUTPUT.write_text(text)
    print(f"wrote {OUTPUT.relative_to(REPO_ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
