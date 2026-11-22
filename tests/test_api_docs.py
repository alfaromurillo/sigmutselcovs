"""Every name the package exports documents its parameters, its
return value and an example; the offline examples run."""

import doctest
import inspect
import re

import pytest

import sigmutselcovs


def _section(doc, title):
    return re.search(rf"^{title}\n-{{3,}}$", doc, re.MULTILINE)


def _exported_callables():
    out = []
    for name in sigmutselcovs.__all__:
        obj = getattr(sigmutselcovs, name)
        if inspect.isclass(obj) or inspect.isfunction(obj):
            out.append((name, obj))
    return out


@pytest.mark.parametrize(
    "section", ["Parameters", "Returns", "Examples"]
)
def test_exported_names_document_each_section(section):
    missing = []
    for name, obj in _exported_callables():
        doc = inspect.getdoc(obj) or ""
        if inspect.isclass(obj):
            # A class shows an example; its fields are its parameters.
            if section != "Examples":
                continue
        elif (
            section == "Parameters"
            and not inspect.signature(obj).parameters
        ):
            continue
        if not _section(doc, section):
            missing.append(name)
    assert not missing, f"no {section} section: {missing}"


def test_offline_examples_run():
    """The covariate checks' examples need no network or data."""
    from sigmutselcovs import covariates_checks

    result = doctest.testmod(
        covariates_checks,
        optionflags=doctest.ELLIPSIS | doctest.NORMALIZE_WHITESPACE,
    )
    assert result.attempted > 0
    assert result.failed == 0


def test_api_reference_is_current():
    """docs/api.md is generated: python scripts/build_api_reference.py"""
    import subprocess
    import sys
    from pathlib import Path

    script = (
        Path(__file__).resolve().parent.parent
        / "scripts"
        / "build_api_reference.py"
    )
    done = subprocess.run(
        [sys.executable, str(script), "--check"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert done.returncode == 0, done.stdout + done.stderr
