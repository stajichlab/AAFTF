"""Check the AGENTS.md subcommand reference against the code it documents.

AGENTS.md is the single source of the coding-agent instructions, and its "Module `run()`
Parameters" and "Subcommand Reference" sections are long single-line entries that are easy to
leave behind when a signature changes. These tests compare them with the parsers registered by
``aaftf._menu.register_subcommands`` and with the real ``run()`` signatures, so a parameter that
is added, removed or renamed fails here instead of quietly going stale.

Only the structural claims are checked: which subcommands exist, and which keyword parameters
each ``run()`` takes. The prose after each parameter list is not checked.

No external bioinformatics tools are invoked.
"""

import argparse
import inspect
import re
from pathlib import Path

import pytest

from aaftf._menu import register_subcommands

pytestmark = pytest.mark.unit

AGENTS_MD = Path(__file__).resolve().parent.parent / "AGENTS.md"


def _subcommand_run_functions() -> dict[str, object]:
    """Map each registered subcommand to the run() function its parser binds."""
    subparsers = register_subcommands(argparse.ArgumentParser())
    return {name: parser.get_default("func") for name, parser in subparsers.choices.items()}


def _agents_md_section(title: str) -> str:
    """Return the body of the AGENTS.md section with this heading."""
    text = AGENTS_MD.read_text()
    assert f"## {title}" in text, f"AGENTS.md has no '## {title}' section"
    return text.split(f"## {title}", 1)[1].split("\n## ", 1)[0]


def _documented_params(entry: str) -> list[str]:
    """Parse the leading ``param``, ``param``, ... list of one AGENTS.md entry.

    The list ends at the first text that is not a backticked name or a separator; a
    parenthesised aside (``method`` (required, no default)) is skipped, including any
    backticked names inside it.
    """
    params: list[str] = []
    i = 0
    while i < len(entry):
        if params and entry.startswith(" (", i):
            i += 1
            continue
        if entry[i] == "(":
            depth = 0
            while i < len(entry):
                if entry[i] == "(":
                    depth += 1
                elif entry[i] == ")":
                    depth -= 1
                    if depth == 0:
                        i += 1
                        break
                i += 1
            continue
        name = re.match(r"`([a-z_][a-z0-9_]*)`", entry[i:])
        if name:
            params.append(name.group(1))
            i += name.end()
            continue
        if params and entry.startswith(", ", i):
            i += 2
            continue
        break
    return params


def _documented_param_lists() -> dict[str, list[str]]:
    """Map each subcommand named in "Module `run()` Parameters" to its documented parameters."""
    section = _agents_md_section("Module `run()` Parameters")
    entries = re.findall(r"^- \*\*([a-z_]+)\*\*[^:]*: (.*)$", section, re.M)
    return {name: _documented_params(body) for name, body in entries}


def _actual_params(func) -> list[str]:
    """Keyword parameters of a run() function, without the trailing **kwargs."""
    return [name for name, p in inspect.signature(func).parameters.items() if p.kind is not p.VAR_KEYWORD]


RUN_FUNCTIONS = _subcommand_run_functions()


class TestRunParameters:
    """The parameter lists in AGENTS.md match the run() signatures exactly, in order."""

    def test_every_subcommand_has_an_entry(self):
        documented = _documented_param_lists()
        assert sorted(documented) == sorted(RUN_FUNCTIONS), "AGENTS.md and the parsers disagree on which subcommands exist"

    @pytest.mark.parametrize("subcommand", sorted(RUN_FUNCTIONS))
    def test_documented_parameters_match_the_signature(self, subcommand):
        documented = _documented_param_lists()[subcommand]
        actual = _actual_params(RUN_FUNCTIONS[subcommand])
        assert documented == actual, f"AGENTS.md '- **{subcommand}**:' lists {documented}, but {RUN_FUNCTIONS[subcommand].__module__}.{RUN_FUNCTIONS[subcommand].__name__}() takes {actual}"

    def test_the_parser_is_not_trivially_permissive(self):
        """A wrong list must fail: the parser stops at the first word that is not a parameter."""
        assert _documented_params("`a`, `b`, `c`. Prose with `d` in it") == ["a", "b", "c"]
        assert _documented_params("`a` (an aside with `x`), `b`") == ["a", "b"]
        assert _documented_params("`a`, `b` (required, no default), `c`") == ["a", "b", "c"]
        assert _documented_params("no parameters here") == []


class TestSubcommandReference:
    """The "Subcommand Reference" table lists every subcommand and its module."""

    def _rows(self) -> dict[str, str]:
        section = _agents_md_section("Subcommand Reference")
        rows = re.findall(r"^\| `([a-z_]+)` \| `([^`]+)`", section, re.M)
        return dict(rows)

    def test_table_lists_every_subcommand(self):
        assert sorted(self._rows()) == sorted(RUN_FUNCTIONS)

    @pytest.mark.parametrize("subcommand", sorted(RUN_FUNCTIONS))
    def test_module_column_names_the_module_that_defines_run(self, subcommand):
        documented = self._rows()[subcommand]
        actual = RUN_FUNCTIONS[subcommand].__module__.replace(".", "/") + ".py"
        assert actual in documented, f"AGENTS.md says `{subcommand}` lives in {documented}, but its run() is in {actual}"
