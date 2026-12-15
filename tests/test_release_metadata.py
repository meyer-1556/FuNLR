"""Lightweight release checks: no scientific tools or package installation needed."""
import ast
from pathlib import Path
import re
import tomllib

ROOT = Path(__file__).resolve().parents[1]


def read(relative):
    return (ROOT / relative).read_text(encoding="utf-8")


def assignment(relative, name):
    """Read a literal assignment without importing the installer or application."""
    tree = ast.parse(read(relative))
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(
            isinstance(target, ast.Name) and target.id == name for target in node.targets
        ):
            return ast.literal_eval(node.value)
    raise AssertionError(f"{relative}: missing {name}")


def test_distribution_versions_agree():
    expected = tomllib.loads(read("pyproject.toml"))["project"]["version"]
    assert assignment("src/funlr/__init__.py", "__version__") == expected
    assert assignment("install.py", "VERSION") == expected
    declarations = {
        "CITATION.cff": r'^version:\s*([^\s]+)',
        "Dockerfile": r'org\.opencontainers\.image\.version="([^"]+)"',
        "Apptainer.def": r'org\.opencontainers\.image\.version\s+(\S+)',
        "packaging/conda/meta.yaml": r'{%\s*set version = "([^"]+)"',
        "packaging/conda/README.md": r'\bfunlr=([0-9][^\s]+)',
    }
    for path, pattern in declarations.items():
        assert re.findall(pattern, read(path), re.MULTILINE) == [expected], path


def test_current_reader_guides_identify_the_distribution():
    version = tomllib.loads(read("pyproject.toml"))["project"]["version"]
    for path in ("README.md", "docs/RELEASE_NOTES.md", "docs/VALIDATION.md", "CHANGELOG.md"):
        assert version in "\n".join(read(path).splitlines()[:12]), path
