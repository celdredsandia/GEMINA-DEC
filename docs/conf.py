"""Sphinx configuration for the GEMINA-DEC documentation.

The guide pages are MyST Markdown. The C++ API is extracted by Doxygen
(``Doxyfile``) into XML, rendered by Breathe, and organised into one page per
class and file by Exhale. The Python workflow package is documented with
``autodoc``/``autosummary`` from its docstrings.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

DOCS_DIR = Path(__file__).parent.resolve()
REPO_ROOT = DOCS_DIR.parent

# The workflow package is importable from the source tree without installing it.
sys.path.insert(0, str(REPO_ROOT / "workflows"))

# -- Project information ------------------------------------------------------

project = "GEMINA-DEC"
author = "GEMINA-DEC developers"
copyright = "2026, GEMINA-DEC developers"
release = "0.1.0"
version = "0.1"

# -- General configuration ----------------------------------------------------

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.napoleon",
    "sphinx.ext.mathjax",
    "sphinx.ext.viewcode",
    "breathe",
    "exhale",
    "myst_parser",
    "sphinx_copybutton",
]
myst_enable_extensions = ["dollarmath", "colon_fence", "deflist"]
myst_heading_anchors = 3
source_suffix = {".rst": "restructuredtext", ".md": "markdown"}
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store", "README.md"]

# Every unresolved cross-reference is a warning (CI runs with -W).
nitpicky = True
nitpick_ignore = [
    # Breathe does not emit namespace targets for qualified names.
    ("cpp:identifier", "gemina"),
    ("cpp:identifier", "kernels"),
    ("cpp:identifier", "gemina::kernels"),
    ("cpp:identifier", "std"),
    ("cpp:identifier", "std::size_t"),
    ("cpp:identifier", "size_t"),
    # Nested type aliases (InitialCondition::VectorFunction, Registry::Factory) used unqualified.
    ("cpp:identifier", "VectorFunction"),
    ("cpp:identifier", "Factory"),
]
# DecLib++, PETSc, MPI, yaml-cpp and the standard library have no inventory to link to.
nitpick_ignore_regex = [
    ("cpp:identifier", r"declib(::.*)?"),
    ("cpp:identifier", r"(Dual|HyperDual)"), # its number types, which namespace gemina uses by their names
    ("cpp:identifier", r"(Vec|Mat|MatType|DM|IS|SNES|KSP|PC|MPI_Comm|PetscScalar|PetscReal|PetscInt|Petsc[A-Za-z]+)"),
    ("cpp:identifier", r"YAML(::.*)?"),
    ("cpp:identifier", r"std::.*|__builtin_.*"),
    ("py:class", r"(argparse|os|pathlib|collections\.abc|typing|numpy)\..*"),
]

# Exhale gives a nested struct (EnergyConserving::Options) a page of its own
# while Breathe also lists it on its parent's page; Sphinx reports the second
# declaration as a duplicate. The two are the same declaration.
suppress_warnings = ["duplicate_declaration.cpp"]

default_role = "code"
# Literal blocks without a language (docstring examples) are not highlighted.
highlight_language = "none"

# -- Doxygen ------------------------------------------------------------------
# Run Doxygen here, so that local builds and CI use the same Doxyfile.

DOXYGEN_XML = DOCS_DIR / "_build" / "doxygen" / "xml"


def _run_doxygen() -> None:
    (DOCS_DIR / "_build" / "doxygen").mkdir(parents=True, exist_ok=True)
    try:
        subprocess.run(["doxygen", "Doxyfile"], cwd=DOCS_DIR, check=True)
    except FileNotFoundError as exc:
        raise RuntimeError("doxygen not found on PATH; it is required to build the C++ API pages") from exc


if os.environ.get("GEMINA_SKIP_DOXYGEN") != "1":
    _run_doxygen()

# -- Breathe and Exhale -------------------------------------------------------

breathe_projects = {"GEMINA-DEC": str(DOXYGEN_XML)}
breathe_default_project = "GEMINA-DEC"
breathe_default_members = ("members",)
breathe_show_include = True

exhale_args = {
    "containmentFolder": "./api/cpp",
    "rootFileName": "library_root.rst",
    "rootFileTitle": "C++ API reference",
    "doxygenStripFromPath": str(REPO_ROOT / "include"),
    "createTreeView": False,
    "exhaleExecutesDoxygen": False,
    "fullToctreeMaxDepth": 2,
    "afterTitleDescription": (
        "Generated from the Doxygen comments in ``include/gemina``. "
        "Start with :cpp:class:`gemina::MetriplecticSystem`, :cpp:class:`gemina::PoissonBracket`, "
        ":cpp:class:`gemina::Hamiltonian` and :cpp:class:`gemina::Integrator`."
    ),
    "contentsDirectives": False,
}

# -- autodoc / autosummary (Python workflows) ---------------------------------

autosummary_generate = True
autosummary_imported_members = False
autodoc_typehints = "description"
autodoc_member_order = "bysource"
autodoc_default_options = {"members": True, "show-inheritance": True, "undoc-members": False}
napoleon_google_docstring = True
napoleon_numpy_docstring = True

# -- HTML output --------------------------------------------------------------

html_theme = "furo"
html_title = f"GEMINA-DEC {release}"
html_theme_options = {
    "source_repository": "https://github.com/celdredsandia/GEMINA-DEC",
    "source_branch": "main",
    "source_directory": "docs/",
}
