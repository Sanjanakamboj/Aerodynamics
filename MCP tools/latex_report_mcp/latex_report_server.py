#!/usr/bin/env python3
"""Standalone MCP server: write a structured report in LaTeX and return a PDF.

Exposes two tools over stdio:

  * ``write_report``    - assemble a sectioned report from structured JSON
                          (title / author / abstract / sections / figures /
                          tables), compile it, and return the PDF path.
  * ``compile_latex``   - escape hatch: compile a raw LaTeX string (full
                          document or just a body) straight to PDF.

Section bodies accept light Markdown (paragraphs, ``-``/``*`` bullet lists,
``1.`` numbered lists, ``**bold**``, ``*italic*``, ``` `code` ```), and any
``$ ... $`` / ``$$ ... $$`` math is passed through to LaTeX untouched.

Requires a TeX toolchain on PATH (``latexmk`` preferred, else ``pdflatex``).
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import json
import datetime
from typing import List, Optional, Any

from pydantic import BaseModel, Field
from mcp.server.fastmcp import FastMCP

mcp = FastMCP("latex_report")

# Where reports land when the caller does not give an absolute output_dir.
DEFAULT_ROOT = os.environ.get("LATEX_REPORT_DIR", os.path.join(os.getcwd(), "latex_reports"))


# --------------------------------------------------------------------------- #
# Escaping / formatting helpers
# --------------------------------------------------------------------------- #
_UNI = [("°", r"$^\circ$"), ("±", r"$\pm$"), ("×", r"$\times$"), ("·", r"$\cdot$"),
        ("→", r"$\to$"), ("≤", r"$\le$"), ("≥", r"$\ge$"), ("≈", r"$\approx$"),
        ("≠", r"$\neq$"), ("∞", r"$\infty$"), ("µ", r"$\mu$"), ("Ω", r"$\Omega$"),
        ("²", r"$^2$"), ("³", r"$^3$"), ("—", "---"), ("–", "--"),
        ("“", "``"), ("”", "''"), ("‘", "`"), ("’", "'")]

# Greek letters -> inline math, applied only to free text (not inside $...$).
_GREEK = ["alpha", "beta", "gamma", "delta", "epsilon", "zeta", "eta", "theta",
          "iota", "kappa", "lambda", "mu", "nu", "xi", "pi", "rho", "sigma",
          "tau", "phi", "chi", "psi", "omega", "Gamma", "Delta", "Theta",
          "Lambda", "Xi", "Pi", "Sigma", "Phi", "Psi", "Omega"]
_GREEK_MAP = {}
_greek_unicode = "αβγδεζηθικλμνξπρστφχψω"
for _i, _name in enumerate(_GREEK[:len(_greek_unicode)]):
    _GREEK_MAP[_greek_unicode[_i]] = r"$\%s$" % _name
for _u, _n in zip("ΓΔΘΛΞΠΣΦΨΩ", ["Gamma", "Delta", "Theta", "Lambda", "Xi",
                                  "Pi", "Sigma", "Phi", "Psi", "Omega"]):
    _GREEK_MAP[_u] = r"$\%s$" % _n

_SPECIAL = (("\\", r"\textbackslash{}"), ("{", r"\{"), ("}", r"\}"),
            ("_", r"\_"), ("%", r"\%"), ("#", r"\#"), ("&", r"\&"),
            ("$", r"\$"), ("~", r"\textasciitilde{}"), ("^", r"\textasciicircum{}"))


def _escape(s: str) -> str:
    """Full escape of LaTeX specials, then unicode/greek -> math substitution.

    Use on text that contains NO intentional LaTeX or math (titles, captions)."""
    s = str(s)
    for a, b in _SPECIAL:
        s = s.replace(a, b)
    for a, b in _UNI:
        s = s.replace(a, b)
    for a, b in _GREEK_MAP.items():
        s = s.replace(a, b)
    return s


_MATH_RE = re.compile(r"(\$\$.*?\$\$|\$.*?\$)", re.DOTALL)
_BOLD_RE = re.compile(r"\*\*(.+?)\*\*")
_ITAL_RE = re.compile(r"(?<!\*)\*(?!\s)(.+?)(?<!\s)\*(?!\*)")
_CODE_RE = re.compile(r"`(.+?)`")
_LINK_RE = re.compile(r"\[([^\]]+)\]\(([^)]+)\)")


def _inline(text: str) -> str:
    """Render one line of light Markdown to LaTeX, protecting ``$...$`` math."""
    parts = _MATH_RE.split(text)
    out = []
    for i, part in enumerate(parts):
        if i % 2 == 1:            # odd parts are the captured math spans
            out.append(part)      # passed through verbatim
            continue
        # code spans first so their contents are not markdown/escape-mangled
        chunks = []
        last = 0
        for m in _CODE_RE.finditer(part):
            chunks.append(("text", part[last:m.start()]))
            chunks.append(("code", m.group(1)))
            last = m.end()
        chunks.append(("text", part[last:]))
        rendered = []
        for kind, val in chunks:
            if kind == "code":
                rendered.append(r"\texttt{%s}" % _escape(val))
            else:
                val = _LINK_RE.sub(r"\\href{\2}{\1}", val)  # before escaping
                # protect href payloads from escaping by tokenising
                hrefs = []
                def _stash(m):
                    hrefs.append(m.group(0))
                    return "\0HREF%d\0" % (len(hrefs) - 1)
                val = re.sub(r"\\href\{[^}]*\}\{[^}]*\}", _stash, val)
                val = _escape(val)
                val = _BOLD_RE.sub(r"\\textbf{\1}", val)
                val = _ITAL_RE.sub(r"\\textit{\1}", val)
                for j, h in enumerate(hrefs):
                    val = val.replace("\0HREF%d\0" % j, h)
                rendered.append(val)
        out.append("".join(rendered))
    return "".join(out)


def _render_body(body: str) -> str:
    """Turn a Markdown-lite body into LaTeX: paragraphs + bullet/numbered lists."""
    if not body:
        return ""
    blocks = re.split(r"\n\s*\n", body.strip())
    pieces = []
    for block in blocks:
        lines = [ln.rstrip() for ln in block.splitlines() if ln.strip()]
        if not lines:
            continue
        if all(re.match(r"^[-*]\s+", ln) for ln in lines):
            items = [_inline(re.sub(r"^[-*]\s+", "", ln)) for ln in lines]
            pieces.append("\\begin{itemize}\n" +
                          "\n".join(r"\item " + it for it in items) +
                          "\n\\end{itemize}")
        elif all(re.match(r"^\d+[.)]\s+", ln) for ln in lines):
            items = [_inline(re.sub(r"^\d+[.)]\s+", "", ln)) for ln in lines]
            pieces.append("\\begin{enumerate}\n" +
                          "\n".join(r"\item " + it for it in items) +
                          "\n\\end{enumerate}")
        else:
            pieces.append(_inline(" ".join(lines)))
    return "\n\n".join(pieces)


# --------------------------------------------------------------------------- #
# Input models
# --------------------------------------------------------------------------- #
class Figure(BaseModel):
    path: str = Field(..., description="Path to an image file (pdf/png/jpg). "
                      "Relative paths resolve against the caller's cwd.")
    caption: Optional[str] = None
    label: Optional[str] = None
    width: float = Field(0.8, description="Fraction of \\textwidth, 0-1.")


class Table(BaseModel):
    rows: List[List[str]] = Field(..., description="Body rows (list of cell lists).")
    header: Optional[List[str]] = Field(None, description="Optional header row.")
    caption: Optional[str] = None
    label: Optional[str] = None
    colspec: Optional[str] = Field(None, description="LaTeX column spec, e.g. 'lrr'. "
                                   "Defaults to left col + right-aligned rest.")


class Section(BaseModel):
    heading: str
    level: int = Field(1, ge=1, le=3, description="1=section, 2=subsection, 3=subsubsection.")
    body: Optional[str] = Field(None, description="Markdown-lite text. Math in $...$ "
                                "passes through untouched.")
    figures: List[Figure] = Field(default_factory=list)
    tables: List[Table] = Field(default_factory=list)


class ReportSpec(BaseModel):
    title: str
    author: Optional[str] = None
    date: Optional[str] = Field(None, description="Defaults to today; pass '' to omit.")
    abstract: Optional[str] = None
    sections: List[Section] = Field(default_factory=list)
    figures: List[Figure] = Field(default_factory=list,
                                  description="Figures placed before the first section.")
    tables: List[Table] = Field(default_factory=list)
    toc: bool = Field(False, description="Include a table of contents.")
    number_sections: bool = Field(True, description="Number the sections.")
    documentclass: str = Field("article", description="article | report.")
    fontsize: str = Field("11pt")
    output_dir: Optional[str] = Field(None, description="Where to write the report folder. "
                                      "Defaults to ./latex_reports/<slug>.")
    basename: str = Field("report", description="Output file stem (report.tex/report.pdf).")
    compile_pdf: bool = True
    keep_aux: bool = Field(False, description="Keep .aux/.log/.out scratch files.")


# --------------------------------------------------------------------------- #
# LaTeX assembly
# --------------------------------------------------------------------------- #
_PREAMBLE = r"""\documentclass[%(fontsize)s,a4paper]{%(documentclass)s}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{lmodern}
\usepackage{graphicx}
\usepackage{amsmath,amssymb}
\usepackage[margin=1in]{geometry}
\usepackage{booktabs}
\usepackage{float}
\usepackage{caption}
\usepackage{subcaption}
\usepackage{enumitem}
\usepackage{xcolor}
\usepackage[colorlinks=true,linkcolor=black,urlcolor=blue,citecolor=black]{hyperref}
%(secnum)s
\title{%(title)s}
%(author)s
%(date)s
\begin{document}
\maketitle
"""

_LEVELS = {1: "section", 2: "subsection", 3: "subsubsection"}


def _fig_tex(fig: Figure, base_dir: str) -> str:
    path = fig.path
    if not os.path.isabs(path):
        path = os.path.abspath(path)
    out = [r"\begin{figure}[H]", r"\centering",
           r"\includegraphics[width=%g\textwidth]{%s}" % (max(0.05, min(fig.width, 1.0)), path)]
    if fig.caption:
        out.append(r"\caption{%s}" % _escape(fig.caption))
    if fig.label:
        out.append(r"\label{%s}" % re.sub(r"[^A-Za-z0-9:_-]", "-", fig.label))
    out.append(r"\end{figure}")
    return "\n".join(out)


def _table_tex(tbl: Table) -> str:
    ncol = len(tbl.header) if tbl.header else (len(tbl.rows[0]) if tbl.rows else 1)
    colspec = tbl.colspec or ("l" + "r" * (ncol - 1))
    out = [r"\begin{table}[H]", r"\centering",
           r"\begin{tabular}{%s}" % colspec, r"\toprule"]
    if tbl.header:
        out.append(" & ".join(r"\textbf{%s}" % _escape(h) for h in tbl.header) + r" \\")
        out.append(r"\midrule")
    for row in tbl.rows:
        out.append(" & ".join(_escape(c) for c in row) + r" \\")
    out += [r"\bottomrule", r"\end{tabular}"]
    if tbl.caption:
        out.append(r"\caption{%s}" % _escape(tbl.caption))
    if tbl.label:
        out.append(r"\label{%s}" % re.sub(r"[^A-Za-z0-9:_-]", "-", tbl.label))
    out.append(r"\end{table}")
    return "\n".join(out)


def _build_tex(spec: ReportSpec, base_dir: str) -> str:
    date = spec.date
    if date is None:
        date = datetime.date.today().isoformat()
    pre = _PREAMBLE % {
        "fontsize": spec.fontsize,
        "documentclass": spec.documentclass if spec.documentclass in ("article", "report") else "article",
        "title": _escape(spec.title),
        "author": (r"\author{%s}" % _escape(spec.author)) if spec.author else r"\author{}",
        "date": (r"\date{%s}" % _escape(date)) if date else r"\date{}",
        "secnum": "" if spec.number_sections else r"\setcounter{secnumdepth}{0}",
    }
    body = [pre]
    if spec.abstract:
        body.append(r"\begin{abstract}" + "\n" + _render_body(spec.abstract) + "\n" + r"\end{abstract}")
    if spec.toc:
        body.append(r"\tableofcontents" + "\n" + r"\newpage")
    for fig in spec.figures:
        body.append(_fig_tex(fig, base_dir))
    for tbl in spec.tables:
        body.append(_table_tex(tbl))
    for sec in spec.sections:
        cmd = _LEVELS.get(sec.level, "section")
        body.append("\\%s{%s}" % (cmd, _escape(sec.heading)))
        if sec.body:
            body.append(_render_body(sec.body))
        for fig in sec.figures:
            body.append(_fig_tex(fig, base_dir))
        for tbl in sec.tables:
            body.append(_table_tex(tbl))
    body.append(r"\end{document}")
    return "\n\n".join(body)


# --------------------------------------------------------------------------- #
# Compilation
# --------------------------------------------------------------------------- #
def _compile(tex_path: str, out_dir: str, basename: str, keep_aux: bool) -> dict:
    out: dict = {"tex": tex_path, "compiled": False, "pdf": None}
    engine = shutil.which("latexmk") or shutil.which("pdflatex")
    if not engine:
        out["error"] = "no latexmk/pdflatex on PATH; .tex written but not compiled"
        return out
    texname = os.path.basename(tex_path)
    if engine.endswith("latexmk"):
        cmd = [engine, "-pdf", "-interaction=nonstopmode", "-halt-on-error", texname]
        runs = 1
    else:
        cmd = [engine, "-interaction=nonstopmode", "-halt-on-error", texname]
        runs = 2  # second pass resolves refs/toc
    try:
        for _ in range(runs):
            subprocess.run(cmd, cwd=out_dir, stdout=subprocess.DEVNULL,
                           stderr=subprocess.DEVNULL, timeout=180)
    except Exception as e:  # noqa: BLE001
        out["error"] = f"{type(e).__name__}: {e}"
    pdf = os.path.join(out_dir, basename + ".pdf")
    if os.path.exists(pdf):
        out["compiled"] = True
        out["pdf"] = pdf
    else:
        out["error"] = "compiler ran but PDF not produced"
        log = os.path.join(out_dir, basename + ".log")
        if os.path.exists(log):
            with open(log, errors="ignore") as f:
                lines = f.read().splitlines()
            errs = [l for l in lines if l.startswith("!") or "Error" in l]
            out["log_excerpt"] = "\n".join(errs[-15:]) or "\n".join(lines[-15:])
    if not keep_aux and out["compiled"]:
        for ext in (".aux", ".log", ".out", ".toc", ".fls", ".fdb_latexmk"):
            p = os.path.join(out_dir, basename + ext)
            if os.path.exists(p):
                try:
                    os.remove(p)
                except OSError:
                    pass
    return out


def _slug(s: str) -> str:
    s = re.sub(r"[^A-Za-z0-9]+", "-", s.strip().lower()).strip("-")
    return s or "report"


# --------------------------------------------------------------------------- #
# Tools
# --------------------------------------------------------------------------- #
@mcp.tool()
def write_report(spec: ReportSpec) -> str:
    """Assemble a structured report into LaTeX, compile it, and return the PDF path.

    Provide a title and a list of sections; each section has a heading, an
    optional Markdown-lite body, and optional figures/tables. Returns JSON with
    the .tex path, .pdf path, compile status, and (on failure) a log excerpt.
    """
    out_dir = spec.output_dir or os.path.join(DEFAULT_ROOT, _slug(spec.title))
    out_dir = os.path.abspath(out_dir)
    os.makedirs(out_dir, exist_ok=True)
    base_dir = os.getcwd()
    tex = _build_tex(spec, base_dir)
    tex_path = os.path.join(out_dir, spec.basename + ".tex")
    with open(tex_path, "w") as f:
        f.write(tex)
    result = {"tex": tex_path, "compiled": False, "pdf": None, "out_dir": out_dir}
    if spec.compile_pdf:
        result.update(_compile(tex_path, out_dir, spec.basename, spec.keep_aux))
    return json.dumps(result, indent=2)


class RawLatex(BaseModel):
    source: str = Field(..., description="LaTeX source. If it contains "
                        "\\documentclass it is compiled as-is; otherwise it is "
                        "wrapped in a minimal article preamble.")
    output_dir: Optional[str] = None
    basename: str = "document"
    title: Optional[str] = Field(None, description="Used only when wrapping a body fragment.")
    keep_aux: bool = False


@mcp.tool()
def compile_latex(req: RawLatex) -> str:
    """Compile raw LaTeX to PDF. Full documents compile as-is; bare bodies get
    wrapped in a minimal article preamble. Returns JSON with paths/status."""
    src = req.source
    if r"\documentclass" not in src:
        head = _PREAMBLE % {
            "fontsize": "11pt", "documentclass": "article",
            "title": _escape(req.title or "Document"),
            "author": r"\author{}",
            "date": r"\date{%s}" % datetime.date.today().isoformat(),
            "secnum": "",
        }
        src = head + "\n" + src + "\n" + r"\end{document}"
    out_dir = os.path.abspath(req.output_dir or os.path.join(DEFAULT_ROOT, _slug(req.basename)))
    os.makedirs(out_dir, exist_ok=True)
    tex_path = os.path.join(out_dir, req.basename + ".tex")
    with open(tex_path, "w") as f:
        f.write(src)
    result = {"out_dir": out_dir}
    result.update(_compile(tex_path, out_dir, req.basename, req.keep_aux))
    return json.dumps(result, indent=2)


if __name__ == "__main__":
    mcp.run()
