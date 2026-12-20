# latex_report MCP

A standalone MCP server that turns a structured report description into a
compiled **PDF** via LaTeX. Point any MCP client (Claude Code, Claude Desktop)
at it, hand it sections, and get back a PDF path.

<p align="center">
  <a href="report-workflow.svg"><img src="report-workflow.svg" width="810" alt="The report server can build a document from structured sections or compile supplied LaTeX."></a>
  <br>
  <em>Use write_report for structured inputs and compile_latex when you already have the source.</em>
</p>

## Requirements

- Python: `pip install -r requirements.txt` (`mcp[cli]`, `pydantic`).
- A TeX toolchain on `PATH`: **`latexmk`** (preferred) or **`pdflatex`**.
  macOS: `brew install --cask mactex-no-gui` (or BasicTeX, then
  `tlmgr install latexmk`).

## Registering

From the `latex_report_mcp` folder, run the following command with the Claude CLI.

```bash
claude mcp add latex_report -s user -- python3 "$PWD/latex_report_server.py"
```

Reports are written to `./latex_reports/<title-slug>/` by default. Override the
root with the `LATEX_REPORT_DIR` env var, or per-call with `output_dir`.

## Tools

### `write_report(spec)`

Assemble a structured report, compile it, return JSON with `tex`, `pdf`,
`compiled`, `out_dir`, and (on failure) a `log_excerpt`.

`spec` fields:

| field | meaning |
|-------|---------|
| `title` | document title (required) |
| `author`, `date`, `abstract` | optional; `date` defaults to today |
| `sections` | list of `{heading, level(1-3), body, figures[], tables[]}` |
| `figures`, `tables` | top-level, placed before the first section |
| `toc`, `number_sections` | table of contents / section numbering |
| `documentclass` | `article` (default) or `report` |
| `output_dir`, `basename` | where / what to write (`report.tex`/`report.pdf`) |
| `compile_pdf`, `keep_aux` | compile toggle / keep `.aux`/`.log` scratch |

**Section bodies accept light Markdown:** blank-line paragraphs, `-`/`*` bullet
lists, `1.` numbered lists, `**bold**`, `*italic*`, `` `code` ``, Markdown links
links, Greek letters and common symbols (°, ±, ≤, →, …). Any `$...$` / `$$...$$`
math is passed through to LaTeX untouched.

`figures` are `{path, caption, label, width}` (`path` resolves against the
caller's cwd; `width` is a fraction of `\textwidth`). `tables` are
`{rows, header, caption, label, colspec}`.

### `compile_latex(req)`

Escape hatch. Compile a raw LaTeX string: full documents (with
`\documentclass`) compile as-is; a bare body fragment is wrapped in a minimal
article preamble. Fields: `source`, `output_dir`, `basename`, `title`,
`keep_aux`.

## Example

> "Use latex_report to write a 2-section report titled 'Stage Summary' with an
> abstract, a results table, and compile it."

The model calls `write_report` with the structured `spec`; you get back a PDF
path under `latex_reports/stage-summary/report.pdf`.
