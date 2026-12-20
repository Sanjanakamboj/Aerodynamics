# MCP Servers

A collection of [Model Context Protocol](https://modelcontextprotocol.io) servers.

<p align="center">
  <a href="servers.svg"><img src="servers.svg" width="810" alt="The airfoil server returns geometry and aerodynamic results. The LaTeX server turns supplied material into a report."></a>
  <br>
  <em>The servers run independently. To include a plot in a report, pass its file path to the report server.</em>
</p>

## Servers

### [`latex_report_mcp/`](latex_report_mcp/)

A standalone MCP server that turns a structured report description (title,
author, abstract, sections, figures, tables) — or raw LaTeX — into a compiled
**PDF**. Section bodies accept light Markdown (lists, bold/italic/code, links,
Greek + symbols) with `$...$` math passed through untouched.

Tools: `write_report`, `compile_latex`. See its
[README](latex_report_mcp/README.md) for the full schema and usage.

### [`airfoil_mcp/`](airfoil_mcp/)

A standalone MCP server for airfoil geometry generation and XFoil
aerodynamic analysis — a thin MCP layer over
[Airfoil Design & Analysis](../Airfoil%20Design%20%26%20Analysis/). Fetch or generate a NACA/database airfoil, run an XFoil polar sweep or
single-alpha Cp distribution, or compare multiple airfoils side by side —
only the aerodynamic calculations need a local XFoil binary.

Tools: `airfoil_get_geometry`, `airfoil_run_polar`,
`airfoil_get_cp_distribution`, `airfoil_compare`, `airfoil_list_database`.
See its [README](airfoil_mcp/README.md) for the full schema, setup, and usage.

## Registering a server

Each server runs over stdio. From the `MCP tools` folder, register the desired server with the Claude CLI.

```bash
claude mcp add latex_report -s user -- python3 \
  "$PWD/latex_report_mcp/latex_report_server.py"

claude mcp add airfoil -s user -- python3 \
  "$PWD/airfoil_mcp/airfoil_server.py"
```

Make sure the `python3` on your PATH has each server's `requirements.txt`
installed.
