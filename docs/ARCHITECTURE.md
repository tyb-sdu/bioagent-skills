# BioAgent architecture

The installation CLI runs on the user's chosen machine. The analysis
workbench can run on a designated compute host, with browser and MCP access over
SSH. See [the compute-host setup](REMOTE_ANALYSIS.md).

## Software installation CLI

```text
User request (Chinese or English)
  -> scripts/bioagent.py
  -> exact-name / conservative offline task routing
  -> optional downloaded local model via Ollama loopback API (classification only)
  -> validate task/tool IDs against catalog/*.json
  -> show reviewed recipe, sources, requirements and plan
  -> optional --apply + exact interactive confirmation
  -> scripts/bioinstall.py allowlisted conda/Python route
  -> verify program and write a local receipt
```

The model's output is data, not executable code. It cannot add package names,
commands, URLs, or new recipes. The entry point accesses only
`127.0.0.1:11434`; proxy variables are ignored. Ollama is optional when an
exact reviewed software name or a supported offline task phrase is recognized.
Other requests require a named model reported as downloaded by the local
Ollama `tags` endpoint; model names containing `cloud` are rejected. Users
should still check Ollama's own model and
privacy settings. No software is installed merely by sending a natural-language
request, and noninteractive `--apply` is disabled.

Automatic installation is intentionally narrower than task recognition. As of
this release, 26 reviewed conda/PyPI recipes can be applied to fresh isolated
environments on their reviewed targets. The other 43 have installation guides
for their stated platforms. A successful import
or `--help` is an installation smoke test, not evidence that scientific results
are valid. The local model's classification may be wrong, so users must inspect
the displayed plan and sources before confirming an install.

The single-turn terminal agent, 69 recipes, and 10 installation Skills are installable as a
Python wheel. `bioagent skills export --to <path>/skills`
previews copying Skills to a user-chosen discovery path; `--apply` performs the
copy and refuses any name collision. Wheel installation does not automatically
register Skills with other agents. Exported Skills still need access to the
reviewed `bioinstall` executable or a repository checkout. Users still need
Python, Git for cloning, and optionally Ollama plus a downloaded compatible
model for broader natural-language routing. Conda is needed for the automatic
conda recipes. For automatic recipes, `supported_here` checks the reviewed
OS/architecture and pinned Python requirement; guidance-only recipes have only
an OS-level check. `ready_here` additionally checks known local prerequisites.
Neither proves that dependency solving or installation will succeed.
AutoDock Vina has a read-only Windows `manual_fallback`; it never grants
automatic installation on that platform.
The deterministic `bioinstall` command works without Ollama. Software runs on
the user's machine or chosen cluster, not on the maintainer's server.

After installation, `bioinstall status <id>` queries isolated-environment
metadata and reads only a bounded receipt summary. Historical verification and
current package presence are separate facts. Metadata inspection does not run
the software or prove that it works. `bioinstall usage <id>` returns an argument
vector and a shell-quoted display command targeting the observed isolated
environment only when the package version is recognized; it never executes that
command. Receipt commands are never replayed, and installation authorization
does not authorize scientific computation. These are installation-handoff
helpers, not a general job runner.

## Analysis workflows

`bioagent-web` binds to the compute host's loopback interface. On a compute
host, authenticated users create and review a plan before submitting it. The
web application writes the plan and status to SQLite and starts a separate
worker. A job store runs at most one active job at a time, and workers cap
the main numerical thread pools at one. The worker records results as HTML,
PNG, CSV, and JSON. A fixed workflow ID selects trajectory geometry, expression
count-matrix QC, or a two-group bulk RNA-seq contrast. `bioagent-mcp` reads the same job store and creates teaching
plans. On the opted-in compute host it can submit plans that use built-in data.
The web interface accepts and approves user-provided inputs.
