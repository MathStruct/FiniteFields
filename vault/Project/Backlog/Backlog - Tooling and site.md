#overview

> Tooling and site in the project backlog. See [[Project/Backlog|Backlog]] for the full index.

## T — Tooling and site

- **T1 — Snippet sync tool.** Takes a declaration name, asks Lean (against the pinned mathlib)
  for signature, docstring and module, and writes a `> [!mathlib]` callout between markers
  (`%% mathlib: Name %%` … `%% /mathlib %%`) with a link to the mathlib docs and an attribution line
  (mathlib is Apache-2.0). Plain Markdown, so Obsidian and the site both render it; a re-run refreshes
  it; a renamed declaration fails loudly. The same tool syncs our own Lean and Julia snippets from
  anchors in the sources. Caveat: the hosted mathlib docs follow `master`, not our pin. A Quartz
  plugin would not render in Obsidian, hence the generator.
- **T2 — Lean API docs with doc-gen4** (the tool behind mathlib's docs), published under a subpath
  (e.g. `<site>/lean/`) beside the vault, as Lenticulum.jl publishes Documenter under `api/`;
  Julia API docs (Documenter) likewise under `<site>/julia/`. First check whether doc-gen4 can be
  limited to our modules: by default it documents every import, i.e. much of mathlib.
- **T3 — Note checker** (Lenticulum's `check_notes.py` as model): dangling wikilinks, missing tag
  lines, missing sources, unlisted `sorry`s.
- **T4 — CI, remaining:** a benchmark job (on demand, not per push) once `bench/` exists; a job
  that fails on an unlisted `sorry` (with T3).
- **T7 — Register `FiniteFieldArithmetic.jl`** in the General registry
  (`subdir=julia/FiniteFieldArithmetic.jl`) once it exists and has a first release.
