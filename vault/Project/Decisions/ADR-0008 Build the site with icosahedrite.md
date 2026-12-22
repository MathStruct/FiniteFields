# ADR-0008: Build the site with icosahedrite

**Status:** accepted (maintainer, 2026-12-22: "Can you also make <this repository> use icosahedrite?").
Supersedes [[ADR-0001 Use MathStruct Quartz]].

## Context

[icosahedrite](https://github.com/MathStruct/Icosahedrite) is the engine that replaces MathStruct's
Quartz, in the same repository, renamed. The other MathStruct sites switched on 2026-12-22, and
Quartz will be removed from it.

## Decision

Build the vault and the Julia notes with icosahedrite, pinned in `site/build.sh` to
`2e0848c68b8eaeb878b39de38dfedfc25a3bcef6`. `site/site.config.ts` replaces `quartz.config.ts` and
`quartz.layout.ts`, with the same settings.

## Alternatives

- Stay on the pinned Quartz: it keeps working, but gets no fixes, and the search of the other sites
  finds nothing here.
- Follow the engine's `main`, as the other sites do: fixes arrive with the next build, but builds
  are not reproducible. The reasons for the pin in ADR-0001 still hold.

## Consequences

- An engine update is still an explicit change to the pin, to be tested against the vault.
- The build needs Node 22.18 or newer.
- To go back, revert the commit that switches the engine.
