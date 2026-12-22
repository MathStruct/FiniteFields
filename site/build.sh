#!/usr/bin/env bash
# Build the vault and the Julia notes into site/public/ with icosahedrite, the engine all
# MathStruct sites share (https://github.com/MathStruct/Icosahedrite). Needs git and Node >= 22.18.
#
#   site/build.sh            # -> site/public/
#   site/build.sh --serve    # live preview on http://localhost:8080
#
# The engine is cloned into site/.quartz/ (gitignored) at the commit ICOSAHEDRITE_REF. To try a
# change to the engine, ICOSAHEDRITE_DIR=<your checkout of it> builds with that checkout as it is.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SITE="$ROOT/site"
ICOSAHEDRITE_REF="${ICOSAHEDRITE_REF:-2e0848c68b8eaeb878b39de38dfedfc25a3bcef6}"

ENGINE="${ICOSAHEDRITE_DIR:-$SITE/.quartz}"
if [[ -z "${ICOSAHEDRITE_DIR:-}" ]]; then
  if [[ ! -d "$ENGINE/.git" ]]; then
    git clone -q --filter=blob:none --no-checkout https://github.com/MathStruct/Icosahedrite.git "$ENGINE"
  fi
  if ! git -C "$ENGINE" cat-file -e "$ICOSAHEDRITE_REF^{commit}" 2>/dev/null; then
    git -C "$ENGINE" fetch -q --filter=blob:none origin "$ICOSAHEDRITE_REF"
  fi
  git -C "$ENGINE" checkout -q -f --detach "$ICOSAHEDRITE_REF"
fi

# Stage both sets of notes in one content tree.
CONTENT="$(mktemp -d)"
trap 'rm -rf -- "$CONTENT"' EXIT
cp -pR "$ROOT/vault/." "$CONTENT/"
(
  cd "$ROOT"
  find julia -type f -name '*.md' -exec cp -p --parents -t "$CONTENT" -- {} +
)

bash "$ENGINE/mathstruct/site.sh" "$SITE" "$CONTENT" "$@"
