#!/usr/bin/env bash
# One-shot research project setup.
# Run from inside an empty git-initialized directory.
# Idempotent: safe to re-run, won't clobber existing files.

set -e

PROJECT_NAME="${1:-$(basename "$PWD")}"
echo "==> Setting up research project: $PROJECT_NAME"

# ----------------------------------------------------------------------
# 1. Sanity checks
# ----------------------------------------------------------------------
if [ ! -d ".git" ]; then
  echo "  -> Running git init"
  git init -q
fi

command -v uv >/dev/null 2>&1 || {
  echo "ERROR: uv not installed. Install: curl -LsSf https://astral.sh/uv/install.sh | sh"
  exit 1
}

command -v claude >/dev/null 2>&1 || {
  echo "ERROR: Claude Code CLI not on PATH. Install: https://docs.anthropic.com/claude-code"
  exit 1
}

command -v gh >/dev/null 2>&1 || echo "  WARNING: gh CLI not installed — issue/PR workflow won't work."

# ----------------------------------------------------------------------
# 2. Folder structure
# ----------------------------------------------------------------------
echo "==> Creating folder structure"
mkdir -p src notes
mkdir -p wiki/raw wiki/sources wiki/entities wiki/concepts wiki/synthesis

# ----------------------------------------------------------------------
# 3. Karpathy LLM Wiki schema
# ----------------------------------------------------------------------
if [ ! -f wiki/SCHEMA.md ]; then
  echo "==> Downloading Karpathy LLM Wiki schema"
  curl -fsSL \
    https://gist.githubusercontent.com/karpathy/442a6bf555914893e9891c11519de94f/raw/llm-wiki.md \
    -o wiki/SCHEMA.md
fi

[ ! -f wiki/index.md ] && cat > wiki/index.md <<'EOF'
# Wiki Index

Lists every page in the wiki with a one-line summary.
Claude updates this on every ingest.

## Sources
(none yet)

## Entities
(none yet)

## Concepts
(none yet)

## Synthesis
(none yet)
EOF

[ ! -f wiki/log.md ] && cat > wiki/log.md <<'EOF'
# Wiki Log

Append-only chronological log. Format:
## [YYYY-MM-DD] {ingest|query|lint} — short description
EOF

# ----------------------------------------------------------------------
# 4. claude-memory-compiler — auto-capture sessions
# ----------------------------------------------------------------------
if [ ! -d ".memory-compiler" ]; then
  echo "==> Installing claude-memory-compiler"
  git clone --depth 1 \
    https://github.com/coleam00/claude-memory-compiler.git \
    .memory-compiler
  ( cd .memory-compiler && uv sync )

  mkdir -p .claude
  cp .memory-compiler/.claude/settings.json .claude/settings.json
  cp -r .memory-compiler/hooks .claude/hooks
  cp -r .memory-compiler/scripts scripts
fi

# ----------------------------------------------------------------------
# 5. Knowledge folder (compiler output target)
# ----------------------------------------------------------------------
mkdir -p knowledge/daily knowledge/concepts knowledge/connections knowledge/qa
[ ! -f knowledge/index.md ] && echo "# Knowledge Index" > knowledge/index.md

# ----------------------------------------------------------------------
# 6. MCP servers (Context7 + Sequential Thinking)
# ----------------------------------------------------------------------
echo "==> Registering MCP servers"
claude mcp add context7 -- npx -y @upstash/context7-mcp 2>/dev/null || \
  echo "  (context7 already registered, skipping)"
claude mcp add sequential-thinking -- npx -y @modelcontextprotocol/server-sequential-thinking 2>/dev/null || \
  echo "  (sequential-thinking already registered, skipping)"

# ----------------------------------------------------------------------
# 7. Humanizer skill (global, used at end of project)
# ----------------------------------------------------------------------
if [ ! -d "$HOME/.claude/skills/humanizer" ]; then
  echo "==> Installing humanizer skill (~/.claude/skills/humanizer)"
  mkdir -p "$HOME/.claude/skills"
  git clone --depth 1 \
    https://github.com/blader/humanizer.git \
    "$HOME/.claude/skills/humanizer"
fi

# ----------------------------------------------------------------------
# 8. Empty CLAUDE.md placeholder (filled in by CC via bootstrap prompt)
# ----------------------------------------------------------------------
if [ ! -f CLAUDE.md ]; then
  echo "==> Creating empty CLAUDE.md (you will fill it via bootstrap prompt)"
  cat > CLAUDE.md <<'EOF'
# CLAUDE.md — to be generated

This file will be generated on first Claude Code session via the bootstrap prompt.
See your project notes for the exact prompt.
EOF
fi

# ----------------------------------------------------------------------
# 9. .gitignore
# ----------------------------------------------------------------------
if [ ! -f .gitignore ]; then
  cat > .gitignore <<'EOF'
# Python
__pycache__/
*.pyc
.venv/
venv/
.uv/

# Editors
.vscode/
.idea/
.DS_Store

# Memory compiler (cloned tool, don't commit)
.memory-compiler/

# Heavy artifacts
*.pt
*.pth
*.bin
*.safetensors
data/cache/

# Logs
*.log
EOF
fi

# ----------------------------------------------------------------------
# 10. First commit
# ----------------------------------------------------------------------
git add .
git diff --cached --quiet || git commit -q -m "init: research project scaffold"

# ----------------------------------------------------------------------
# 11. Final checklist (manual steps)
# ----------------------------------------------------------------------
cat <<'EOF'

==> setup.sh done.

Next steps (manual):

1. Open Claude Code in this directory.

2. Install plugins:
     /plugin marketplace add anthropics/claude-plugins-official
     /plugin install claude-code-setup@claude-plugins-official
     /plugin marketplace add openai/codex-plugin-cc
     /plugin install codex@openai-codex
     /reload-plugins
     /codex:setup

3. Paste the bootstrap prompt (see your project notes) into Claude Code.
   Claude will generate CLAUDE.md based on your project context.

4. Drop your first paper PDFs into wiki/raw/.

5. Check usage anytime:  npx ccusage

EOF