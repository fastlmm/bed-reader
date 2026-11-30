# Coding Notes for Agents

## Shared preferences and attribution

Codex and current Claude Code use this repository's `AGENTS.md` directly.
Personal defaults also live in `~/.codex/AGENTS.md`, imported by
`~/.claude/CLAUDE.md`. Keep repository instructions usable without those
personal files. More specific project rules take precedence.

- Never add AI attribution to commits, pull requests, or release notes: no
  `Co-Authored-By:` trailer for an AI, no "Generated with ..." line, and no
  other AI credit.
- Prefer focused changes, preserve useful TODO and debugging comments, and
  report validation performed and work that remains.
- Do not publish packages, approve PyPI deployments, or push release tags
  without an explicit request. Prepare artifacts and commands for the maintainer.
- Before giving the maintainer publish commands, and before calling a release or
  project done, re-read the open-work records: FaST-LMM's `specs/todo.md`
  (shared by the FaST-LMM family of repositories), this repository's `specs/`
  folder, and its open GitHub issues and pull requests. Search them for
  bed-reader. Also search the code with `git grep -niE "todo0|cmk0"` for
  release-blocking markers (`TODO0`, `TODO00`, ...; `cmk0` in older code); plain
  `TODO` marks later work and needs only a skim. List every open item for the
  maintainer as included in this release or deferred, with the reason. Re-read
  immediately before publishing, because parallel agents may have added items
  since the work began.

## Release discipline

When preparing a release, minimize changes to already tested and reviewed code.
Defer optional optimizations, refactoring, and cleanup until after release
unless explicitly approved.

Independently review necessary code changes for regressions, preserve backward
compatibility, and add tests that fail before the fix and pass afterward. The
goal of release preparation is to reduce risk, not expand scope.
