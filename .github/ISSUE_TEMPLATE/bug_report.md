---
name: Bug report
about: Report a failure or unexpected FuNLR output
title: "[Bug] "
labels: bug
assignees: ''
---

## Expected and observed behavior

Describe the problem and the smallest example that reproduces it.

## Environment

- `funlr version`:
- `funlr doctor --self-test` output (includes executable and Python versions):
- OS/architecture and installation method:

## Command and configuration

Include the command and relevant configuration, redacting private paths as needed.
Does `funlr validate` pass? Did this run use `--resume`?

## Evidence

Include the failing `logs/stageN.log`, relevant `logs/commands.jsonl` entries,
and the run manifest's status. For a bundled example, also include `evidence.json`.
State which inputs/databases and versions were used. Share a small reproducing
fixture when permitted; do not upload private or proprietary data inadvertently.
