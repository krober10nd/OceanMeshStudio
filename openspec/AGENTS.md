# OpenSpec instructions for OceanMeshStudio

Specs are the source of truth for what the software does. Read `openspec/project.md` first.

## Layout
- `openspec/specs/<capability>/spec.md`: what is built now, as requirements with scenarios.
- `openspec/changes/<change-id>/`: a proposed change: `proposal.md` (Why / What Changes / Impact),
  `tasks.md` (checklist), optional `design.md`, and spec deltas in `specs/<capability>/spec.md`.
- `openspec/changes/archive/YYYY-MM-DD-<change-id>/`: changes that have been built and merged into the specs.

## Workflow (one change groups related requests; a chat works through the whole group)
1. **Propose**: create `changes/<verb-noun-id>/` (kebab case, e.g. `add-sponge-layer`) with proposal, tasks
   and deltas. A batch of requests becomes one change with lettered parts; each part is one commit. Deltas use `## ADDED Requirements`, `## MODIFIED Requirements` (whole requirement restated),
   `## REMOVED Requirements` or `## RENAMED Requirements`. Get Keith's agreement before building.
2. **Apply**: work through `tasks.md` on a branch, ticking items; tests and guide text are part of the task.
3. **Archive**: when merged, move the folder to `changes/archive/<date>-<id>/` and fold the deltas into
   `specs/` so the specs describe the software as it is.

If the `openspec` command-line tool is installed (`npm i -g @fission-ai/openspec`), `openspec list`,
`openspec show <id>`, `openspec validate <id> --strict` and `openspec archive <id>` do the bookkeeping; the
files are plain Markdown and can be written by hand.

## Spec format
```
### Requirement: <short name>
The system SHALL <behaviour>.

#### Scenario: <name>
- **WHEN** <condition>
- **THEN** <result>
```
Every requirement has at least one scenario. Keep numbers that matter (constants, accuracies, timings).
