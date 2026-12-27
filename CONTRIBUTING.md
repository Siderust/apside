# Contributing

Use English Conventional Commits for commits and PR titles. Fill in the organization PR template and preserve the PR title as the merge commit subject.

Run `git submodule update --init --recursive` and follow the [DevOps release guide](https://github.com/Siderust/DevOps/tree/v0.1.2#local-development-and-releases). Commitizen updates the version and changelog, and the shared hook synchronizes the lockfile. Preserve the Commitizen release commit when merging so the tag points to a commit on main.

The tag workflow uploads the crate and creates its GitHub Release when crates.io lists the version. To finalize an existing GitHub Release without uploading, dispatch from main with the original tag, the release commit SHA, and GitHub-release-only mode.

## Source layout

Keep public modules at the crate root and place implementations in
`src/kepler`, `src/orbit`, `src/lambert`, `src/mean` or `src/maneuvers`.
Use Affn geometry and Qtty quantities for Cartesian operations. Restrict raw
`[f64; 3]` arithmetic to documented numerical kernels after a typed boundary.

## Source notices

Start every Rust source file with these two lines, using the applicable year
and copyright holder.

```text
// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon
```

Use `#` for Python, shell scripts and workflow YAML. Keep the interpreter
line first in executable scripts. Stage new files before running
`python3 scripts/check-license-notices.py` from the repository root.
When adding a file format, declare its comment marker or classify it as
non-code in the checker. Git submodules and symlinks are skipped.
