# Releasing mhctools

Every PR bumps the [semantic version](https://semver.org/) in
`mhctools/__init__.py` — at minimum a patch bump, even for docs.

Once the PR is merged, a core developer runs `./deploy.sh` from a clean,
up-to-date `master`. The script pins that commit in a temporary Git worktree
for lint, tests, build, upload and tagging. Switching branches in the original
checkout leaves the release source unchanged. The script removes its worktree
and build products on exit. Run `python -m build` separately to keep local
distributions in `dist/`.

Passing a different version (`./deploy.sh 3.44.56`) prepares a version commit in
the temporary worktree. After tests pass, the script fast-forwards the original
branch to that commit and pushes it. This step stops if the original branch,
commit or tracked files have changed.

`deploy.sh` refuses to run off `main`/`master`, refuses a dirty tree, stops on
an existing tag or an already-published version, and gates on lint and tests.
If it stops, fix the cause rather than working around the gate.

The documentation site (<https://openvax.github.io/mhctools/>) is built from `docs/` and
deployed to GitHub Pages by the `Docs` workflow on every merge to `master`, so
it needs no separate release step. A new predictor needs a row in
`scripts/predictor_matrix.py` (then `python scripts/predictor_matrix.py`) before
its PR can pass.
