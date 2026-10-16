# Working with this repository

Git keeps a local history of your source code. GitHub stores a remote copy and runs the checks. A commit is a named checkpoint; a branch is a separate line of work; a pull request lets you review a branch before it joins `main`.

Repository: `GinGerLicK3r/kubo-identify` (private). The working folder on this computer is `D:\Projects with AI\kubo-identify`.

## Routine workflow

Run these in the project folder. Check `git status` first; keep any unfinished changes on their current branch before switching.

```powershell
git status
git switch main
git pull --ff-only
git switch -c feature/describe-your-change
```

Make the change, review it, and run the checks:

```powershell
git diff
python tools/verify.py
```

Use the Python environment with this project's NumPy dependency installed. For example, after creating a virtual environment, run `python -m pip install -e .` there. The original local verification used Python 3.13; the repository's automated checks cover Python 3.10 and 3.13.

Stage the specific files you intend to save, review the staged change, and commit:

```powershell
git add src/kubo_identify/targets.py tests/test_targets.py
git diff --cached
git commit -m "Describe what changed and why"
git push -u origin feature/describe-your-change
```

The filenames above are examples, not a required list. On GitHub, open a pull request from this branch to `main`, inspect the changes, and wait for **Tests** to pass before merging. Then update your local `main` with `git switch main` and `git pull --ff-only`. If a command reports a conflict or rejects a push, stop and inspect it rather than forcing the push.

## Useful commands

| Command | Purpose |
|---|---|
| `git status -sb` | Current branch, modified files, and whether a push/pull is needed |
| `git diff` | Changes not yet staged |
| `git diff --cached` | Changes that the next commit will include |
| `git log --oneline --decorate -10` | Recent checkpoints |
| `git restore --staged path/to/file` | Unstage a file while preserving its edits |
| `git show COMMIT:path/to/file` | Read an older version without changing your files |
| `git revert COMMIT` | Create a new commit undoing an existing commit; inspect conflicts if any |

## What belongs in Git

Track source, tests, examples, documentation, and deliberately selected evidence. Generated runs in `artifacts/`, local environments, build outputs, and local secrets are ignored. Ignoring files keeps them on your computer; it does not delete them. Frozen initial results are preserved in `evidence/v0.1.0/` with their original checksums. New test runs should not overwrite that snapshot.

The `v0.1.0` tag marks the initial published code. New release tags should point to tested commits, match the package version in `pyproject.toml` and `src/kubo_identify/__init__.py`, and never replace an existing tag.

## Asking for help

You can ask, "Implement this on a new branch and open a pull request," "Show me what changed before I commit," or "Help resolve this merge conflict." I can inspect status, prepare commits, run tests, push branches and explain the changes. Keep work in this repository so the code and its Git history stay together. Routine future work should use a feature branch and review before merging into `main`.

GitHub's [existing-code upload guide](https://docs.github.com/en/migrations/importing-source-code/using-the-command-line-to-import-source-code/adding-locally-hosted-code-to-github) and [remote-repository guide](https://docs.github.com/en/get-started/git-basics/managing-remote-repositories) cover the initial connection and synchronization.
