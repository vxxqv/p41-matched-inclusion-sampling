# Verify the project and inspect an example

## Install and check

From the repository root, use Python 3.12. A fresh virtual environment keeps the check independent of other projects.

```bash
python -m venv .venv
# macOS or Linux: source .venv/bin/activate
# Windows PowerShell: .venv\Scripts\Activate.ps1
python -m unittest discover -s tests -v
```

The short check recalculates SHA-256 for every file in the analysis archive manifest. The longer offline replay checks the numerical results.

## Example

For the numerical replay, follow the commands in the README from `analysis/` and direct output to a fresh folder.

Cite the original public data sources. For a public issue, share a generic numeric example or refer to the public archive.

For the full workflow and project context, see the [README](../README.md).
