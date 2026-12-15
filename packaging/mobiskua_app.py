"""Entry point of the packaged app (PyInstaller, see .github/workflows/windows-app.yml).

Without arguments it opens the window. A windowed app has no console: output that would go
there is discarded instead of failing.
"""
import os
import sys

if sys.stdout is None:
    sys.stdout = open(os.devnull, "w")
if sys.stderr is None:
    sys.stderr = open(os.devnull, "w")

from mobiskua.cli import main

if __name__ == "__main__":
    main()
