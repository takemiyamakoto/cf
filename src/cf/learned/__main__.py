"""Run `python -m cf.learned`."""

# Worker processes cannot import functions that are defined in this file.
from .cli import main

if __name__ == "__main__":
    main()
