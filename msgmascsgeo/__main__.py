"""Allow ``python -m msgmascsgeo`` as a synonym for the ``msgmascsgeo`` script."""

from .cli import main

if __name__ == "__main__":
    raise SystemExit(main())
