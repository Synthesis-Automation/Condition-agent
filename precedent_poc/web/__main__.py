"""Serve the local pilot with python -m precedent_poc.web."""

import argparse
from pathlib import Path

import uvicorn

from .server import create_app


def main() -> None:
    """Bind only to the loopback interface, with no forwarded host headers."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", type=int, default=8017)
    parser.add_argument(
        "--database", type=Path, help="Local precedent pilot SQLite snapshot"
    )
    parser.add_argument("--no-agent", action="store_true", help="Run without Codex")
    options = parser.parse_args()
    uvicorn.run(
        create_app(options.database, enable_agent=not options.no_agent),
        host="127.0.0.1",
        port=options.port,
        proxy_headers=False,
        access_log=False,
    )


if __name__ == "__main__":
    main()
