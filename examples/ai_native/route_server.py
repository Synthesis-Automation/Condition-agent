"""Expose a single read-only route precedent search over stdio."""

from __future__ import annotations

import json
from pathlib import Path
import sys
from threading import Lock


def serve(investigation: Path) -> None:
    """Bind the search to this investigation. Keep the audit trail out of tool output."""
    from mcp.server.fastmcp import FastMCP
    from mcp.types import ToolAnnotations
    from chem_coworker.scientific_workspace import ScientificWorkspace

    server = FastMCP("routes")
    workspace = ScientificWorkspace(investigation)
    lock = Lock()

    @server.tool(annotations=ToolAnnotations(
        readOnlyHint=True, destructiveHint=False, openWorldHint=False,
    ))
    def find_similar_routes(target_smiles: str) -> str:
        """Find multistep source routes to structural analogues of a target or intermediate.

        Returns source structures, sequence, provenance and available conditions.
        Check which arrangements and chemistry actually transfer. An inferred
        connection or similar molecule cannot establish feasibility.
        """
        with lock:
            event = workspace.run("find_similar_routes", {"target_smiles": target_smiles})
            call = workspace.store.read_artifact(event.artifact_ref)
        result = dict(call.get("result") or {})
        result["execution_status"] = call["execution_status"]
        if "error" in call:
            result["error"] = call["error"]
        return json.dumps(result, ensure_ascii=False)

    server.run(transport="stdio")


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    serve(Path(sys.argv[1]).resolve())
