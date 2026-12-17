"""Expose one read-only precedent query over stdio for a pinned investigation."""

from __future__ import annotations

import json
from pathlib import Path
import sys
from threading import Lock


def serve(investigation: Path) -> None:
    """Keep the fragment worker warm and serialize calls to the single-writer store."""
    from mcp.server.fastmcp import FastMCP
    from mcp.types import ToolAnnotations
    from chem_coworker.scientific_workspace import ScientificWorkspace

    server = FastMCP("scaffold")
    lock = Lock()
    with ScientificWorkspace.session(investigation) as workspace:

        @server.tool(annotations=ToolAnnotations(
            readOnlyHint=True, destructiveHint=False, openWorldHint=False,
        ))
        def find_scaffold_constructions(target_smiles: str, core_smiles: str) -> str:
            """Find indexed reactions forming bonds in a target substructure.

            Give the full target and a connected substructure as SMILES, keeping
            whole ring systems intact. Include nearby substituents to narrow
            broad queries. Returns up to five distinct patterns. Analogues are
            leads to verify, never proof that your proposed step will work.
            """
            with lock:
                event = workspace.run("find_scaffold_constructions", {
                    "target_smiles": target_smiles, "core_smiles": core_smiles,
                })
                call = workspace.store.read_artifact(event.artifact_ref)
            result = dict(call.get("result") or {})
            result.pop("execution", None)
            result["execution_status"] = call["execution_status"]
            if "error" in call:
                result["error"] = call["error"]
            return json.dumps(result, ensure_ascii=False)

        server.run(transport="stdio")


if __name__ == "__main__":
    # The evaluator starts this trusted server by absolute path with python -E.
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    serve(Path(sys.argv[1]).resolve())
