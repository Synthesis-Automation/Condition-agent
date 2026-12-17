"""Expose one read-only construction search over stdio for a pinned investigation."""

import json
from pathlib import Path
import sys
from threading import Lock


def serve(investigation: Path) -> None:
    """Keep the workspace worker warm and serialize writes to its investigation log."""
    from mcp.server.fastmcp import FastMCP
    from mcp.types import ToolAnnotations
    from pydantic import StrictInt

    from chem_coworker.scientific_workspace import ScientificWorkspace

    server = FastMCP("alternatives")
    lock = Lock()
    with ScientificWorkspace.session(investigation) as workspace:

        @server.tool(annotations=ToolAnnotations(
            readOnlyHint=True, destructiveHint=False, openWorldHint=False,
        ))
        def find_alternative_constructions(
            target_smiles: str,
            core_smiles: str,
            known_constructions: list[list[list[StrictInt]]] | None = None,
            limit: StrictInt = 3,
            known_route_joins: list[list[list[StrictInt]]] | None = None,
        ) -> str:
            """Find experimental precedents for other ways to build a target core.

            Use when plans repeat. Give the full target and a connected core
            SMILES spanning a whole ring system or a major fragment join. To skip
            known constructions, group bonds formed together in each step using
            zero-based RDKit indices on the input target. For example,
            [[[1,2],[2,11]], [[13,14]]] excludes two distinct bond sets.
            For known_route_joins give one union of core joins per prior route
            regardless of order. Check origin_review for repeated joins across
            steps, competing origins and carbonyl differences. Request 1–6
            examples. Compare atom origins across possible target
            placements and verify each cited experiment before proposing transfer.
            """
            with lock:
                event = workspace.run("find_alternative_constructions", {
                    "target_smiles": target_smiles,
                    "core_smiles": core_smiles,
                    "known_constructions": known_constructions,
                    "known_route_joins": known_route_joins,
                    "limit": limit,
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
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    serve(Path(sys.argv[1]).resolve())
