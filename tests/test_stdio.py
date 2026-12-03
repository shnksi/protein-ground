"""The server as a client sees it: a subprocess speaking MCP over stdio, offline."""

from __future__ import annotations

import asyncio
import os
import sys

from conftest import ROOT, SNAPSHOT
from mcp import ClientSession
from mcp.client.stdio import StdioServerParameters, stdio_client

from proteinground.tools import TOOLS

V3_SNAPSHOT = ROOT / "evals" / "v3" / "snapshot"


async def _session_roundtrip() -> tuple[list[str], dict[str, object]]:
    params = StdioServerParameters(
        command=sys.executable,
        args=["-m", "proteinground.server"],
        env={**os.environ, "PROTEINGROUND_CACHE_DIR": str(SNAPSHOT),
             "PROTEINGROUND_MODE": "offline"},
        cwd=ROOT,
    )  # fmt: skip
    async with stdio_client(params) as (read, write), ClientSession(read, write) as session:
        await session.initialize()
        listed = await session.list_tools()
        result = await session.call_tool("get_structure", {"pdb_id": "6VXX"})
        assert result.structured_content is not None
        return [t.name for t in listed.tools], result.structured_content


async def _v3_stdio_roundtrip() -> dict[str, dict[str, object]]:
    params = StdioServerParameters(
        command=sys.executable,
        args=["-m", "proteinground.server"],
        env={**os.environ, "PROTEINGROUND_CACHE_DIR": str(V3_SNAPSHOT),
             "PROTEINGROUND_MODE": "offline"},
        cwd=ROOT,
    )  # fmt: skip
    async with stdio_client(params) as (read, write), ClientSession(read, write) as session:
        await session.initialize()
        dna = await session.call_tool(
            "map_structure_residue", {"pdb_id": "4OO8", "chain": "C", "residue_number": 1}
        )
        batch = await session.call_tool(
            "map_structure_residues",
            {"pdb_id": "6OIM", "chain": "A", "uniprot_start": 10, "uniprot_end": 15},
        )
        search = await session.call_tool(
            "search_structures",
            {"uniprot_accession": "P00519", "ligand_id": "STI", "method": "X-ray", "limit": 10},
        )
        pae = await session.call_tool(
            "get_alphafold_summary",
            {"accession": "P04637", "start": 100, "end": 290, "pair_start": 325, "pair_end": 355},
        )
        assert dna.structured_content is not None
        assert batch.structured_content is not None
        assert search.structured_content is not None
        assert pae.structured_content is not None
        return {
            "dna": dna.structured_content,
            "batch": batch.structured_content,
            "search": search.structured_content,
            "pae": pae.structured_content,
        }


def test_stdio_server_lists_tools_and_answers_from_the_snapshot() -> None:
    names, structured = asyncio.run(_session_roundtrip())
    assert names == list(TOOLS)
    data = structured["data"]
    assert isinstance(data, dict) and data["methods"] == ["ELECTRON MICROSCOPY"]


def test_stdio_server_serves_v3_tools_end_to_end() -> None:
    out = asyncio.run(_v3_stdio_roundtrip())
    dna_data = out["dna"]["data"]
    assert isinstance(dna_data, dict) and dna_data["polymer_type"] == "DNA"
    assert dna_data["structure_residue_three_letter"] == "DG"
    batch_data = out["batch"]["data"]
    assert isinstance(batch_data, dict) and len(batch_data["mappings"]) == 6
    search_data = out["search"]["data"]
    assert isinstance(search_data, dict) and search_data["structures"][0]["pdb_id"] == "3PYY"
    pae_data = out["pae"]["data"]
    assert isinstance(pae_data, dict) and pae_data["domain_pair_pae"]["mean_pae"] > 15.0
