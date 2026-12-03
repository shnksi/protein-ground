"""Thin raw-API baseline ("naive_tools") for comparing tool-surface design on equal data.

Unlike proteinground's typed Cited[T] tools, these are straightforward JSON passthroughs
over the exact same public APIs (UniProtKB, RCSB PDB, AlphaFold DB): no numbered residue
arrays, no residue-mapping alignment helper, no modified-residue/DNA guards, no
400-vs-404 error separation, and no automatic obsolete/assembly/PAE summaries.

Crucially, every URL proteinground can read is also reachable here (through the same
Fetcher and offline snapshot), so an eval comparing `tools` vs `naive_tools` measures the
value of the tool abstraction rather than access to hidden data.
"""

from __future__ import annotations

import json
import re
from collections.abc import Callable
from dataclasses import dataclass
from typing import Any
from urllib.parse import urlencode, urlsplit

from pydantic import BaseModel, ConfigDict, Field, ValidationError

from proteinground import alphafold, pdb, uniprot
from proteinground.fetch import Fetcher, OfflineMissError, UpstreamError

ALLOWED_HOSTS = frozenset(
    {
        "rest.uniprot.org",
        "data.rcsb.org",
        "search.rcsb.org",
        "alphafold.ebi.ac.uk",
    }
)
MAX_RAW_CHARS = 24_000
_PDB_IN_URL = re.compile(r"\b([1-9][A-Z0-9]{3})\b")
_ACC_IN_URL = re.compile(
    r"\b([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2}(?:-\d{1,3})?)\b"
)
_AF_IN_URL = re.compile(r"\b(AF-[A-Z0-9]+(?:-\d+)?-F\d+)\b")


class _NaiveArgs(BaseModel):
    model_config = ConfigDict(extra="forbid")


class RawUniProtArgs(_NaiveArgs):
    accession: str = Field(description="UniProtKB accession or isoform ID, e.g. P04637")


class RawUniProtSearchArgs(_NaiveArgs):
    query: str = Field(description="UniProtKB search query")
    limit: int = Field(default=5, ge=1, le=25)


class RawRcsbEntryArgs(_NaiveArgs):
    pdb_id: str = Field(description="PDB ID, e.g. 4HHB")


class RawRcsbGraphQLArgs(_NaiveArgs):
    query: str = Field(description="RCSB GraphQL query string")


class RawRcsbSearchArgs(_NaiveArgs):
    query_json: str = Field(description="JSON-encoded RCSB Search API v2 query payload")


class RawAlphaFoldArgs(_NaiveArgs):
    accession: str = Field(description="UniProtKB accession, e.g. P04637")


class RawFetchUrlArgs(_NaiveArgs):
    url: str = Field(
        description=(
            "JSON API URL on rest.uniprot.org, data.rcsb.org, search.rcsb.org, "
            "or alphafold.ebi.ac.uk"
        )
    )


@dataclass(frozen=True)
class NaiveToolSpec:
    name: str
    description: str
    args: type[_NaiveArgs]
    run: Callable[[Fetcher, Any], tuple[Any, list[str]]]


def _truncate_json(obj: Any) -> str:
    text = json.dumps(obj, separators=(",", ":"), ensure_ascii=False)
    if len(text) <= MAX_RAW_CHARS:
        return text
    return text[:MAX_RAW_CHARS] + f"... [truncated {len(text) - MAX_RAW_CHARS} chars]"


def _ids_from_url(url: str) -> list[str]:
    found: list[str] = [url]
    for pattern in (_AF_IN_URL, _ACC_IN_URL, _PDB_IN_URL):
        for match in pattern.finditer(url):
            val = match.group(1)
            if val not in found:
                found.append(val)
    return found


def _raw_uniprot_entry(fetcher: Fetcher, a: RawUniProtArgs) -> tuple[Any, list[str]]:
    acc = a.accession.strip().upper()
    url = f"{uniprot.BASE}/{acc}.json"
    resp = fetcher.get_json(url)
    ids = [acc, url]
    if resp.status != 200:
        return {"status": resp.status, "body": resp.body}, ids
    return resp.body, ids


def _raw_uniprot_search(fetcher: Fetcher, a: RawUniProtSearchArgs) -> tuple[Any, list[str]]:
    params = {"query": a.query, "format": "json", "size": str(a.limit)}
    url = f"{uniprot.BASE}/search?{urlencode(params)}"
    resp = fetcher.get_json(url)
    ids = [url]
    if resp.status == 200 and isinstance(resp.body, dict):
        for row in resp.body.get("results", []):
            if isinstance(row, dict) and row.get("primaryAccession"):
                ids.append(str(row["primaryAccession"]))
        return resp.body, ids
    return {"status": resp.status, "body": resp.body}, ids


def _raw_rcsb_entry(fetcher: Fetcher, a: RawRcsbEntryArgs) -> tuple[Any, list[str]]:
    pid = a.pdb_id.strip().upper()
    url = pdb.entry_url(pid)
    resp = fetcher.get_json(url)
    ids = [pid, url]
    if resp.status != 200:
        return {"status": resp.status, "body": resp.body}, ids
    return resp.body, ids


def _raw_rcsb_graphql(fetcher: Fetcher, a: RawRcsbGraphQLArgs) -> tuple[Any, list[str]]:
    url = f"{pdb.GRAPHQL}?{urlencode({'query': a.query})}"
    resp = fetcher.get_json(url)
    ids = [*_ids_from_url(a.query), url]
    if resp.status != 200:
        return {"status": resp.status, "body": resp.body}, ids
    return resp.body, ids


def _raw_rcsb_search(fetcher: Fetcher, a: RawRcsbSearchArgs) -> tuple[Any, list[str]]:
    url = f"{pdb.SEARCH}?{urlencode({'json': a.query_json})}"
    resp = fetcher.get_json(url)
    ids = [url]
    if resp.status == 200 and isinstance(resp.body, dict):
        for row in resp.body.get("result_set", []):
            if isinstance(row, dict) and row.get("identifier"):
                ids.append(str(row["identifier"]).upper())
        return resp.body, ids
    return {"status": resp.status, "body": resp.body}, ids


def _raw_alphafold(fetcher: Fetcher, a: RawAlphaFoldArgs) -> tuple[Any, list[str]]:
    acc = a.accession.strip().upper()
    url = alphafold.prediction_url(acc)
    resp = fetcher.get_json(url)
    ids = [acc, url]
    if resp.status == 200 and isinstance(resp.body, list):
        for item in resp.body:
            if isinstance(item, dict) and item.get("entryId"):
                ids.append(str(item["entryId"]))
        return resp.body, ids
    return {"status": resp.status, "body": resp.body}, ids


def _raw_fetch_url(fetcher: Fetcher, a: RawFetchUrlArgs) -> tuple[Any, list[str]]:
    parsed = urlsplit(a.url.strip())
    if parsed.scheme != "https" or parsed.hostname not in ALLOWED_HOSTS:
        allowed = ", ".join(sorted(ALLOWED_HOSTS))
        raise ValueError(f"URL host '{parsed.hostname}' is not in the allowlist ({allowed})")
    resp = fetcher.get_json(a.url.strip())
    ids = _ids_from_url(a.url.strip())
    if resp.status != 200:
        return {"status": resp.status, "body": resp.body}, ids
    return resp.body, ids


NAIVE_TOOLS: dict[str, NaiveToolSpec] = {
    spec.name: spec
    for spec in [
        NaiveToolSpec(
            "uniprot_fetch",
            "Fetch raw JSON for a UniProtKB accession or isoform ID from rest.uniprot.org.",
            RawUniProtArgs,
            _raw_uniprot_entry,
        ),
        NaiveToolSpec(
            "uniprot_search",
            "Run a raw search against rest.uniprot.org/uniprotkb/search and return raw JSON.",
            RawUniProtSearchArgs,
            _raw_uniprot_search,
        ),
        NaiveToolSpec(
            "rcsb_fetch_entry",
            "Fetch raw JSON for a PDB entry from data.rcsb.org/rest/v1/core/entry/{pdb_id}.",
            RawRcsbEntryArgs,
            _raw_rcsb_entry,
        ),
        NaiveToolSpec(
            "rcsb_graphql",
            "Execute a raw GraphQL query against data.rcsb.org/graphql and return raw JSON.",
            RawRcsbGraphQLArgs,
            _raw_rcsb_graphql,
        ),
        NaiveToolSpec(
            "rcsb_search",
            "Execute a raw JSON query against search.rcsb.org/rcsbsearch/v2/query.",
            RawRcsbSearchArgs,
            _raw_rcsb_search,
        ),
        NaiveToolSpec(
            "alphafold_fetch",
            "Fetch raw prediction JSON for a UniProt accession from alphafold.ebi.ac.uk.",
            RawAlphaFoldArgs,
            _raw_alphafold,
        ),
        NaiveToolSpec(
            "fetch_json_url",
            "GET raw JSON from any URL on rest.uniprot.org, data.rcsb.org, search.rcsb.org, "
            "or alphafold.ebi.ac.uk (e.g. pLDDT/PAE files, RCSB holdings or entity records).",
            RawFetchUrlArgs,
            _raw_fetch_url,
        ),
    ]
}


def naive_tool_defs() -> list[dict[str, Any]]:
    return [
        {"name": s.name, "description": s.description, "input_schema": s.args.model_json_schema()}
        for s in NAIVE_TOOLS.values()
    ]


def run_naive_tool(fetcher: Fetcher, name: str, raw_input: Any) -> tuple[str, bool, list[str]]:
    """Run one raw-API baseline tool. Returns (JSON text, is_error, retrieved_record_ids)."""
    spec = NAIVE_TOOLS.get(name)
    if spec is None:
        return json.dumps({"error": f"unknown tool '{name}'"}), True, []
    try:
        args = spec.args.model_validate(raw_input)
    except ValidationError as exc:
        return (
            json.dumps(
                {"error": "invalid arguments", "detail": exc.errors(include_url=False)}, default=str
            ),
            True,
            [],
        )
    try:
        payload, retrieved = spec.run(fetcher, args)
    except (ValueError, UpstreamError, OfflineMissError) as exc:
        return json.dumps({"error": f"{type(exc).__name__}: {exc}"}), True, []
    except Exception as exc:
        return json.dumps({"error": f"unexpected {type(exc).__name__}: {exc}"}), True, []
    return _truncate_json(payload), False, retrieved
