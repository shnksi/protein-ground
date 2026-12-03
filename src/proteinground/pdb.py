"""RCSB PDB client: entry metadata, entities, assemblies, glycans, search and residue numbering.

The entry itself comes from the REST Data API, where a 404 is an honest "no such released
entry". Its entities, branched glycans and biological assemblies come from one GraphQL
request instead of one REST call per entity, residue mapping reads one chain the same way,
and live structure search queries the RCSB Search API v2 followed by one batch GraphQL call.
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass
from typing import Any, Literal
from urllib.parse import urlencode

from proteinground import uniprot
from proteinground.fetch import (
    Fetcher,
    InvalidInputError,
    MalformedRecordError,
    Mode,
    OfflineMissError,
    RejectedRequestError,
    Response,
    UpstreamError,
    raise_if_rejected,
)
from proteinground.models import (
    Assembly,
    BatchResidueMapping,
    BranchedEntity,
    ChainCoverage,
    Cited,
    Ligand,
    MappedResidue,
    PolymerEntity,
    ResidueMapping,
    Source,
    StructureEntry,
    StructureSearchHit,
    StructureSearchResult,
)

BASE = "https://data.rcsb.org/rest/v1/core"
HOLDINGS = "https://data.rcsb.org/rest/v1/holdings/status"
GRAPHQL = "https://data.rcsb.org/graphql"
SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
PDB_ID_RE = re.compile(r"^[1-9][A-Z0-9]{3}$")
EXTENDED_PDB_ID_RE = re.compile(r"^PDB_([A-Z0-9]{8})$")
_ASYM_RE = re.compile(r"^[A-Za-z0-9]{1,8}$")
_COMP_ID_RE = re.compile(r"^[A-Z0-9]{1,5}$")
_AUTHOR_RES_RE = re.compile(r"^(-?\d+)([A-Za-z]?)$")
_MONOMER_RE = re.compile(r"\(([^()]+)\)|([A-Za-z])")
MAX_POLYMERS = 100
MAX_LIGANDS = 40
MAX_BRANCHED = 40
MAX_BATCH = 50
# Common crystallisation additives vs metal ions that may be catalytic/structural cofactors.
# Both stay in the ligand list, flagged so an agent does not mistake glycerol for a drug
# or blindly dismiss a catalytic zinc or magnesium ion.
METAL_IONS = frozenset({"ZN", "MG", "CA", "MN", "FE", "CU"})
ADDITIVES = frozenset(
    {"HOH", "SO4", "PO4", "GOL", "EDO", "CL", "NA", "K", "ACT", "PEG",
     "DMS", "FMT", "IOD", "BR", "NO3", "MPD", "TRS", "EPE", "MES"}
)  # fmt: skip
# Standard DNA monomer component IDs in mmCIF (parenthesised in pdbx_seq_one_letter_code,
# not chemical modifications).
_STANDARD_DNA = frozenset({"DA", "DC", "DG", "DT", "DI"})
# Map canonical structure methods (from uniprot.resolve_structure_method) to RCSB exptl.method.
_RCSB_METHODS: dict[str, list[str]] = {
    "X-ray": ["X-RAY DIFFRACTION"],
    "EM": ["ELECTRON MICROSCOPY", "ELECTRON CRYSTALLOGRAPHY"],
    "NMR": ["SOLUTION NMR", "SOLID-STATE NMR"],
    "Neutron": ["NEUTRON DIFFRACTION"],
    "Fiber": ["FIBER DIFFRACTION"],
}
SortBy = Literal["resolution", "relevance", "release_date"]

# The query text is part of the cache key. The legacy v0.2 queries are retained only so
# frozen v1/v2 eval snapshots replay offline without mutating historical snapshots.
_LEGACY_ENTITIES_QUERY = (
    '{entry(entry_id:"%s"){rcsb_id '
    "polymer_entities{"
    "rcsb_polymer_entity_container_identifiers{entity_id uniprot_ids} "
    "rcsb_polymer_entity{pdbx_description pdbx_mutation} "
    "entity_poly{rcsb_entity_polymer_type rcsb_sample_sequence_length} "
    "rcsb_entity_source_organism{ncbi_scientific_name ncbi_taxonomy_id} "
    "polymer_entity_instances{"
    "rcsb_polymer_entity_instance_container_identifiers{asym_id auth_asym_id}}} "
    "nonpolymer_entities{"
    "rcsb_nonpolymer_entity_container_identifiers{entity_id auth_asym_ids} "
    "pdbx_entity_nonpoly{comp_id name}}}}"
)
_ENTITIES_QUERY = (
    '{entry(entry_id:"%s"){rcsb_id '
    "polymer_entities{"
    "rcsb_polymer_entity_container_identifiers{entity_id uniprot_ids} "
    "rcsb_polymer_entity{pdbx_description pdbx_mutation} "
    "entity_poly{rcsb_entity_polymer_type rcsb_sample_sequence_length} "
    "rcsb_entity_source_organism{ncbi_scientific_name ncbi_taxonomy_id} "
    "polymer_entity_instances{"
    "rcsb_polymer_entity_instance_container_identifiers{asym_id auth_asym_id}}} "
    "nonpolymer_entities{"
    "rcsb_nonpolymer_entity_container_identifiers{entity_id auth_asym_ids} "
    "pdbx_entity_nonpoly{comp_id name}} "
    "branched_entities{"
    "rcsb_branched_entity_container_identifiers{entity_id auth_asym_ids} "
    "pdbx_entity_branch{type} "
    "rcsb_branched_entity{pdbx_description}} "
    "assemblies{"
    "rcsb_assembly_container_identifiers{assembly_id} "
    "pdbx_struct_assembly{oligomeric_details oligomeric_count details} "
    "rcsb_struct_symmetry{kind oligomeric_state stoichiometry symbol}}}}"
)
_LEGACY_CHAIN_QUERY = (
    '{polymer_entity_instance(entry_id:"%s",asym_id:"%s"){'
    "rcsb_polymer_entity_instance_container_identifiers{"
    "asym_id auth_asym_id entity_id auth_to_entity_poly_seq_mapping} "
    "rcsb_polymer_instance_feature{type feature_positions{beg_seq_id end_seq_id}} "
    "polymer_entity{"
    "rcsb_polymer_entity{pdbx_description pdbx_mutation} "
    "entity_poly{pdbx_seq_one_letter_code_can} "
    "rcsb_entity_source_organism{ncbi_scientific_name} "
    "rcsb_polymer_entity_align{reference_database_name reference_database_accession "
    "aligned_regions{entity_beg_seq_id ref_beg_seq_id length}}}}}"
)
_CHAIN_QUERY = (
    '{polymer_entity_instance(entry_id:"%s",asym_id:"%s"){'
    "rcsb_polymer_entity_instance_container_identifiers{"
    "asym_id auth_asym_id entity_id auth_to_entity_poly_seq_mapping} "
    "rcsb_polymer_instance_feature{type feature_positions{beg_seq_id end_seq_id}} "
    "polymer_entity{"
    "rcsb_polymer_entity{pdbx_description pdbx_mutation} "
    "entity_poly{rcsb_entity_polymer_type pdbx_seq_one_letter_code pdbx_seq_one_letter_code_can} "
    "rcsb_entity_source_organism{ncbi_scientific_name} "
    "rcsb_polymer_entity_align{reference_database_name reference_database_accession "
    "aligned_regions{entity_beg_seq_id ref_beg_seq_id length}}}}}"
)
_BATCH_ENTRIES_QUERY = (
    "{entries(entry_ids:%s){rcsb_id "
    "struct{title} "
    "exptl{method} "
    "rcsb_entry_info{resolution_combined} "
    "rcsb_accession_info{initial_release_date} "
    "nonpolymer_entities{pdbx_entity_nonpoly{comp_id}}}}"
)


def normalise_pdb_id(raw_id: str) -> str | None:
    """Validate and canonicalise a 4-character PDB ID or an extended wwPDB ID (pdb_0000xxxx)."""
    cleaned = raw_id.strip().upper()
    if PDB_ID_RE.match(cleaned):
        return cleaned
    ext = EXTENDED_PDB_ID_RE.match(cleaned)
    if ext:
        suffix = ext.group(1)
        if suffix.startswith("0000") and PDB_ID_RE.match(suffix[4:]):
            return suffix[4:]
        return f"pdb_{suffix.lower()}"
    return None


def entry_url(pdb_id: str) -> str:
    return f"{BASE}/entry/{pdb_id}"


def polymer_url(pdb_id: str, entity_id: str) -> str:
    """REST record for one polymer entity. The eval's gold answers are computed from it."""
    return f"{BASE}/polymer_entity/{pdb_id}/{entity_id}"


def nonpolymer_url(pdb_id: str, entity_id: str) -> str:
    """REST record for one ligand entity. The eval's gold answers are computed from it."""
    return f"{BASE}/nonpolymer_entity/{pdb_id}/{entity_id}"


def holdings_url(pdb_id: str) -> str:
    return f"{HOLDINGS}/{pdb_id}"


def entities_url(pdb_id: str) -> str:
    return f"{GRAPHQL}?{urlencode({'query': _ENTITIES_QUERY % pdb_id})}"


def _legacy_entities_url(pdb_id: str) -> str:
    return f"{GRAPHQL}?{urlencode({'query': _LEGACY_ENTITIES_QUERY % pdb_id})}"


def chain_url(pdb_id: str, asym_id: str) -> str:
    return f"{GRAPHQL}?{urlencode({'query': _CHAIN_QUERY % (pdb_id, asym_id)})}"


def _legacy_chain_url(pdb_id: str, asym_id: str) -> str:
    return f"{GRAPHQL}?{urlencode({'query': _LEGACY_CHAIN_QUERY % (pdb_id, asym_id)})}"


def batch_entries_url(pdb_ids: list[str]) -> str:
    ids_literal = json.dumps(pdb_ids, separators=(",", ":"))
    return f"{GRAPHQL}?{urlencode({'query': _BATCH_ENTRIES_QUERY % ids_literal})}"


def search_url(payload: dict[str, Any]) -> str:
    encoded = json.dumps(payload, separators=(",", ":"))
    return f"{SEARCH}?{urlencode({'json': encoded})}"


def source(pdb_id: str, response: Response) -> Source:
    return Source(
        database="RCSB PDB",
        record_id=pdb_id,
        url=f"https://www.rcsb.org/structure/{pdb_id}",
        retrieved_at=response.retrieved_at,
    )


def _date(value: Any) -> str | None:
    return str(value)[:10] if value else None


def _id_key(value: str) -> tuple[int, str]:
    return (len(value), value)


def _graphql(fetcher: Fetcher, url: str, what: str) -> dict[str, Any]:
    """Run one GraphQL query. An error in the reply is a rejected request, not "no data"."""
    response = fetcher.get_json(url)
    raise_if_rejected(response, what)
    body = response.body
    if response.status != 200 or not isinstance(body, dict):
        raise UpstreamError(f"{what}: HTTP {response.status} from the RCSB GraphQL API")
    if body.get("errors"):
        raise RejectedRequestError(
            f"{what}: RCSB PDB rejected the query ({response.upstream_message()}). This is "
            "a problem with the query, not evidence that the record is missing."
        )
    data = body.get("data")
    if not isinstance(data, dict):
        raise MalformedRecordError(f"{what}: the GraphQL reply carried no data")
    return data


def _graphql_with_legacy(
    fetcher: Fetcher, primary_url: str, legacy_url: str, what: str
) -> dict[str, Any]:
    """Use the rich v0.3 GraphQL query; in offline/replay, fall back to a cached v0.2 snapshot."""
    if (
        fetcher.mode in (Mode.OFFLINE, Mode.REPLAY)
        and not fetcher.has_cached(primary_url)
        and fetcher.has_cached(legacy_url)
    ):
        return _graphql(fetcher, legacy_url, what)
    return _graphql(fetcher, primary_url, what)


def _missing(fetcher: Fetcher, pdb_id: str, response: Response) -> Cited[Any]:
    """Explain a 404: obsolete and superseded, deposited but on hold, or never assigned."""
    cited = [source(pdb_id, response)]
    try:
        holdings = fetcher.get_json(holdings_url(pdb_id))
    except (UpstreamError, OfflineMissError):
        return Cited(
            found=False,
            note=f"RCSB PDB has no released entry {pdb_id} (HTTP {response.status}); whether "
            "it was withdrawn or is still on hold could not be checked",
            sources=cited,
        )
    combined = (
        holdings.body.get("rcsb_repository_holdings_combined", {})
        if holdings.status == 200 and isinstance(holdings.body, dict)
        else {}
    )
    status = str(combined.get("status") or "")
    if status == "REMOVED":
        successor = combined.get("id_code_replaced_by_latest")
        note = f"PDB entry {pdb_id} is obsolete: it was removed from the archive and " + (
            f"superseded by {successor}; look that entry up instead"
            if successor
            else "has no replacement"
        )
    elif status == "UNRELEASED":
        note = (
            f"PDB entry {pdb_id} has been deposited but is not released (status "
            f"{combined.get('status_code', 'unknown')}), so it has no public coordinates, "
            "method or resolution yet"
        )
    elif holdings.status == 404:
        note = f"RCSB PDB has no entry {pdb_id}: that ID is not in the archive"
    else:
        note = f"RCSB PDB has no released entry {pdb_id} (HTTP {response.status})"
    return Cited(found=False, note=note, sources=cited)


def _load_entry(fetcher: Fetcher, raw_id: str) -> tuple[str, Response | None, Cited[Any]]:
    """Check the ID and fetch the entry. The response is None when there is no entry."""
    pdb_id = normalise_pdb_id(raw_id)
    if pdb_id is None:
        return (
            raw_id.strip().upper(),
            None,
            Cited(
                found=False,
                note=f"'{raw_id}' is not a four-character PDB ID (or extended pdb_0000xxxx ID)",
            ),
        )
    response = fetcher.get_json(entry_url(pdb_id))
    raise_if_rejected(response, f"RCSB PDB {pdb_id}")
    if response.status in (404, 410):
        return pdb_id, None, _missing(fetcher, pdb_id, response)
    if not isinstance(response.body, dict):
        raise MalformedRecordError(f"RCSB PDB {pdb_id}: the response was not a record")
    return pdb_id, response, Cited(found=True, sources=[source(pdb_id, response)])


def _entities(fetcher: Fetcher, pdb_id: str) -> dict[str, Any]:
    entry = _graphql_with_legacy(
        fetcher, entities_url(pdb_id), _legacy_entities_url(pdb_id), f"RCSB PDB {pdb_id}"
    ).get("entry")
    if not isinstance(entry, dict):
        raise MalformedRecordError(
            f"RCSB PDB {pdb_id}: the entry exists but its entity records did not load"
        )
    return entry


def _organisms(raw: dict[str, Any]) -> tuple[str | None, int | None]:
    items = raw.get("rcsb_entity_source_organism") or []
    names: list[str] = []
    for item in items:
        name = item.get("ncbi_scientific_name")
        if name and str(name) not in names:
            names.append(str(name))
    taxon = items[0].get("ncbi_taxonomy_id") if items else None
    return ("; ".join(names) or None), taxon


def _polymers(entry: dict[str, Any]) -> list[PolymerEntity]:
    polymers: list[PolymerEntity] = []
    for raw in entry.get("polymer_entities") or []:
        ids = raw.get("rcsb_polymer_entity_container_identifiers") or {}
        organism, taxon_id = _organisms(raw)
        poly = raw.get("entity_poly") or {}
        chains = [
            str((inst.get("rcsb_polymer_entity_instance_container_identifiers") or {})
                .get("auth_asym_id") or "")
            for inst in raw.get("polymer_entity_instances") or []
        ]  # fmt: skip
        polymers.append(
            PolymerEntity(
                entity_id=str(ids.get("entity_id", "")),
                description=(raw.get("rcsb_polymer_entity") or {}).get("pdbx_description"),
                polymer_type=poly.get("rcsb_entity_polymer_type"),
                chains=sorted((c for c in chains if c), key=_id_key),
                organism=organism,
                taxon_id=taxon_id,
                length=poly.get("rcsb_sample_sequence_length"),
                mutation=(raw.get("rcsb_polymer_entity") or {}).get("pdbx_mutation"),
                uniprot_accessions=[str(a) for a in ids.get("uniprot_ids") or []],
            )
        )
    polymers.sort(key=lambda p: _id_key(p.entity_id))
    return polymers


def _ligands(entry: dict[str, Any]) -> list[Ligand]:
    ligands: list[tuple[str, Ligand]] = []
    for raw in entry.get("nonpolymer_entities") or []:
        ids = raw.get("rcsb_nonpolymer_entity_container_identifiers") or {}
        nonpoly = raw.get("pdbx_entity_nonpoly") or {}
        comp_id = nonpoly.get("comp_id")
        if not comp_id:
            continue
        name = nonpoly.get("name")
        if name:
            if comp_id in METAL_IONS:
                name = f"{name} (metal ion; may be a cofactor or crystallisation additive)"
            elif comp_id in ADDITIVES:
                name = f"{name} (common additive or ion)"
        chains = sorted((str(c) for c in ids.get("auth_asym_ids") or []), key=_id_key)
        ligands.append(
            (str(ids.get("entity_id", "")), Ligand(comp_id=str(comp_id), name=name, chains=chains))
        )
    ligands.sort(key=lambda pair: _id_key(pair[0]))
    return [ligand for _, ligand in ligands]


def _branched(entry: dict[str, Any]) -> list[BranchedEntity]:
    branched: list[BranchedEntity] = []
    for raw in entry.get("branched_entities") or []:
        ids = raw.get("rcsb_branched_entity_container_identifiers") or {}
        branch = raw.get("pdbx_entity_branch") or {}
        desc = (raw.get("rcsb_branched_entity") or {}).get("pdbx_description")
        chains = sorted((str(c) for c in ids.get("auth_asym_ids") or []), key=_id_key)
        branched.append(
            BranchedEntity(
                entity_id=str(ids.get("entity_id", "")),
                branch_type=branch.get("type"),
                description=desc,
                chains=chains,
            )
        )
    branched.sort(key=lambda b: _id_key(b.entity_id))
    return branched


def _assemblies(entry: dict[str, Any]) -> list[Assembly]:
    assemblies: list[Assembly] = []
    for raw in entry.get("assemblies") or []:
        ids = raw.get("rcsb_assembly_container_identifiers") or {}
        info = raw.get("pdbx_struct_assembly") or {}
        syms = [s for s in (raw.get("rcsb_struct_symmetry") or []) if isinstance(s, dict)]
        chosen = next((s for s in syms if s.get("kind") == "Global Symmetry"), None) or (
            syms[0] if syms else {}
        )
        raw_count = info.get("oligomeric_count")
        count = (
            int(raw_count)
            if isinstance(raw_count, int) and not isinstance(raw_count, bool)
            else None
        )
        oligomeric_state = chosen.get("oligomeric_state") or info.get("oligomeric_details")
        stoich = [str(s) for s in chosen.get("stoichiometry") or [] if s]
        assemblies.append(
            Assembly(
                assembly_id=str(ids.get("assembly_id", "")),
                oligomeric_state=str(oligomeric_state) if oligomeric_state else None,
                stoichiometry=stoich,
                symmetry=str(chosen["symbol"]) if chosen.get("symbol") else None,
                oligomeric_count=count,
                details=str(info["details"]) if info.get("details") else None,
            )
        )
    assemblies.sort(key=lambda a: _id_key(a.assembly_id))
    return assemblies


def _refine_float(body: dict[str, Any], key: str) -> float | None:
    refine = body.get("refine") or []
    if not refine or not isinstance(refine[0], dict):
        return None
    value = refine[0].get(key)
    if isinstance(value, bool) or not isinstance(value, int | float):
        return None
    return round(float(value), 4)


def get_structure(fetcher: Fetcher, raw_id: str) -> Cited[StructureEntry]:
    pdb_id, response, result = _load_entry(fetcher, raw_id)
    if response is None:
        return Cited[StructureEntry](found=False, note=result.note, sources=result.sources)
    body: dict[str, Any] = response.body
    info = body.get("rcsb_entry_info", {})
    resolutions = info.get("resolution_combined") or []
    entities = _entities(fetcher, pdb_id)
    polymers, ligands = _polymers(entities), _ligands(entities)
    branched, assemblies = _branched(entities), _assemblies(entities)
    truncated = (
        len(polymers) > MAX_POLYMERS or len(ligands) > MAX_LIGANDS or len(branched) > MAX_BRANCHED
    )
    entry = StructureEntry(
        pdb_id=pdb_id,
        title=body.get("struct", {}).get("title"),
        methods=[str(e.get("method")) for e in body.get("exptl", []) if e.get("method")],
        resolution_angstrom=float(resolutions[0]) if resolutions else None,
        r_free=_refine_float(body, "ls_R_factor_R_free"),
        r_work=_refine_float(body, "ls_R_factor_R_work"),
        deposit_date=_date(body.get("rcsb_accession_info", {}).get("deposit_date")),
        release_date=_date(body.get("rcsb_accession_info", {}).get("initial_release_date")),
        polymer_entities=polymers[:MAX_POLYMERS],
        ligands=ligands[:MAX_LIGANDS],
        branched_entities=branched[:MAX_BRANCHED],
        assemblies=assemblies,
        truncated=truncated,
    )
    notes: list[str] = []
    if truncated:
        notes.append(
            f"showing the first {MAX_POLYMERS} polymer entities, {MAX_LIGANDS} ligands "
            f"and {MAX_BRANCHED} branched entities"
        )
    asu_chains = sum(len(p.chains) for p in polymers)
    if (
        assemblies
        and assemblies[0].oligomeric_count is not None
        and asu_chains > 0
        and assemblies[0].oligomeric_count != asu_chains
    ):
        asm = assemblies[0]
        state = asm.oligomeric_state or f"{asm.oligomeric_count}-mer"
        notes.append(
            f"biological assembly {asm.assembly_id} is {state} "
            f"({asm.oligomeric_count} polymer chain(s)), whereas the asymmetric unit "
            f"contains {asu_chains} polymer chain(s)"
        )
    return Cited[StructureEntry](
        found=True, data=entry, note="; ".join(notes) or None, sources=result.sources
    )


# Live RCSB PDB Search API v2 + batch GraphQL metadata hydration.


def _search_node_text(attribute: str, operator: str, value: Any) -> dict[str, Any]:
    return {
        "type": "terminal",
        "service": "text",
        "parameters": {"attribute": attribute, "operator": operator, "value": value},
    }


def search_structures(
    fetcher: Fetcher,
    query: str | None = None,
    uniprot_accession: str | None = None,
    ligand_id: str | None = None,
    method: str | None = None,
    max_resolution: float | None = None,
    taxon_id: int | None = None,
    sort_by: SortBy | None = None,
    limit: int = 10,
) -> Cited[StructureSearchResult]:
    """Search RCSB PDB live (updated weekly) by accession, ligand, method, resolution or text."""
    nodes: list[dict[str, Any]] = []
    has_structured_filter = False
    if query is not None and query.strip():
        nodes.append(
            {"type": "terminal", "service": "full_text", "parameters": {"value": query.strip()}}
        )
    if uniprot_accession is not None and uniprot_accession.strip():
        acc = uniprot.normalise_accession(uniprot_accession)
        if not uniprot.ACCESSION_RE.match(acc):
            return Cited[StructureSearchResult](
                found=False, note=uniprot.not_an_accession(uniprot_accession)
            )
        nodes.append(
            _search_node_text(
                "rcsb_polymer_entity_container_identifiers."
                "reference_sequence_identifiers.database_accession",
                "exact_match",
                acc,
            )
        )
        has_structured_filter = True
    if ligand_id is not None and ligand_id.strip():
        comp = ligand_id.strip().upper()
        if not _COMP_ID_RE.match(comp):
            raise InvalidInputError(
                f"'{ligand_id}' is not a valid PDB chemical component ID (1-5 letters/digits)"
            )
        nodes.append(
            _search_node_text(
                "rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id",
                "exact_match",
                comp,
            )
        )
        has_structured_filter = True
    if method is not None and method.strip():
        canonical = uniprot.resolve_structure_method(method)
        rcsb_methods = _RCSB_METHODS.get(canonical or "")
        if rcsb_methods is None:
            supported = ", ".join(_RCSB_METHODS)
            return Cited[StructureSearchResult](
                found=False,
                note=(
                    f"'{method}' is not a recognised RCSB method filter (supported: {supported}), "
                    "so this says nothing about whether structures exist"
                ),
            )
        nodes.append(_search_node_text("exptl.method", "in", rcsb_methods))
        has_structured_filter = True
    if max_resolution is not None:
        if max_resolution <= 0:
            raise InvalidInputError("max_resolution must be positive (in Angstroms)")
        nodes.append(
            _search_node_text(
                "rcsb_entry_info.resolution_combined", "less_or_equal", float(max_resolution)
            )
        )
        has_structured_filter = True
    if taxon_id is not None:
        if taxon_id <= 0:
            raise InvalidInputError("taxon_id must be a positive NCBI taxonomy ID")
        nodes.append(
            _search_node_text(
                "rcsb_entity_source_organism.taxonomy_lineage.id", "exact_match", str(taxon_id)
            )
        )
        has_structured_filter = True
    if not nodes:
        raise InvalidInputError(
            "give at least one filter: query, uniprot_accession, ligand_id, method, "
            "max_resolution or taxon_id"
        )

    limit = max(1, min(limit, 25))
    chosen_sort: SortBy = sort_by or ("resolution" if has_structured_filter else "relevance")
    request_options: dict[str, Any] = {"paginate": {"start": 0, "rows": limit}}
    if chosen_sort == "resolution":
        request_options["sort"] = [
            {"sort_by": "rcsb_entry_info.resolution_combined", "direction": "asc"}
        ]
    elif chosen_sort == "release_date":
        request_options["sort"] = [
            {"sort_by": "rcsb_accession_info.initial_release_date", "direction": "desc"}
        ]

    payload: dict[str, Any] = {
        "query": nodes[0]
        if len(nodes) == 1
        else {
            "type": "group",
            "logical_operator": "and",
            "nodes": nodes,
        },
        "return_type": "entry",
        "request_options": request_options,
    }
    response = fetcher.get_json(search_url(payload))
    raise_if_rejected(response, "RCSB PDB search")
    if response.status == 204 or not response.body:
        return Cited[StructureSearchResult](
            found=False,
            note="RCSB PDB matched no structures for those filters",
            sources=[
                Source(
                    database="RCSB PDB",
                    record_id="search",
                    url="https://www.rcsb.org/search",
                    retrieved_at=response.retrieved_at,
                )
            ],
        )
    if response.status != 200 or not isinstance(response.body, dict):
        raise MalformedRecordError(f"RCSB PDB search returned HTTP {response.status}")
    raw_hits = response.body.get("result_set") or []
    pdb_ids = [str(row.get("identifier", "")).upper() for row in raw_hits if row.get("identifier")]
    total = int(response.body.get("total_count") or len(pdb_ids))
    if not pdb_ids:
        return Cited[StructureSearchResult](
            found=False,
            note="RCSB PDB matched no structures for those filters",
            sources=[
                Source(
                    database="RCSB PDB",
                    record_id="search",
                    url="https://www.rcsb.org/search",
                    retrieved_at=response.retrieved_at,
                )
            ],
        )

    batch_data = _graphql(fetcher, batch_entries_url(pdb_ids), "RCSB PDB search summary")
    by_id: dict[str, dict[str, Any]] = {}
    for item in batch_data.get("entries") or []:
        if isinstance(item, dict) and item.get("rcsb_id"):
            by_id[str(item["rcsb_id"]).upper()] = item

    hits: list[StructureSearchHit] = []
    sources: list[Source] = []
    for pid in pdb_ids:
        item = by_id.get(pid, {})
        resolutions = (item.get("rcsb_entry_info") or {}).get("resolution_combined") or []
        raw_ligs: list[str] = []
        for np in item.get("nonpolymer_entities") or []:
            lig_comp = (np.get("pdbx_entity_nonpoly") or {}).get("comp_id")
            if lig_comp and str(lig_comp) not in ADDITIVES and str(lig_comp) not in raw_ligs:
                raw_ligs.append(str(lig_comp))
        hits.append(
            StructureSearchHit(
                pdb_id=pid,
                title=(item.get("struct") or {}).get("title"),
                methods=[
                    str(e.get("method"))
                    for e in (item.get("exptl") or [])
                    if isinstance(e, dict) and e.get("method")
                ],
                resolution_angstrom=float(resolutions[0]) if resolutions else None,
                release_date=_date(
                    (item.get("rcsb_accession_info") or {}).get("initial_release_date")
                ),
                ligands=raw_ligs,
            )
        )
        sources.append(source(pid, response))
    return Cited[StructureSearchResult](
        found=True,
        data=StructureSearchResult(total=total, returned=len(hits), structures=hits),
        sources=sources,
    )


# Residue numbering: author numbers in a chain <-> positions on the UniProtKB sequence.


def parse_seq_monomers(raw_sequence: str) -> list[tuple[str, bool]]:
    """Parse mmCIF pdbx_seq_one_letter_code into (code, is_parenthesised) per position.

    Standard protein/RNA residues appear as single letters (e.g. 'T', 'G'); modified
    residues and DNA nucleotides appear in parentheses (e.g. '(TPO)', '(MSE)', '(DG)').
    """
    cleaned = re.sub(r"\s+", "", raw_sequence)
    out: list[tuple[str, bool]] = []
    for paren, single in _MONOMER_RE.findall(cleaned):
        if paren:
            out.append((paren.upper(), True))
        else:
            out.append((single.upper(), False))
    return out


def _is_protein(polymer_type: str | None) -> bool:
    """True for protein/polypeptide chains, or legacy snapshots lacking polymer_type."""
    if polymer_type is None:
        return True
    lower = polymer_type.lower()
    return "protein" in lower or "polypeptide" in lower


@dataclass(frozen=True)
class _Segment:
    """A gap-free run of the deposited construct aligned to one UniProtKB sequence."""

    accession: str
    seq_start: int  # 1-based index into the construct
    uniprot_start: int
    length: int

    def uniprot_position(self, seq_id: int) -> int | None:
        offset = seq_id - self.seq_start
        return self.uniprot_start + offset if 0 <= offset < self.length else None

    def seq_id(self, uniprot_position: int) -> int | None:
        offset = uniprot_position - self.uniprot_start
        return self.seq_start + offset if 0 <= offset < self.length else None


@dataclass(frozen=True)
class _Chain:
    author_id: str
    asym_id: str
    entity_id: str
    description: str | None
    organism: str | None
    mutation: str | None
    numbering: list[str]  # author residue number of each construct position
    sequence: str  # one canonical letter per construct position
    segments: list[_Segment]
    unobserved: list[tuple[int, int]] | None  # construct ranges with no coordinates
    polymer_type: str | None = None
    monomers: list[tuple[str, bool]] | None = None  # exact mmCIF monomers, if loaded

    def observed(self, seq_id: int) -> bool | None:
        if self.unobserved is None:
            return None
        return not any(first <= seq_id <= last for first, last in self.unobserved)

    def coverage(self) -> list[ChainCoverage]:
        out: list[ChainCoverage] = []
        for seg in self.segments:
            last = seg.seq_start + seg.length - 1
            if 1 <= seg.seq_start <= last <= len(self.numbering):
                out.append(
                    ChainCoverage(
                        uniprot_accession=seg.accession,
                        uniprot_start=seg.uniprot_start,
                        uniprot_end=seg.uniprot_start + seg.length - 1,
                        author_start=self.numbering[seg.seq_start - 1],
                        author_end=self.numbering[last - 1],
                    )
                )
        return out

    def describe(self) -> str:
        covered = self.coverage()
        if not covered:
            return "it has no residues aligned to UniProtKB"
        return "it covers " + ", ".join(
            f"{c.uniprot_accession} {c.uniprot_start}-{c.uniprot_end} "
            f"(author residues {c.author_start} to {c.author_end})"
            for c in covered
        )


def _chain_instances(entities: dict[str, Any]) -> list[tuple[str, str]]:
    """(author chain ID, mmCIF chain ID) for every polymer chain in the entry."""
    pairs: list[tuple[str, str]] = []
    for raw in entities.get("polymer_entities") or []:
        for inst in raw.get("polymer_entity_instances") or []:
            ids = inst.get("rcsb_polymer_entity_instance_container_identifiers") or {}
            if ids.get("asym_id"):
                pairs.append((str(ids.get("auth_asym_id") or ids["asym_id"]), str(ids["asym_id"])))
    return pairs


def _pick_chains(pairs: list[tuple[str, str]], wanted: str) -> list[tuple[str, str]]:
    """Chains matching what the caller typed: author ID first, then the mmCIF ID."""
    for index in (0, 1):
        exact = [p for p in pairs if p[index] == wanted]
        if exact:
            return exact
    return [p for p in pairs if p[0].upper() == wanted.upper()]


def _segments(entity: dict[str, Any]) -> list[_Segment]:
    segments: list[_Segment] = []
    for align in entity.get("rcsb_polymer_entity_align") or []:
        if str(align.get("reference_database_name", "")).lower() != "uniprot":
            continue
        accession = str(align.get("reference_database_accession") or "")
        for region in align.get("aligned_regions") or []:
            try:
                segments.append(
                    _Segment(
                        accession,
                        int(region["entity_beg_seq_id"]),
                        int(region["ref_beg_seq_id"]),
                        int(region["length"]),
                    )
                )
            except (KeyError, TypeError, ValueError):
                continue
    return segments


def _unobserved(instance: dict[str, Any]) -> list[tuple[int, int]] | None:
    features = instance.get("rcsb_polymer_instance_feature")
    if features is None:
        return None
    spans: list[tuple[int, int]] = []
    for feature in features:
        if feature.get("type") != "UNOBSERVED_RESIDUE_XYZ":
            continue
        for span in feature.get("feature_positions") or []:
            if span.get("beg_seq_id") is not None:
                first = int(span["beg_seq_id"])
                spans.append((first, int(span.get("end_seq_id") or first)))
    return spans


def _load_chain(fetcher: Fetcher, pdb_id: str, author_id: str, asym_id: str) -> _Chain:
    if not _ASYM_RE.match(asym_id):
        raise MalformedRecordError(f"RCSB PDB {pdb_id}: unexpected chain ID '{asym_id}'")
    what = f"RCSB PDB {pdb_id} chain {author_id}"
    instance = _graphql_with_legacy(
        fetcher, chain_url(pdb_id, asym_id), _legacy_chain_url(pdb_id, asym_id), what
    ).get("polymer_entity_instance")
    if not isinstance(instance, dict):
        raise MalformedRecordError(f"{what}: the chain record did not load")
    ids = instance.get("rcsb_polymer_entity_instance_container_identifiers") or {}
    entity = instance.get("polymer_entity") or {}
    poly = entity.get("entity_poly") or {}
    numbering = [str(n) for n in ids.get("auth_to_entity_poly_seq_mapping") or []]
    raw_can = poly.get("pdbx_seq_one_letter_code_can") or ""
    sequence = re.sub(r"\s+", "", str(raw_can))
    if not numbering or len(numbering) != len(sequence):
        raise MalformedRecordError(f"{what}: residue numbering is unavailable")
    raw_exact = poly.get("pdbx_seq_one_letter_code")
    parsed_monomers = parse_seq_monomers(str(raw_exact)) if raw_exact else None
    if parsed_monomers is not None and len(parsed_monomers) != len(numbering):
        parsed_monomers = None
    raw_polymer_type = poly.get("rcsb_entity_polymer_type")
    described = entity.get("rcsb_polymer_entity") or {}
    organisms = entity.get("rcsb_entity_source_organism") or [{}]
    return _Chain(
        author_id=author_id,
        asym_id=asym_id,
        entity_id=str(ids.get("entity_id", "")),
        description=described.get("pdbx_description"),
        organism=organisms[0].get("ncbi_scientific_name"),
        mutation=described.get("pdbx_mutation"),
        numbering=numbering,
        sequence=sequence,
        segments=_segments(entity),
        unobserved=_unobserved(instance),
        polymer_type=str(raw_polymer_type) if raw_polymer_type else None,
        monomers=parsed_monomers,
    )


def _locate(
    chain: _Chain,
    pdb_id: str,
    author_residue: str | None,
    uniprot_position: int | None,
    uniprot_accession: str | None = None,
) -> tuple[int, _Segment | None] | str:
    """Find the construct position asked for, or say why this chain does not have it."""
    where = f"chain {chain.author_id} of {pdb_id}"
    if author_residue is not None:
        if author_residue not in chain.numbering:
            return (
                f"{where} has no residue numbered {author_residue} (author numbering runs "
                f"{chain.numbering[0]} to {chain.numbering[-1]}); {chain.describe()}"
            )
        seq_id = chain.numbering.index(author_residue) + 1
        aligned = [s for s in chain.segments if s.uniprot_position(seq_id) is not None]
        return seq_id, (aligned[0] if aligned else None)
    assert uniprot_position is not None
    hits = [s for s in chain.segments if s.seq_id(uniprot_position) is not None]
    if uniprot_accession is not None:
        wanted_acc = uniprot.normalise_accession(uniprot_accession)
        hits = [s for s in hits if s.accession.upper() == wanted_acc]
    accessions = sorted({s.accession for s in hits})
    if len(accessions) > 1:
        return (
            f"{where} is a fusion of {', '.join(accessions)}, and position {uniprot_position} "
            f"exists in more than one of them; pass uniprot_accession to disambiguate; "
            f"{chain.describe()}"
        )
    if not hits:
        for_acc = (
            f" of {uniprot.normalise_accession(uniprot_accession)}" if uniprot_accession else ""
        )
        return (
            f"{where} does not include UniProtKB position {uniprot_position}{for_acc}; "
            f"{chain.describe()}"
        )
    found = hits[0].seq_id(uniprot_position)
    assert found is not None
    return found, hits[0]


def _residue_identity(chain: _Chain, seq_id: int) -> tuple[str, str, str | None, list[str]]:
    """Return (one_letter, three_letter_or_comp_id, modified_comp_id, notes) for seq_id."""
    letter = chain.sequence[seq_id - 1]
    notes: list[str] = []
    monomer = chain.monomers[seq_id - 1] if chain.monomers is not None else (letter, False)
    monomer_code, is_paren = monomer
    if not _is_protein(chain.polymer_type):
        three_letter = monomer_code
        modified = monomer_code if (is_paren and monomer_code not in _STANDARD_DNA) else None
        article = (
            "an"
            if (chain.polymer_type or "").upper().startswith(("A", "E", "I", "O", "R"))
            else "a"
        )
        notes.append(
            f"chain {chain.author_id} is {article} {chain.polymer_type} polymer, not a protein "
            f"(monomer {three_letter})"
        )
        return letter, three_letter, modified, notes
    if is_paren:
        notes.append(
            f"chemically modified or non-standard residue {monomer_code} in the structure "
            f"(canonical parent {letter})"
        )
        return letter, monomer_code, monomer_code, notes
    return letter, uniprot.THREE_LETTER.get(letter, "Xaa"), None, notes


def _uniprot_residue(
    fetcher: Fetcher,
    accession: str,
    position: int,
    cache: dict[str, tuple[uniprot.LoadedSequence | None, str | None]] | None = None,
) -> tuple[str | None, list[Source], str | None]:
    """The canonical residue at a position, its source, and a note if it could not be read."""
    if cache is not None and accession in cache:
        loaded, err = cache[accession]
    else:
        err = None
        loaded = None
        try:
            loaded, _ = uniprot.load_sequence(fetcher, accession)
        except (UpstreamError, OfflineMissError) as exc:
            err = f"the UniProtKB residue could not be checked ({type(exc).__name__})"
        if cache is not None:
            cache[accession] = (loaded, err)
    if err is not None:
        return None, [], err
    if loaded is None or position > len(loaded.sequence):
        return None, [], f"UniProtKB {accession} has no residue {position} to compare with"
    return loaded.sequence[position - 1], loaded.sources, None


def _mapped_item(
    fetcher: Fetcher,
    chain: _Chain,
    seq_id: int,
    segment: _Segment | None,
    seq_cache: dict[str, tuple[uniprot.LoadedSequence | None, str | None]] | None = None,
) -> tuple[MappedResidue, list[Source], list[str]]:
    letter, three_letter, modified, notes = _residue_identity(chain, seq_id)
    author_residue = chain.numbering[seq_id - 1]
    sources: list[Source] = []
    accession = position = uniprot_letter = None
    if segment is None:
        if _is_protein(chain.polymer_type):
            notes.append(
                f"residue {author_residue} is part of the construct but is not aligned to "
                "UniProtKB (an expression tag, linker or unmapped segment)"
            )
    else:
        accession, position = segment.accession, segment.uniprot_position(seq_id)
        assert position is not None
        uniprot_letter, sources, problem = _uniprot_residue(fetcher, accession, position, seq_cache)
        if problem:
            notes.append(problem)
    matches = None if uniprot_letter is None else uniprot_letter == letter
    if matches is False:
        notes.append(
            f"the structure has {letter} where {accession} has {uniprot_letter} at {position}: "
            "an engineered mutation, a variant or a sequence difference"
            + (f" (depositor's note: {chain.mutation})" if chain.mutation else "")
        )
    observed = chain.observed(seq_id)
    if observed is False:
        notes.append(
            "this residue is in the crystallised or imaged construct but was not modelled: "
            "it has no coordinates"
        )
    item = MappedResidue(
        author_residue=author_residue,
        label_seq_id=seq_id,
        structure_residue=letter,
        structure_residue_three_letter=three_letter,
        modified_residue=modified,
        observed=observed,
        uniprot_accession=accession,
        uniprot_position=position,
        uniprot_residue=uniprot_letter,
        matches_uniprot=matches,
        note="; ".join(notes) or None,
    )
    return item, sources, notes


def _mapping(
    fetcher: Fetcher, pdb_id: str, chain: _Chain, seq_id: int, segment: _Segment | None
) -> tuple[ResidueMapping, list[Source], list[str]]:
    item, sources, notes = _mapped_item(fetcher, chain, seq_id, segment)
    mapping = ResidueMapping(
        pdb_id=pdb_id,
        chain=chain.author_id,
        label_asym_id=chain.asym_id,
        entity_id=chain.entity_id,
        entity_description=chain.description,
        polymer_type=chain.polymer_type,
        organism=chain.organism,
        author_residue=item.author_residue,
        label_seq_id=item.label_seq_id,
        structure_residue=item.structure_residue,
        structure_residue_three_letter=item.structure_residue_three_letter,
        modified_residue=item.modified_residue,
        observed=item.observed,
        uniprot_accession=item.uniprot_accession,
        uniprot_position=item.uniprot_position,
        uniprot_residue=item.uniprot_residue,
        matches_uniprot=item.matches_uniprot,
        coverage=chain.coverage(),
    )
    return mapping, sources, notes


def map_structure_residue(
    fetcher: Fetcher,
    raw_id: str,
    chain: str,
    residue_number: int | None = None,
    insertion_code: str | None = None,
    uniprot_position: int | None = None,
    uniprot_accession: str | None = None,
) -> Cited[ResidueMapping]:
    """Translate between a chain's author numbering and UniProtKB positions.

    Give residue_number (with insertion_code if it has one) to go from the structure to
    UniProtKB, or uniprot_position to go the other way.
    """
    if (residue_number is None) == (uniprot_position is None):
        raise InvalidInputError("give exactly one of residue_number or uniprot_position")
    wanted_chain = chain.strip()
    if not _ASYM_RE.match(wanted_chain):
        raise InvalidInputError(f"'{chain}' is not a chain ID")
    pdb_id, response, result = _load_entry(fetcher, raw_id)
    if response is None:
        return Cited[ResidueMapping](found=False, note=result.note, sources=result.sources)
    pairs = _chain_instances(_entities(fetcher, pdb_id))
    candidates = _pick_chains(pairs, wanted_chain)
    if not candidates:
        known = ", ".join(sorted({p[0] for p in pairs}, key=_id_key)[:40]) or "none"
        return Cited[ResidueMapping](
            found=False,
            note=f"PDB entry {pdb_id} has no polymer chain '{wanted_chain}'; chains: {known}",
            sources=result.sources,
        )
    author_residue = (
        None
        if residue_number is None
        else f"{residue_number}{(insertion_code or '').strip().upper()}"
    )
    misses: list[str] = []
    for author_id, asym_id in candidates:  # an author chain ID can name more than one polymer
        loaded = _load_chain(fetcher, pdb_id, author_id, asym_id)
        located = _locate(loaded, pdb_id, author_residue, uniprot_position, uniprot_accession)
        if isinstance(located, str):
            misses.append(located)
            continue
        mapping, extra_sources, notes = _mapping(fetcher, pdb_id, loaded, *located)
        if author_id != wanted_chain:
            notes.insert(0, f"'{wanted_chain}' matched author chain {author_id}")
        return Cited[ResidueMapping](
            found=True,
            data=mapping,
            note="; ".join(notes) or None,
            sources=[*result.sources, *extra_sources],
        )
    return Cited[ResidueMapping](found=False, note="; ".join(misses), sources=result.sources)


def _normalise_author_res(raw: str) -> str:
    cleaned = raw.strip()
    match = _AUTHOR_RES_RE.match(cleaned)
    if not match:
        raise InvalidInputError(
            f"'{raw}' is not an author residue number (expected e.g. '195' or '60A')"
        )
    return f"{int(match.group(1))}{match.group(2).upper()}"


def map_structure_residues(
    fetcher: Fetcher,
    raw_id: str,
    chain: str,
    author_residues: list[str] | None = None,
    uniprot_positions: list[int] | None = None,
    uniprot_start: int | None = None,
    uniprot_end: int | None = None,
    uniprot_accession: str | None = None,
) -> Cited[BatchResidueMapping]:
    """Map up to 50 residues at once between a PDB chain and UniProtKB.

    Provide exactly one of:
    - author_residues (e.g. ["60", "60A", "195"])
    - uniprot_positions (e.g. [12, 13, 61])
    - uniprot_start (with optional uniprot_end) for a contiguous UniProt range
    """
    has_range = uniprot_start is not None or uniprot_end is not None
    modes = sum(x is not None for x in (author_residues, uniprot_positions)) + int(has_range)
    if modes != 1:
        raise InvalidInputError(
            "give exactly one of author_residues, uniprot_positions, or uniprot_start/uniprot_end"
        )
    if uniprot_end is not None and uniprot_start is None:
        raise InvalidInputError("uniprot_end needs uniprot_start")

    author_targets: list[str] | None = None
    uniprot_targets: list[int] | None = None
    if author_residues is not None:
        if not author_residues or len(author_residues) > MAX_BATCH:
            raise InvalidInputError(f"author_residues must hold 1 to {MAX_BATCH} items")
        author_targets = [_normalise_author_res(r) for r in author_residues]
    elif uniprot_positions is not None:
        if not uniprot_positions or len(uniprot_positions) > MAX_BATCH:
            raise InvalidInputError(f"uniprot_positions must hold 1 to {MAX_BATCH} items")
        if any(p < 1 for p in uniprot_positions):
            raise InvalidInputError("uniprot_positions must be >= 1")
        uniprot_targets = list(uniprot_positions)
    else:
        assert uniprot_start is not None
        last = uniprot_start if uniprot_end is None else uniprot_end
        if uniprot_start < 1 or last < uniprot_start:
            raise InvalidInputError(
                f"invalid UniProt range: uniprot_start={uniprot_start}, uniprot_end={last}"
            )
        if last - uniprot_start + 1 > MAX_BATCH:
            raise InvalidInputError(f"range exceeds the {MAX_BATCH}-residue batch limit")
        uniprot_targets = list(range(uniprot_start, last + 1))

    wanted_chain = chain.strip()
    if not _ASYM_RE.match(wanted_chain):
        raise InvalidInputError(f"'{chain}' is not a chain ID")
    pdb_id, response, result = _load_entry(fetcher, raw_id)
    if response is None:
        return Cited[BatchResidueMapping](found=False, note=result.note, sources=result.sources)
    pairs = _chain_instances(_entities(fetcher, pdb_id))
    candidates = _pick_chains(pairs, wanted_chain)
    if not candidates:
        known = ", ".join(sorted({p[0] for p in pairs}, key=_id_key)[:40]) or "none"
        return Cited[BatchResidueMapping](
            found=False,
            note=f"PDB entry {pdb_id} has no polymer chain '{wanted_chain}'; chains: {known}",
            sources=result.sources,
        )

    best_loaded: _Chain | None = None
    best_found: list[tuple[int, _Segment | None]] = []
    best_missing: list[str] = []
    for author_id, asym_id in candidates:
        loaded = _load_chain(fetcher, pdb_id, author_id, asym_id)
        found_items: list[tuple[int, _Segment | None]] = []
        missing_items: list[str] = []
        if author_targets is not None:
            for target in author_targets:
                loc = _locate(loaded, pdb_id, target, None, uniprot_accession)
                if isinstance(loc, str):
                    missing_items.append(target)
                else:
                    found_items.append(loc)
        else:
            assert uniprot_targets is not None
            for pos in uniprot_targets:
                loc = _locate(loaded, pdb_id, None, pos, uniprot_accession)
                if isinstance(loc, str):
                    missing_items.append(str(pos))
                else:
                    found_items.append(loc)
        if best_loaded is None or len(found_items) > len(best_found):
            best_loaded, best_found, best_missing = loaded, found_items, missing_items
        if not missing_items:
            break

    assert best_loaded is not None
    seq_cache: dict[str, tuple[uniprot.LoadedSequence | None, str | None]] = {}
    mappings: list[MappedResidue] = []
    seen_source_ids: set[tuple[str, str]] = {(s.database, s.record_id) for s in result.sources}
    all_sources = list(result.sources)
    for seq_id, segment in best_found:
        item, extra_sources, _ = _mapped_item(fetcher, best_loaded, seq_id, segment, seq_cache)
        mappings.append(item)
        for src in extra_sources:
            key = (src.database, src.record_id)
            if key not in seen_source_ids:
                seen_source_ids.add(key)
                all_sources.append(src)

    notes: list[str] = []
    if best_loaded.author_id != wanted_chain:
        notes.append(f"'{wanted_chain}' matched author chain {best_loaded.author_id}")
    if not _is_protein(best_loaded.polymer_type):
        notes.append(
            f"chain {best_loaded.author_id} is a {best_loaded.polymer_type} polymer, not a protein"
        )
    if not mappings:
        notes.append(
            f"none of the requested residues were found on chain {best_loaded.author_id} of "
            f"{pdb_id}; {best_loaded.describe()}"
        )
    else:
        if best_missing:
            notes.append(
                f"{len(best_missing)} requested position(s) not in chain: "
                + ", ".join(best_missing[:10])
                + ("..." if len(best_missing) > 10 else "")
            )
        modified = [m.author_residue for m in mappings if m.modified_residue]
        if modified:
            notes.append(f"modified residues: {', '.join(modified)}")
        mismatches = [m.author_residue for m in mappings if m.matches_uniprot is False]
        if mismatches:
            notes.append(f"sequence differences from UniProtKB at author: {', '.join(mismatches)}")
        unobs = [m.author_residue for m in mappings if m.observed is False]
        if unobs:
            notes.append(f"unmodelled (no coordinates) at author: {', '.join(unobs)}")

    batch = BatchResidueMapping(
        pdb_id=pdb_id,
        chain=best_loaded.author_id,
        label_asym_id=best_loaded.asym_id,
        entity_id=best_loaded.entity_id,
        entity_description=best_loaded.description,
        polymer_type=best_loaded.polymer_type,
        organism=best_loaded.organism,
        coverage=best_loaded.coverage(),
        mappings=mappings,
        not_found=best_missing,
    )
    return Cited[BatchResidueMapping](
        found=bool(mappings),
        data=batch if mappings else None,
        note="; ".join(notes) or None,
        sources=all_sources,
    )
