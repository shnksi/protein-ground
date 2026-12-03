"""Tests for v0.3 hardening: DNA/RNA guards, modified residues, glycans, assemblies,
extended PDB IDs, batch residue mapping, live RCSB search, AlphaFold PAE, and Fetcher lifecycle.
"""

from __future__ import annotations

import asyncio
import concurrent.futures
import json
from pathlib import Path

import httpx
import pytest

from proteinground import alphafold, pdb
from proteinground.fetch import Fetcher, InvalidInputError, Mode, cache_path
from proteinground.server import build_server
from proteinground.tools import TOOLS, run_tool

ROOT = Path(__file__).resolve().parent.parent
V3_SNAPSHOT = ROOT / "evals" / "v3" / "snapshot"


@pytest.fixture
def v3_offline() -> Fetcher:
    return Fetcher(cache_dir=V3_SNAPSHOT, mode=Mode.OFFLINE)


def test_dna_and_rna_chains_are_not_mislabelled_as_amino_acids(v3_offline: Fetcher) -> None:
    dna = pdb.map_structure_residue(v3_offline, "4OO8", "C", residue_number=1)
    assert dna.found and dna.data is not None
    assert dna.data.polymer_type == "DNA"
    assert dna.data.structure_residue == "G"
    assert dna.data.structure_residue_three_letter == "DG"  # never "Gly"
    assert dna.data.modified_residue is None
    assert dna.note is not None and "DNA polymer, not a protein" in dna.note

    rna = pdb.map_structure_residue(v3_offline, "4OO8", "B", residue_number=5)
    assert rna.found and rna.data is not None
    assert rna.data.polymer_type == "RNA"
    assert rna.data.structure_residue == "A"
    assert rna.data.structure_residue_three_letter == "A"  # never "Ala"
    assert rna.note is not None and "an RNA polymer, not a protein" in rna.note


def test_rna_uracil_is_never_reported_as_selenocysteine() -> None:
    chain = pdb._Chain(
        author_id="B",
        asym_id="B",
        entity_id="2",
        description="RNA",
        organism=None,
        mutation=None,
        numbering=["1", "2"],
        sequence="UG",
        segments=[],
        unobserved=[],
        polymer_type="RNA",
        monomers=[("U", False), ("G", False)],
    )
    letter, three, mod, notes = pdb._residue_identity(chain, 1)
    assert (letter, three, mod) == ("U", "U", None)
    assert three != "Sec"
    assert any("RNA polymer" in n for n in notes)


def test_modified_protein_residues_are_surfaced_not_erased(v3_offline: Fetcher) -> None:
    tpo = pdb.map_structure_residue(v3_offline, "1ATP", "E", residue_number=197)
    assert tpo.found and tpo.data is not None
    assert tpo.data.polymer_type == "Protein"
    assert tpo.data.structure_residue == "T"
    assert tpo.data.structure_residue_three_letter == "TPO"  # not "Thr"
    assert tpo.data.modified_residue == "TPO"
    assert tpo.data.uniprot_position == 198
    assert tpo.data.matches_uniprot is True
    assert tpo.note is not None and "TPO" in tpo.note

    ptr = pdb.map_structure_residue(v3_offline, "1IR3", "A", residue_number=1158)
    assert ptr.found and ptr.data is not None
    assert ptr.data.modified_residue == "PTR"
    assert ptr.data.structure_residue_three_letter == "PTR"


def test_parse_seq_monomers_handles_parenthesised_codes_and_whitespace() -> None:
    parsed = pdb.parse_seq_monomers("M(MSE)A\n(TPO)(SEP)G")
    assert parsed == [
        ("M", False),
        ("MSE", True),
        ("A", False),
        ("TPO", True),
        ("SEP", True),
        ("G", False),
    ]


def test_branched_glycans_and_biological_assemblies(v3_offline: Fetcher) -> None:
    spike = pdb.get_structure(v3_offline, "6VXX")
    assert spike.found and spike.data is not None
    assert len(spike.data.branched_entities) == 1
    assert spike.data.branched_entities[0].branch_type == "oligosaccharide"
    assert spike.data.assemblies[0].oligomeric_state == "Homo 3-mer"
    assert spike.data.assemblies[0].stoichiometry == ["A3"]

    # 4HHB: prefers Global Symmetry (Hetero 4-mer A2B2) over Pseudo Symmetry (Homo 4-mer A4).
    hb = pdb.get_structure(v3_offline, "4HHB")
    assert hb.found and hb.data is not None
    assert hb.data.branched_entities == []
    assert hb.data.assemblies[0].oligomeric_state == "Hetero 4-mer"
    assert hb.data.assemblies[0].stoichiometry == ["A2", "B2"]

    # 1IEP: 2 chains in ASU, Monomer in biological assembly 1 -> explicit warning note.
    abl = pdb.get_structure(v3_offline, "1IEP")
    assert abl.found and abl.data is not None
    assert abl.data.assemblies[0].oligomeric_state == "Monomer"
    assert abl.data.assemblies[0].oligomeric_count == 1
    assert abl.note is not None and "asymmetric unit contains 2" in abl.note


def test_extended_pdb_ids_normalise_cleanly(v3_offline: Fetcher) -> None:
    assert pdb.normalise_pdb_id("4hhb") == "4HHB"
    assert pdb.normalise_pdb_id("pdb_00004hhb") == "4HHB"
    assert pdb.normalise_pdb_id("PDB_00004HHB") == "4HHB"
    assert pdb.normalise_pdb_id("pdb_0001abcd") == "pdb_0001abcd"
    assert pdb.normalise_pdb_id("not-a-pdb") is None

    loaded = pdb.get_structure(v3_offline, "pdb_00004hhb")
    assert loaded.found and loaded.data is not None and loaded.data.pdb_id == "4HHB"


def test_batch_residue_mapping_modes_and_validation(v3_offline: Fetcher) -> None:
    # Range mode: BRAF 3OG7 A 595-615 finds V600E + 18 unmodelled residues in one call.
    braf = pdb.map_structure_residues(v3_offline, "3OG7", "A", uniprot_start=595, uniprot_end=615)
    assert braf.found and braf.data is not None
    assert len(braf.data.mappings) == 21
    assert sum(m.observed is False for m in braf.data.mappings) == 18
    diffs = [m for m in braf.data.mappings if m.matches_uniprot is False]
    assert (
        len(diffs) == 1 and diffs[0].uniprot_position == 600 and diffs[0].structure_residue == "E"
    )
    assert (
        braf.note is not None and "unmodelled" in braf.note and "sequence differences" in braf.note
    )

    # Author residues list mode (including insertion code, lowercase, and a missing residue).
    thrombin = pdb.map_structure_residues(
        v3_offline, "1PPB", "H", author_residues=["57", "60a", "195", "999"]
    )
    assert thrombin.found and thrombin.data is not None
    assert [(m.author_residue, m.uniprot_position) for m in thrombin.data.mappings] == [
        ("57", 406),
        ("60A", 410),
        ("195", 568),
    ]
    assert thrombin.data.not_found == ["999"]

    # UniProt positions list mode (modified residues surfaced in batch too).
    pka = pdb.map_structure_residues(v3_offline, "1ATP", "E", uniprot_positions=[198, 339])
    assert pka.found and pka.data is not None
    assert [(m.author_residue, m.modified_residue) for m in pka.data.mappings] == [
        ("197", "TPO"),
        ("338", "SEP"),
    ]
    assert pka.note is not None and "modified residues" in pka.note

    # Validation errors.
    for bad in (
        {"pdb_id": "1PPB", "chain": "H"},
        {"pdb_id": "1PPB", "chain": "H", "author_residues": ["57"], "uniprot_positions": [406]},
        {"pdb_id": "1PPB", "chain": "H", "uniprot_end": 10},
        {"pdb_id": "1PPB", "chain": "H", "uniprot_start": 1, "uniprot_end": 60},
        {"pdb_id": "1PPB", "chain": "H", "author_residues": []},
        {"pdb_id": "1PPB", "chain": "H", "author_residues": ["bad!"]},
    ):
        _, is_error = run_tool(v3_offline, "map_structure_residues", bad)
        assert is_error, bad


def test_search_structures_live_snapshot_and_204_empty(v3_offline: Fetcher) -> None:
    hits = pdb.search_structures(
        v3_offline, uniprot_accession="P00519", ligand_id="STI", method="X-ray", limit=10
    )
    assert hits.found and hits.data is not None
    assert hits.data.structures[0].pdb_id == "3PYY"
    assert "STI" in hits.data.structures[0].ligands
    # Common additives must be excluded from the concise hit ligand list.
    assert not any(lig in pdb.ADDITIVES for h in hits.data.structures for lig in h.ligands)

    # HTTP 204 zero-match search replays offline as found=False.
    empty = pdb.search_structures(
        v3_offline, uniprot_accession="P01116", ligand_id="STI", method="X-ray", limit=5
    )
    assert not empty.found and "matched no structures" in (empty.note or "")

    # Unrecognised method filter says so rather than claiming no structures exist.
    bad_method = pdb.search_structures(v3_offline, uniprot_accession="P00519", method="microED")
    assert not bad_method.found and "not a recognised RCSB method" in (bad_method.note or "")

    # Missing filters raise InvalidInputError.
    with pytest.raises(InvalidInputError, match="at least one filter"):
        pdb.search_structures(v3_offline)


def test_alphafold_domain_pair_pae_real_and_fragment_offset(v3_offline: Fetcher) -> None:
    tp53 = alphafold.get_alphafold_summary(
        v3_offline, "P04637", start=100, end=290, pair_start=325, pair_end=355
    )
    assert tp53.found and tp53.data is not None
    assert tp53.data.window is not None and tp53.data.window.mean_plddt > 90.0
    pae = tp53.data.domain_pair_pae
    assert pae is not None
    assert pae.mean_pae > 15.0 and pae.fraction_under_5a == 0.0
    assert pae.pairs == 2 * (290 - 100 + 1) * (355 - 325 + 1)

    # Synthetic fragment starting at residue 201 verifies offset math.
    mat = [[2.0 if abs(i - j) < 5 else 18.0 for j in range(10)] for i in range(10)]
    summary, partial = alphafold.domain_pair_pae(mat, 201, 201, 202, 209, 210)
    assert summary is not None and not partial
    assert summary.mean_pae == 18.0 and summary.fraction_under_5a == 0.0 and summary.pairs == 8

    # Validation errors.
    with pytest.raises(InvalidInputError, match="pair_end needs a pair_start"):
        alphafold.get_alphafold_summary(v3_offline, "P04637", start=1, end=10, pair_end=20)
    with pytest.raises(InvalidInputError, match="pair_start needs start"):
        alphafold.get_alphafold_summary(v3_offline, "P04637", pair_start=10, pair_end=20)


def test_fetcher_caches_http_204_and_is_thread_safe(tmp_path: Path) -> None:
    calls = 0

    def handle(request: httpx.Request) -> httpx.Response:
        nonlocal calls
        calls += 1
        return httpx.Response(204)

    url = "https://search.rcsb.org/rcsbsearch/v2/query?json=%7B%7D"
    with Fetcher(
        tmp_path, Mode.CACHE_FIRST, httpx.Client(transport=httpx.MockTransport(handle))
    ) as f:
        r1 = f.get_json(url)
        assert r1.status == 204 and r1.body is None and not r1.ok
        assert cache_path(tmp_path, url).exists()
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            futs = [pool.submit(f.get_json, url) for _ in range(8)]
            results = [fut.result() for fut in futs]
        assert all(r.from_cache and r.status == 204 for r in results)
        assert len(f.urls_seen) == 9
    assert calls == 1


def test_mcp_server_exposes_all_11_tools_and_closes_owned_fetcher(
    v3_offline: Fetcher, monkeypatch: pytest.MonkeyPatch
) -> None:
    assert "search_structures" in TOOLS and "map_structure_residues" in TOOLS
    server = build_server(v3_offline)
    listed = asyncio.run(server.list_tools())
    assert [t.name for t in listed] == list(TOOLS)
    result = asyncio.run(
        server.call_tool(
            "map_structure_residues",
            {"pdb_id": "6OIM", "chain": "A", "uniprot_start": 10, "uniprot_end": 15},
        )
    )
    structured = result.structured_content  # type: ignore[union-attr]
    assert structured is not None and structured["found"] is True
    assert len(structured["data"]["mappings"]) == 6

    closed = False
    owned = Fetcher(cache_dir=V3_SNAPSHOT, mode=Mode.OFFLINE)
    orig_close = owned.close

    def track_close() -> None:
        nonlocal closed
        closed = True
        orig_close()

    monkeypatch.setattr(owned, "close", track_close)
    monkeypatch.setattr(Fetcher, "from_env", classmethod(lambda cls: owned))
    srv = build_server()

    async def enter_exit() -> None:
        async with srv._lowlevel_server.lifespan(srv._lowlevel_server):
            pass

    asyncio.run(enter_exit())
    assert closed is True
    # Confirm raw JSON output from run_tool stays valid JSON for new tools.
    text, is_error = run_tool(
        v3_offline,
        "get_alphafold_summary",
        {"accession": "P04637", "start": 100, "end": 120, "pair_start": 325, "pair_end": 345},
    )
    assert not is_error and json.loads(text)["data"]["domain_pair_pae"]["mean_pae"] > 15.0
