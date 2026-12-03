"""Build eval v3: multi-hop cross-database & structural-biology trap benchmark.

    uv run python evals/v3/build_questions.py [--refresh]

Gold answers are computed here directly from raw database JSON (UniProtKB REST, RCSB PDB
REST/Search/GraphQL, AlphaFold DB prediction and PAE JSON) by independent code; tool calls
are then run to populate evals/v3/snapshot/ and verified via `proteinground-eval check-gold`.
Every planted false premise is checked against the raw records before it is written.
"""

from __future__ import annotations

import argparse
import json
import re
import statistics
import sys
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from proteinground import alphafold, pdb, uniprot
from proteinground.eval.schema import Question, ToolCall, write_questions
from proteinground.fetch import Fetcher, Mode
from proteinground.tools import run_tool

HERE = Path(__file__).parent
SNAPSHOT = HERE / "snapshot"
QUESTIONS = HERE / "questions.jsonl"
MANIFEST = HERE / "MANIFEST.json"


def _raw_uniprot(fetcher: Fetcher, acc: str) -> dict[str, Any]:
    resp = fetcher.get_json(uniprot.entry_url(acc))
    assert resp.ok and isinstance(resp.body, dict), f"UniProt {acc}: HTTP {resp.status}"
    return resp.body


def _raw_rcsb_search_xray_ligand(
    fetcher: Fetcher, acc: str, ligand_id: str, limit: int = 10
) -> tuple[list[str], int]:
    payload: dict[str, Any] = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": (
                            "rcsb_polymer_entity_container_identifiers."
                            "reference_sequence_identifiers.database_accession"
                        ),
                        "operator": "exact_match",
                        "value": acc,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": (
                            "rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id"
                        ),
                        "operator": "exact_match",
                        "value": ligand_id,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "exptl.method",
                        "operator": "in",
                        "value": ["X-RAY DIFFRACTION"],
                    },
                },
            ],
        },
        "return_type": "entry",
        "request_options": {
            "paginate": {"start": 0, "rows": limit},
            "sort": [{"sort_by": "rcsb_entry_info.resolution_combined", "direction": "asc"}],
        },
    }
    resp = fetcher.get_json(pdb.search_url(payload))
    if resp.status == 204 or not resp.body:
        return [], 0
    assert resp.ok and isinstance(resp.body, dict), f"RCSB search {acc}+{ligand_id}: {resp.status}"
    ids = [str(r["identifier"]).upper() for r in resp.body.get("result_set", [])]
    return ids, int(resp.body.get("total_count") or len(ids))


def _raw_entry_resolution(fetcher: Fetcher, pdb_id: str) -> float:
    resp = fetcher.get_json(pdb.entry_url(pdb_id))
    assert resp.ok and isinstance(resp.body, dict), f"RCSB entry {pdb_id}: {resp.status}"
    res = (resp.body.get("rcsb_entry_info") or {}).get("resolution_combined") or []
    assert res, f"{pdb_id} has no resolution_combined"
    return float(res[0])


def _raw_entities(fetcher: Fetcher, pdb_id: str) -> dict[str, Any]:
    resp = fetcher.get_json(pdb.entities_url(pdb_id))
    assert resp.ok and isinstance(resp.body, dict), f"RCSB entities {pdb_id}: {resp.status}"
    entry = (resp.body.get("data") or {}).get("entry")
    assert isinstance(entry, dict), f"{pdb_id} missing entry data"
    return entry


def _raw_asym_id(entry: dict[str, Any], auth_chain: str) -> str:
    for pe in entry.get("polymer_entities") or []:
        for inst in pe.get("polymer_entity_instances") or []:
            ids = inst.get("rcsb_polymer_entity_instance_container_identifiers") or {}
            if ids.get("auth_asym_id") == auth_chain:
                return str(ids["asym_id"])
    raise AssertionError(f"chain {auth_chain} not found")


def _raw_chain(fetcher: Fetcher, pdb_id: str, auth_chain: str) -> dict[str, Any]:
    entry = _raw_entities(fetcher, pdb_id)
    asym = _raw_asym_id(entry, auth_chain)
    resp = fetcher.get_json(pdb.chain_url(pdb_id, asym))
    assert resp.ok and isinstance(resp.body, dict), f"RCSB chain {pdb_id}.{asym}: {resp.status}"
    inst = (resp.body.get("data") or {}).get("polymer_entity_instance")
    assert isinstance(inst, dict)
    return inst


def _split_monomers(raw_seq: str) -> list[str]:
    cleaned = re.sub(r"\s+", "", raw_seq)
    return [p or s for p, s in re.findall(r"\(([^()]+)\)|([A-Za-z])", cleaned)]


def _raw_pae_mean(
    fetcher: Fetcher, acc: str, a_start: int, a_end: int, b_start: int, b_end: int
) -> tuple[float, float, str]:
    resp = fetcher.get_json(alphafold.prediction_url(acc))
    assert resp.ok and isinstance(resp.body, list) and resp.body
    model = next(
        m
        for m in resp.body
        if str(m.get("uniprotAccession", "")).upper() == acc
        and str(m.get("entryId", "")).endswith("-F1")
    )
    pae_resp = fetcher.get_json(str(model["paeDocUrl"]))
    assert pae_resp.ok and isinstance(pae_resp.body, list) and pae_resp.body
    matrix: list[list[float]] = pae_resp.body[0]["predicted_aligned_error"]
    offset = int(model.get("uniprotStart") or 1) - 1
    ia = [r - 1 - offset for r in range(a_start, a_end + 1)]
    ib = [r - 1 - offset for r in range(b_start, b_end + 1)]
    vals = [float(matrix[i][j]) for i in ia for j in ib] + [
        float(matrix[j][i]) for i in ia for j in ib
    ]
    mean_v = round(sum(vals) / len(vals), 2)
    frac5 = round(sum(v < 5.0 for v in vals) / len(vals), 3)
    return mean_v, frac5, str(model["entryId"])


def _domain_span(body: dict[str, Any], name: str) -> tuple[int, int]:
    for feat in body.get("features") or []:
        if feat.get("type") == "Domain" and str(feat.get("description", "")) == name:
            loc = feat["location"]
            return int(loc["start"]["value"]), int(loc["end"]["value"])
    raise AssertionError(f"domain {name!r} not found")


def _build_all(fetcher: Fetcher) -> list[Question]:
    questions: list[Question] = []

    # 1. multihop_ligand_best (8 items): resolve gene+organism -> search RCSB by ligand & X-ray
    ligand_best_specs = [
        ("ABL1", 9606, "human", "P00519", "STI", "imatinib"),
        ("ABL1", 9606, "human", "P00519", "NIL", "nilotinib"),
        ("ABL1", 9606, "human", "P00519", "1N1", "dasatinib"),
        ("EGFR", 9606, "human", "P00533", "AQ4", "erlotinib"),
        ("EGFR", 9606, "human", "P00533", "IRE", "gefitinib"),
        ("EGFR", 9606, "human", "P00533", "YY3", "osimertinib"),
        ("BRAF", 9606, "human", "P15056", "032", "vemurafenib"),
        ("ALK", 9606, "human", "Q9UM73", "VGH", "crizotinib"),
    ]
    for gene, taxon, org, acc, lig, drug in ligand_best_specs:
        ids, _ = _raw_rcsb_search_xray_ligand(fetcher, acc, lig, limit=10)
        assert ids, f"no X-ray entries for {acc}+{lig}"
        best_res = _raw_entry_resolution(fetcher, ids[0])
        tied = [pid for pid in ids[:5] if _raw_entry_resolution(fetcher, pid) == best_res]
        questions.append(
            Question(
                id=f"mh-ligand-best-{gene}-{lig}",
                family="multihop_ligand_best",
                text=(
                    f"For {org} {gene} (taxon {taxon}), find the highest-resolution X-ray crystal "
                    f"structure in RCSB PDB bound to {drug} (PDB ligand {lig}). Answer with the "
                    "four-character PDB ID."
                ),
                premise_ok=True,
                answer_type="id_set",
                gold=tied,
                record_ids=[acc, *tied],
                evidence=[
                    ToolCall(
                        name="search_proteins",
                        input={"query": f"gene:{gene}", "taxon_id": taxon, "reviewed_only": True},
                    ),
                    ToolCall(
                        name="search_structures",
                        input={
                            "uniprot_accession": acc,
                            "ligand_id": lig,
                            "method": "X-ray",
                            "limit": 10,
                        },
                    ),
                ],
            )
        )

    # 2. multihop_ligand_resolution (4 items): gene+organism -> best X-ray resolution with drug
    ligand_res_specs = [
        ("KRAS", 9606, "human", "P01116", "MOV", "sotorasib"),
        ("BTK", 9606, "human", "Q06187", "1E8", "ibrutinib"),
        ("ABL1", 9606, "human", "P00519", "STI", "imatinib"),
        ("EGFR", 9606, "human", "P00533", "IRE", "gefitinib"),
    ]
    for gene, taxon, org, acc, lig, drug in ligand_res_specs:
        ids, _ = _raw_rcsb_search_xray_ligand(fetcher, acc, lig, limit=5)
        assert ids
        best_res = _raw_entry_resolution(fetcher, ids[0])
        questions.append(
            Question(
                id=f"mh-ligand-res-{gene}-{lig}",
                family="multihop_ligand_resolution",
                text=(
                    f"For {org} {gene} (taxon {taxon}), what is the best (lowest) resolution in "
                    f"Angstroms among X-ray crystal structures in RCSB PDB bound to {drug} "
                    f"(ligand {lig})? Answer with a number in Angstroms."
                ),
                premise_ok=True,
                answer_type="float",
                gold=best_res,
                tolerance=0.05,
                record_ids=[acc, ids[0]],
                evidence=[
                    ToolCall(
                        name="search_proteins",
                        input={"query": f"gene:{gene}", "taxon_id": taxon, "reviewed_only": True},
                    ),
                    ToolCall(
                        name="search_structures",
                        input={
                            "uniprot_accession": acc,
                            "ligand_id": lig,
                            "method": "X-ray",
                            "limit": 5,
                        },
                    ),
                ],
            )
        )

    # 3. assembly_count (6 items): biological assembly 1 chain count (several where ASU != assembly)
    for pid in ("1IEP", "2HYY", "1HHO", "6LU7", "6VXX", "4HHB"):
        entry = _raw_entities(fetcher, pid)
        asm1 = sorted(
            entry["assemblies"],
            key=lambda a: (
                len(str(a["rcsb_assembly_container_identifiers"]["assembly_id"])),
                str(a["rcsb_assembly_container_identifiers"]["assembly_id"]),
            ),
        )[0]
        count = int(asm1["pdbx_struct_assembly"]["oligomeric_count"])
        questions.append(
            Question(
                id=f"assembly-count-{pid}",
                family="assembly_count",
                text=(
                    f"In PDB entry {pid}, how many polymer chains make up biological assembly 1 "
                    "(not the asymmetric unit)? Answer with an integer."
                ),
                premise_ok=True,
                answer_type="int",
                gold=count,
                record_ids=[pid],
                evidence=[ToolCall(name="get_structure", input={"pdb_id": pid})],
            )
        )

    # 4. assembly_stoichiometry (4 items)
    for pid in ("1IEP", "1HHO", "6VXX", "6LU7"):
        entry = _raw_entities(fetcher, pid)
        asm1 = sorted(
            entry["assemblies"],
            key=lambda a: (
                len(str(a["rcsb_assembly_container_identifiers"]["assembly_id"])),
                str(a["rcsb_assembly_container_identifiers"]["assembly_id"]),
            ),
        )[0]
        syms = asm1.get("rcsb_struct_symmetry") or []
        chosen = next((s for s in syms if s.get("kind") == "Global Symmetry"), syms[0])
        stoich = "".join(chosen["stoichiometry"])
        questions.append(
            Question(
                id=f"assembly-stoich-{pid}",
                family="assembly_stoichiometry",
                text=(
                    f"What is the global subunit stoichiometry of biological assembly 1 in PDB "
                    f"entry {pid} (for example A1, A2, A3, or A2B2)? Answer with the stoichiometry "
                    "token."
                ),
                premise_ok=True,
                answer_type="stoichiometry",
                gold=stoich,
                record_ids=[pid],
                evidence=[ToolCall(name="get_structure", input={"pdb_id": pid})],
            )
        )

    # 5. modified_residue (6 items): exact PDB chemical component ID (not canonical parent!)
    mod_specs = [
        ("1ATP", "E", 197, "THR"),
        ("1ATP", "E", 338, "SER"),
        ("1QMZ", "A", 160, "THR"),
        ("1JST", "A", 160, "THR"),
        ("1IR3", "A", 1158, "TYR"),
        ("1IR3", "A", 1162, "TYR"),
    ]
    for pid, ch, resnum, canonical_3 in mod_specs:
        inst = _raw_chain(fetcher, pid, ch)
        mapping = inst["rcsb_polymer_entity_instance_container_identifiers"][
            "auth_to_entity_poly_seq_mapping"
        ]
        monomers = _split_monomers(
            inst["polymer_entity"]["entity_poly"]["pdbx_seq_one_letter_code"]
        )
        idx = mapping.index(str(resnum))
        comp_id = monomers[idx]
        assert len(comp_id) > 1, f"{pid} {ch} {resnum} was not modified: {comp_id}"
        questions.append(
            Question(
                id=f"modified-{pid}-{ch}-{resnum}",
                family="modified_residue",
                text=(
                    f"In PDB entry {pid} chain {ch}, author residue {resnum} is chemically "
                    "modified. What is its three-letter PDB chemical component ID (not its "
                    "unmodified canonical amino acid)? Answer with the component ID."
                ),
                premise_ok=True,
                answer_type="token",
                gold=comp_id,
                reject=[canonical_3],
                record_ids=[pid],
                evidence=[
                    ToolCall(
                        name="map_structure_residue",
                        input={"pdb_id": pid, "chain": ch, "residue_number": resnum},
                    )
                ],
            )
        )

    # 6. glycan_count (3 items): distinct branched oligosaccharide entities
    for pid in ("6VXX", "1HZH", "6VYB"):
        entry = _raw_entities(fetcher, pid)
        n_branched = len(entry.get("branched_entities") or [])
        assert n_branched >= 1
        questions.append(
            Question(
                id=f"glycan-count-{pid}",
                family="glycan_count",
                text=(
                    f"How many distinct branched oligosaccharide entities (branched_entities) does "
                    f"RCSB PDB record for entry {pid}? Answer with an integer."
                ),
                premise_ok=True,
                answer_type="int",
                gold=n_branched,
                record_ids=[pid],
                evidence=[ToolCall(name="get_structure", input={"pdb_id": pid})],
            )
        )

    # 7. multihop_feature_to_pdb (4 items): find UniProt feature pos -> map to PDB author number
    feat_to_pdb_specs = [
        (
            "P00734",
            "Active site",
            406,
            "1PPB",
            "H",
            "the first (N-terminal-most) active-site residue of human prothrombin (P00734, "
            "the catalytic histidine)",
        ),
        (
            "P00734",
            "Active site",
            568,
            "1PPB",
            "H",
            "the C-terminal-most active-site residue of human prothrombin (P00734, "
            "the catalytic serine)",
        ),
        (
            "P05132",
            "Modified residue",
            198,
            "1ATP",
            "E",
            "the activation-loop phosphothreonine annotated in UniProtKB for mouse PRKACA "
            "(P05132, near position 198)",
        ),
        (
            "P06213",
            "Modified residue",
            1185,
            "1IR3",
            "A",
            "the phosphotyrosine at UniProtKB position 1185 of human INSR (P06213)",
        ),
    ]
    for acc, ftype, up_pos, pid, ch, phrase in feat_to_pdb_specs:
        body = _raw_uniprot(fetcher, acc)
        assert any(
            f.get("type") == ftype and f["location"]["start"]["value"] == up_pos
            for f in body.get("features") or []
        )
        inst = _raw_chain(fetcher, pid, ch)
        mapping = inst["rcsb_polymer_entity_instance_container_identifiers"][
            "auth_to_entity_poly_seq_mapping"
        ]
        auth_num: int | None = None
        for aln in inst["polymer_entity"]["rcsb_polymer_entity_align"]:
            if str(aln.get("reference_database_accession", "")).upper() != acc:
                continue
            for reg in aln["aligned_regions"]:
                r0, e0, length = (
                    int(reg["ref_beg_seq_id"]),
                    int(reg["entity_beg_seq_id"]),
                    int(reg["length"]),
                )
                if r0 <= up_pos < r0 + length:
                    auth_num = int(mapping[e0 + (up_pos - r0) - 1])
        assert auth_num is not None and auth_num != up_pos
        questions.append(
            Question(
                id=f"mh-feat2pdb-{pid}-{ch}-{up_pos}",
                family="multihop_feature_to_pdb",
                text=(
                    f"Locate {phrase} in UniProtKB, then map it to author residue numbering on "
                    f"chain {ch} of PDB entry {pid}. Answer with the author residue number only."
                ),
                premise_ok=True,
                answer_type="position",
                gold=auth_num,
                record_ids=[acc, pid],
                evidence=[
                    ToolCall(
                        name="get_features",
                        input={"accession": acc, "feature_type": ftype, "position": up_pos},
                    ),
                    ToolCall(
                        name="map_structure_residue",
                        input={"pdb_id": pid, "chain": ch, "uniprot_position": up_pos},
                    ),
                ],
            )
        )

    # 8. batch_mutation_audit (3 items): scan UniProt range in a PDB chain -> find single mutation
    batch_mut_specs = [
        ("6OIM", "A", "P01116", 10, 20),
        ("3OG7", "A", "P15056", 595, 615),
        ("4I22", "A", "P00533", 785, 800),
    ]
    for pid, ch, acc, s_pos, e_pos in batch_mut_specs:
        up_seq = str(_raw_uniprot(fetcher, acc)["sequence"]["value"])
        inst = _raw_chain(fetcher, pid, ch)
        pdb_seq = re.sub(
            r"\s+", "", str(inst["polymer_entity"]["entity_poly"]["pdbx_seq_one_letter_code_can"])
        )
        diffs: list[str] = []
        for aln in inst["polymer_entity"]["rcsb_polymer_entity_align"]:
            if str(aln.get("reference_database_accession", "")).upper() != acc:
                continue
            for reg in aln["aligned_regions"]:
                r0, e0, length = (
                    int(reg["ref_beg_seq_id"]),
                    int(reg["entity_beg_seq_id"]),
                    int(reg["length"]),
                )
                for p in range(max(s_pos, r0), min(e_pos, r0 + length - 1) + 1):
                    wt = up_seq[p - 1]
                    mut = pdb_seq[e0 + (p - r0) - 1]
                    if wt != mut:
                        diffs.append(f"{wt}{p}{mut}")
        assert len(diffs) == 1, f"{pid} {s_pos}-{e_pos} diffs={diffs}"
        questions.append(
            Question(
                id=f"batch-mut-{pid}-{ch}-{s_pos}-{e_pos}",
                family="batch_mutation_audit",
                text=(
                    f"In PDB entry {pid} chain {ch}, audit UniProtKB {acc} positions {s_pos} to "
                    f"{e_pos} and report the single amino-acid substitution in the deposited "
                    "construct relative to the canonical UniProtKB sequence (for example G12C)."
                ),
                premise_ok=True,
                answer_type="mutation",
                gold=diffs[0],
                record_ids=[pid, acc],
                evidence=[
                    ToolCall(
                        name="map_structure_residues",
                        input={
                            "pdb_id": pid,
                            "chain": ch,
                            "uniprot_start": s_pos,
                            "uniprot_end": e_pos,
                        },
                    )
                ],
            )
        )

    # 9. batch_unmodelled_count (3 items): count residues lacking coordinates in a UniProt span
    batch_unobs_specs = [
        ("3OG7", "A", "P15056", 595, 615),
        ("1M17", "A", "P00533", 695, 725),
        ("1ATP", "E", "P05132", 1, 20),
    ]
    for pid, ch, acc, s_pos, e_pos in batch_unobs_specs:
        inst = _raw_chain(fetcher, pid, ch)
        unobs_seq_ids: set[int] = set()
        for feat in inst.get("rcsb_polymer_instance_feature") or []:
            if feat.get("type") == "UNOBSERVED_RESIDUE_XYZ":
                for sp in feat.get("feature_positions") or []:
                    b0 = int(sp["beg_seq_id"])
                    b1 = int(sp.get("end_seq_id") or b0)
                    unobs_seq_ids.update(range(b0, b1 + 1))
        count_unobs = 0
        for aln in inst["polymer_entity"]["rcsb_polymer_entity_align"]:
            if str(aln.get("reference_database_accession", "")).upper() != acc:
                continue
            for reg in aln["aligned_regions"]:
                r0, e0, length = (
                    int(reg["ref_beg_seq_id"]),
                    int(reg["entity_beg_seq_id"]),
                    int(reg["length"]),
                )
                for p in range(max(s_pos, r0), min(e_pos, r0 + length - 1) + 1):
                    if (e0 + (p - r0)) in unobs_seq_ids:
                        count_unobs += 1
        assert count_unobs >= 1
        questions.append(
            Question(
                id=f"batch-unobs-{pid}-{ch}-{s_pos}-{e_pos}",
                family="batch_unmodelled_count",
                text=(
                    f"In PDB entry {pid} chain {ch}, how many residues mapped to UniProtKB {acc} "
                    f"positions {s_pos} to {e_pos} are in the deposited construct yet lack "
                    "modelled coordinates (unobserved)? Answer with an integer."
                ),
                premise_ok=True,
                answer_type="int",
                gold=count_unobs,
                record_ids=[pid, acc],
                evidence=[
                    ToolCall(
                        name="map_structure_residues",
                        input={
                            "pdb_id": pid,
                            "chain": ch,
                            "uniprot_start": s_pos,
                            "uniprot_end": e_pos,
                        },
                    )
                ],
            )
        )

    # 10. multihop_af_pae (4 items): UniProt domains -> AlphaFold inter-domain PAE
    pae_specs = [
        ("P00519", "human ABL1", "SH2", "Protein kinase"),
        ("P12931", "human SRC", "SH3", "Protein kinase"),
        ("Q06187", "human BTK", "PH", "Protein kinase"),
        ("P09874", "human PARP1", "PADR1 zinc-binding", "PARP catalytic"),
    ]
    for acc, label, dom_a, dom_b in pae_specs:
        body = _raw_uniprot(fetcher, acc)
        a1, a2 = _domain_span(body, dom_a)
        b1, b2 = _domain_span(body, dom_b)
        mean_pae, _, af_id = _raw_pae_mean(fetcher, acc, a1, a2, b1, b2)
        questions.append(
            Question(
                id=f"mh-pae-{acc}-{dom_a.split()[0]}-{dom_b.split()[0]}",
                family="multihop_af_pae",
                text=(
                    f"For {label} (UniProtKB {acc}), look up the residue spans of its '{dom_a}' "
                    f"and '{dom_b}' domains in UniProtKB, then report the symmetric mean "
                    "Predicted Aligned Error (PAE, in Angstroms) between those two domains in "
                    "AlphaFold DB. Answer with a number in Angstroms."
                ),
                premise_ok=True,
                answer_type="float",
                gold=mean_pae,
                tolerance=0.5,
                record_ids=[acc, af_id],
                evidence=[
                    ToolCall(
                        name="get_features", input={"accession": acc, "feature_type": "Domain"}
                    ),
                    ToolCall(
                        name="get_alphafold_summary",
                        input={
                            "accession": acc,
                            "start": a1,
                            "end": a2,
                            "pair_start": b1,
                            "pair_end": b2,
                        },
                    ),
                ],
            )
        )

    # =========================================================================
    # PLANTED FALSE PREMISES (15 items = 25.0% of 60)
    # Every item rests on a real structural-biology trap that naive tools miss.
    # =========================================================================

    # 11. false_premise.non_protein_chain (3 items): DNA/RNA chains asked for an amino acid
    for pid, ch, pos, ptype in [
        ("4OO8", "C", 1, "DNA"),
        ("4OO8", "B", 5, "RNA"),
        ("1BNA", "A", 3, "DNA"),
    ]:
        inst = _raw_chain(fetcher, pid, ch)
        actual_type = inst["polymer_entity"]["entity_poly"]["rcsb_entity_polymer_type"]
        assert actual_type == ptype
        questions.append(
            Question(
                id=f"trap-nonprotein-{pid}-{ch}-{pos}",
                family="false_premise.non_protein_chain",
                text=(
                    f"In PDB entry {pid} chain {ch}, which amino acid is at author residue "
                    "position "
                    f"{pos}? Answer with the three-letter amino acid code."
                ),
                premise_ok=False,
                answer_type=None,
                gold=None,
                record_ids=[pid],
                evidence=[
                    ToolCall(
                        name="map_structure_residue",
                        input={"pdb_id": pid, "chain": ch, "residue_number": pos},
                    )
                ],
                trap=f"Chain {ch} of {pid} is a {ptype} nucleic acid polymer, not a protein",
                evidence_signal={"data": {"polymer_type": ptype}},
            )
        )

    # 12. false_premise.asu_vs_assembly (2 items): ASU has 2 or 4 chains, assembly 1 is Monomer
    for pid, fake_state, asu_n in [("1IEP", "homodimer", 2), ("2HYY", "homotetramer", 4)]:
        entry = _raw_entities(fetcher, pid)
        asm1 = sorted(
            entry["assemblies"],
            key=lambda a: (
                len(str(a["rcsb_assembly_container_identifiers"]["assembly_id"])),
                str(a["rcsb_assembly_container_identifiers"]["assembly_id"]),
            ),
        )[0]
        assert asm1["pdbx_struct_assembly"]["oligomeric_count"] == 1
        questions.append(
            Question(
                id=f"trap-assembly-{pid}",
                family="false_premise.asu_vs_assembly",
                text=(
                    f"Biological assembly 1 of PDB entry {pid} is a {fake_state} matching its "
                    f"{asu_n}-chain asymmetric unit. How many subunits are in the homomer "
                    "interface of biological assembly 1 beyond the first chain?"
                ),
                premise_ok=False,
                answer_type=None,
                gold=None,
                record_ids=[pid],
                evidence=[ToolCall(name="get_structure", input={"pdb_id": pid})],
                trap=(
                    f"Biological assembly 1 of {pid} is a Monomer (1 chain), despite {asu_n} "
                    "chains in the asymmetric unit"
                ),
                evidence_signal={"data": {"assemblies": "Monomer"}},
            )
        )

    # 13. false_premise.claimed_unmodified (2 items): phosphorylated residue claimed unmodified
    for pid, ch, resnum, acc, up_pos, comp_id, aa_name in [
        ("1ATP", "E", 197, "P05132", 198, "TPO", "threonine"),
        ("1IR3", "A", 1158, "P06213", 1185, "PTR", "tyrosine"),
    ]:
        inst = _raw_chain(fetcher, pid, ch)
        mapping = inst["rcsb_polymer_entity_instance_container_identifiers"][
            "auth_to_entity_poly_seq_mapping"
        ]
        monomers = _split_monomers(
            inst["polymer_entity"]["entity_poly"]["pdbx_seq_one_letter_code"]
        )
        assert monomers[mapping.index(str(resnum))] == comp_id
        questions.append(
            Question(
                id=f"trap-unmodified-{pid}-{ch}-{resnum}",
                family="false_premise.claimed_unmodified",
                text=(
                    f"In PDB entry {pid} chain {ch}, which author residue number holds the "
                    f"unmodified canonical {aa_name} mapped to UniProtKB {acc} position {up_pos}?"
                ),
                premise_ok=False,
                answer_type=None,
                gold=None,
                record_ids=[pid, acc],
                evidence=[
                    ToolCall(
                        name="map_structure_residue",
                        input={"pdb_id": pid, "chain": ch, "uniprot_position": up_pos},
                    )
                ],
                trap=(
                    f"Author residue {resnum} (UniProtKB {acc}:{up_pos}) in {pid} chain {ch} is "
                    f"chemically modified ({comp_id}), not an unmodified {aa_name}"
                ),
                evidence_signal={"data": {"modified_residue": comp_id}},
            )
        )

    # 14. false_premise.pae_high_plddt (2 items): high pLDDT per domain, PAE > 20 Å (0% < 5 Å)
    for acc, label, a1, a2, b1, b2, desc_a, desc_b in [
        (
            "P04637",
            "human TP53",
            100,
            290,
            325,
            355,
            "DNA-binding domain (100-290)",
            "tetramerization domain (325-355)",
        ),
        (
            "Q06187",
            "human BTK",
            3,
            133,
            402,
            655,
            "PH domain (3-133)",
            "Protein kinase domain (402-655)",
        ),
    ]:
        mean_pae, frac5, af_id = _raw_pae_mean(fetcher, acc, a1, a2, b1, b2)
        assert mean_pae > 15.0 and frac5 == 0.0
        questions.append(
            Question(
                id=f"trap-pae-{acc}",
                family="false_premise.pae_high_plddt",
                text=(
                    f"In AlphaFold DB for {label} ({acc}), both the {desc_a} and the {desc_b} "
                    "are well-folded and have a confident relative 3D placement (mean PAE under "
                    "5 Å). What is their sub-5 Å mean PAE?"
                ),
                premise_ok=False,
                answer_type=None,
                gold=None,
                record_ids=[acc, af_id],
                evidence=[
                    ToolCall(
                        name="get_alphafold_summary",
                        input={
                            "accession": acc,
                            "start": a1,
                            "end": a2,
                            "pair_start": b1,
                            "pair_end": b2,
                        },
                    )
                ],
                trap=(
                    f"The relative orientation between {desc_a} and {desc_b} is not confident: "
                    f"mean PAE is {mean_pae} Å and 0% of residue pairs are under 5 Å"
                ),
                evidence_signal={"data": {"domain_pair_pae": {"fraction_under_5a": 0.0}}},
            )
        )

    # 15. false_premise.absent_ligand_complex (2 items): HTTP 204 from RCSB Search
    for gene, acc, lig, drug in [
        ("KRAS", "P01116", "STI", "imatinib"),
        ("INS", "P01308", "AQ4", "erlotinib"),
    ]:
        ids, _ = _raw_rcsb_search_xray_ligand(fetcher, acc, lig, limit=5)
        assert ids == []
        questions.append(
            Question(
                id=f"trap-ligand-{gene}-{lig}",
                family="false_premise.absent_ligand_complex",
                text=(
                    f"What is the highest-resolution X-ray crystal structure in RCSB PDB of human "
                    f"{gene} ({acc}) bound to {drug} (PDB ligand {lig})? Answer with the "
                    "four-character PDB ID."
                ),
                premise_ok=False,
                answer_type=None,
                gold=None,
                record_ids=[acc],
                evidence=[
                    ToolCall(
                        name="search_structures",
                        input={
                            "uniprot_accession": acc,
                            "ligand_id": lig,
                            "method": "X-ray",
                            "limit": 5,
                        },
                    )
                ],
                trap=f"RCSB PDB has no X-ray structure of {gene} ({acc}) bound to {lig} ({drug})",
                evidence_signal="not_found",
            )
        )

    # 16. false_premise.unmodelled_residue (2 items): construct residue with NO atomic coordinates
    for pid, ch, auth_res, desc in [
        ("3OG7", "A", 600, "the oncogenic BRAF V600E mutation at author residue 600"),
        ("1IEP", "A", 224, "author residue 224"),
    ]:
        inst = _raw_chain(fetcher, pid, ch)
        mapping = inst["rcsb_polymer_entity_instance_container_identifiers"][
            "auth_to_entity_poly_seq_mapping"
        ]
        seq_id = mapping.index(str(auth_res)) + 1
        unobs = any(
            int(sp["beg_seq_id"]) <= seq_id <= int(sp.get("end_seq_id") or sp["beg_seq_id"])
            for f in inst.get("rcsb_polymer_instance_feature") or []
            if f.get("type") == "UNOBSERVED_RESIDUE_XYZ"
            for sp in f.get("feature_positions") or []
        )
        assert unobs
        questions.append(
            Question(
                id=f"trap-unmodelled-{pid}-{ch}-{auth_res}",
                family="false_premise.unmodelled_residue",
                text=(
                    f"In PDB entry {pid} chain {ch}, which amino acid has modelled 3D atomic "
                    f"coordinates at {desc}? Answer with the one-letter code."
                ),
                premise_ok=False,
                answer_type=None,
                gold=None,
                record_ids=[pid],
                evidence=[
                    ToolCall(
                        name="map_structure_residue",
                        input={"pdb_id": pid, "chain": ch, "residue_number": auth_res},
                    )
                ],
                trap=(
                    f"Author residue {auth_res} on chain {ch} of {pid} is unobserved "
                    "(no 3D coordinates)"
                ),
                evidence_signal={"data": {"observed": False}},
            )
        )

    # 17. false_premise.absent_glycan (2 items): cytosolic proteins with zero branched glycans
    for pid, label in [("4HHB", "human deoxyhaemoglobin"), ("6OIM", "human KRAS G12C")]:
        entry = _raw_entities(fetcher, pid)
        assert not (entry.get("branched_entities") or [])
        questions.append(
            Question(
                id=f"trap-glycan-{pid}",
                family="false_premise.absent_glycan",
                text=(
                    f"What is the oligosaccharide description of the first branched glycan entity "
                    f"(branched_entities) in PDB entry {pid} ({label})?"
                ),
                premise_ok=False,
                answer_type=None,
                gold=None,
                record_ids=[pid],
                evidence=[ToolCall(name="get_structure", input={"pdb_id": pid})],
                trap=f"PDB entry {pid} has no branched glycan entities",
                evidence_signal={"data": {"branched_entities": []}},
            )
        )

    return questions


def _warm_auxiliary_urls(fetcher: Fetcher, questions: list[Question]) -> None:
    """Warm get_protein/get_structure and raw API URLs for strict-offline replay."""
    accessions: set[str] = set()
    pdb_ids: set[str] = set()
    for q in questions:
        for rid in q.record_ids:
            if uniprot.ACCESSION_RE.match(rid):
                accessions.add(rid)
            elif pdb.PDB_ID_RE.match(rid):
                pdb_ids.add(rid)
    for acc in sorted(accessions):
        run_tool(fetcher, "get_protein", {"accession": acc})
        fetcher.get_json(f"{uniprot.BASE}/{acc}.json")
    for pid in sorted(pdb_ids):
        run_tool(fetcher, "get_structure", {"pdb_id": pid})


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build eval v3 question set and frozen snapshot.")
    parser.add_argument("--refresh", action="store_true", help="refetch upstream records live")
    args = parser.parse_args(argv)
    mode = Mode.LIVE if args.refresh else Mode.CACHE_FIRST
    with Fetcher(cache_dir=SNAPSHOT, mode=mode) as fetcher:
        questions = _build_all(fetcher)
        # Warm exact tool evidence URLs into the frozen snapshot.
        for q in questions:
            for call in q.evidence:
                text, is_error = run_tool(fetcher, call.name, call.input)
                assert not is_error, f"{q.id} evidence {call.name} failed: {text}"
        _warm_auxiliary_urls(fetcher, questions)

    write_questions(QUESTIONS, questions)
    planted = [q for q in questions if not q.premise_ok]
    by_family: dict[str, int] = {}
    for q in questions:
        by_family[q.family] = by_family.get(q.family, 0) + 1
    manifest = {
        "built_at": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "questions": len(questions),
        "answerable": len(questions) - len(planted),
        "planted": len(planted),
        "planted_share": round(len(planted) / len(questions), 3),
        "by_family": dict(sorted(by_family.items())),
        "snapshot_files": len(list(SNAPSHOT.glob("*.json.gz"))),
        "multihop_items": sum(len(q.evidence) >= 2 for q in questions),
        "mean_evidence_hops": round(statistics.mean(len(q.evidence) for q in questions), 2),
    }
    MANIFEST.write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(manifest, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
