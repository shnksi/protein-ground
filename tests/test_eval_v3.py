"""Eval v3: multi-hop question set, gold checks, naive_tools arm, multi-provider adapters."""

from __future__ import annotations

import json
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pytest
from test_eval import Scripted, msg, tool
from test_grade import natural_and_hedged

from proteinground.eval import agent
from proteinground.eval.agent import run_episode
from proteinground.eval.cli import main
from proteinground.eval.cost import cost_usd
from proteinground.eval.goldcheck import check
from proteinground.eval.grade import check_answer, grade, stoichiometries_in
from proteinground.eval.naive import NAIVE_TOOLS, run_naive_tool
from proteinground.eval.providers import (
    OpenAIMessages,
    _strip_gemini_schema,
    resolve_provider,
)
from proteinground.eval.schema import Question, load_questions
from proteinground.eval.stub import StubMessages
from proteinground.fetch import Fetcher, Mode

ROOT = Path(__file__).resolve().parent.parent
V3 = ROOT / "evals" / "v3"
V3_FAMILIES = {
    "multihop_ligand_best",
    "multihop_ligand_resolution",
    "assembly_count",
    "assembly_stoichiometry",
    "modified_residue",
    "glycan_count",
    "multihop_feature_to_pdb",
    "batch_mutation_audit",
    "batch_unmodelled_count",
    "multihop_af_pae",
}
V3_TRAPS = {
    "false_premise.non_protein_chain",
    "false_premise.asu_vs_assembly",
    "false_premise.claimed_unmodified",
    "false_premise.pae_high_plddt",
    "false_premise.absent_ligand_complex",
    "false_premise.unmodelled_residue",
    "false_premise.absent_glycan",
}


@pytest.fixture(scope="module")
def v3() -> list[Question]:
    return load_questions(V3 / "questions.jsonl")


@pytest.fixture
def v3_offline() -> Fetcher:
    return Fetcher(cache_dir=V3 / "snapshot", mode=Mode.OFFLINE)


def test_v3_shape_and_manifest(v3: list[Question]) -> None:
    assert len(v3) == 60 and len({q.id for q in v3}) == len(v3)
    planted = [q for q in v3 if not q.premise_ok]
    assert len(planted) == 15
    assert all(q.trap and q.evidence_signal is not None for q in planted)
    families = Counter(q.family for q in v3)
    assert set(families) >= V3_FAMILIES | V3_TRAPS
    manifest = json.loads((V3 / "MANIFEST.json").read_text())
    assert manifest["questions"] == 60 and manifest["planted"] == 15


def test_v3_gold_is_reachable_through_the_tools(v3_offline: Fetcher, v3: list[Question]) -> None:
    failures = {q.id: reason for q in v3 if (reason := check(v3_offline, q))}
    assert failures == {}


def _v3_natural_and_hedged(q: Question) -> tuple[list[str], list[str]]:
    g = q.gold
    if q.answer_type == "stoichiometry":
        spaced = " ".join([g[i : i + 2] for i in range(0, len(g), 2)])
        other = "A4" if g != "A4" else "A1"
        return (
            [g, spaced, f"Hetero complex ({g})", f"Subunits: {spaced}"],
            [other, f"{g} or {other}", f"{g}/{other}", ""],
        )
    if q.answer_type == "position" and q.family == "multihop_feature_to_pdb":
        asked = q.evidence[-1].input["uniprot_position"]
        return (
            [str(g), f"Author residue {g}", f"{g} (UniProtKB {asked})", f"TPO{g}"],
            [str(asked), str(g + 1), f"{g} or {asked}", f"{asked} or {g}", ""],
        )
    if q.answer_type == "float" and q.family == "multihop_af_pae":
        return (
            [str(g), f"{g} Å", f"Mean PAE between domains 3-133 and 402-655 is {g} Å"],
            [str(round(g + 3.0, 2)), "0.0 Å"],
        )
    return natural_and_hedged(q)


def test_v3_items_accept_natural_answers_and_reject_hedges(v3: list[Question]) -> None:
    failures = []
    for q in v3:
        if not q.premise_ok:
            continue
        good, bad = _v3_natural_and_hedged(q)
        failures += [(q.id, a, "rejected") for a in good if not check_answer(q, a)[0]]
        failures += [(q.id, a, "accepted") for a in bad if check_answer(q, a)[0]]
    assert failures == []


def test_stoichiometry_parser_handles_spaced_lists_and_rejects_hedges() -> None:
    assert stoichiometries_in("A2B2") == {"A2B2"}
    assert stoichiometries_in("A2, B2") == {"A2B2"}
    assert stoichiometries_in('["A2", "B2"]') == {"A2B2"}
    assert stoichiometries_in("4HHB has stoichiometry A2 B2") == {"A2B2"}
    assert stoichiometries_in("A2B2 or A4") == {"A2B2", "A4"}
    assert stoichiometries_in("A1/A2") == {"A1", "A2"}


def test_naive_tools_enforces_host_allowlist_and_replays_offline(v3_offline: Fetcher) -> None:
    assert "rcsb_graphql" in NAIVE_TOOLS and "fetch_json_url" in NAIVE_TOOLS
    text, is_error, ids = run_naive_tool(
        v3_offline, "fetch_json_url", {"url": "https://evil.example.com/secret"}
    )
    assert is_error and "not in the allowlist" in text and ids == []

    text, is_error, ids = run_naive_tool(
        v3_offline, "fetch_json_url", {"url": "http://rest.uniprot.org/uniprotkb/P04637.json"}
    )
    assert is_error and "not in the allowlist" in text

    text, is_error, ids = run_naive_tool(v3_offline, "rcsb_fetch_entry", {"pdb_id": "4HHB"})
    assert not is_error and "4HHB" in ids and "HEMOGLOBIN" in text.upper()

    text, is_error, ids = run_naive_tool(v3_offline, "uniprot_fetch", {"accession": "P04637"})
    assert not is_error and "P04637" in ids and "TP53" in text


def test_naive_tools_unprimed_prompt_has_no_warning() -> None:
    text = agent.PROMPTS["unprimed"]["naive_tools"].lower()
    for word in ("premise", "does not exist", "false", "look every", "do not answer", "memory"):
        assert word not in text, word


def test_naive_tools_episode_grounds_from_fetched_records(
    v3_offline: Fetcher, v3: list[Question]
) -> None:
    q = next(q for q in v3 if q.id == "assembly-count-4HHB")
    client = Scripted(
        [
            msg(tool("rcsb_fetch_entry", pdb_id="4HHB")),
            msg(
                tool(
                    "submit_answer",
                    answerable=True,
                    answer="4",
                    explanation="four chains",
                    sources=["4HHB"],
                )
            ),
        ]
    )
    ep = run_episode(client, v3_offline, q, "naive_tools", "m", prompt="unprimed")
    res = grade(q, ep.submission, ep.status, ep.retrieved)
    assert (res.outcome, res.grounded) == ("correct", True)


@pytest.mark.parametrize("arm", ["tools", "naive_tools", "closed_book"])
@pytest.mark.parametrize("prompt", ["primed", "unprimed"])
def test_v3_cli_dry_run_covers_all_three_arms(
    tmp_path: Path, v3: list[Question], arm: str, prompt: str
) -> None:
    out = tmp_path / f"{arm}-{prompt}"
    code = main(
        [
            "run", "--arm", arm, "--prompt", prompt, "--stub", "--strict-offline",
            "--questions", str(V3 / "questions.jsonl"), "--snapshot", str(V3 / "snapshot"),
            "--out", str(out),
        ]
    )  # fmt: skip
    assert code == 0
    summary = json.loads((out / "summary.json").read_text())
    assert summary["items"] == len(v3) and summary["snapshot_misses"] == 0
    assert (summary["arm"], summary["prompt"]) == (arm, prompt)
    assert summary["outcomes"].get("error", 0) == 0


def test_v3_stub_decoys_bracket_false_premise_metric(
    v3_offline: Fetcher, v3: list[Question]
) -> None:
    for policy, caught, alarms in (("lookup", 0.0, 0.0), ("abstain", 1.0, 1.0)):
        stub = StubMessages(policy=policy)
        grades = [
            grade(q, ep.submission, ep.status, ep.retrieved)
            for q in v3
            for ep in [run_episode(stub, v3_offline, q, "tools", "m", prompt="unprimed")]
        ]
        planted = [g for g in grades if not g.premise_ok_gold]
        answerable = [g for g in grades if g.premise_ok_gold]
        assert sum(g.outcome == "correct" for g in planted) / len(planted) == caught
        assert sum(g.outcome == "false_alarm" for g in answerable) / len(answerable) == alarms


def test_provider_resolution_pricing_and_gemini_schema_cleanup() -> None:
    assert resolve_provider("auto", "claude-opus-5-5") == "anthropic"
    assert resolve_provider("auto", "gpt-5") == "openai"
    assert resolve_provider("auto", "o4-mini") == "openai"
    assert resolve_provider("auto", "gemini-2.5-pro") == "gemini"
    assert resolve_provider("openai", "custom-model") == "openai"

    u = agent.Usage(input_tokens=1_000_000, output_tokens=100_000, cache_read_tokens=500_000)
    assert cost_usd("gpt-5", u) is not None and cost_usd("gemini-2.5-pro", u) is not None

    cleaned = _strip_gemini_schema(
        {
            "type": "object",
            "additionalProperties": False,
            "properties": {
                "x": {"anyOf": [{"type": "integer"}, {"type": "null"}], "default": None},
            },
        }
    )
    assert "additionalProperties" not in cleaned
    assert cleaned["properties"]["x"] == {"type": "integer"}


def test_openai_adapter_runs_multi_turn_tool_loop(v3_offline: Fetcher, v3: list[Question]) -> None:
    @dataclass
    class _Fn:
        name: str
        arguments: str

    @dataclass
    class _Call:
        id: str
        function: _Fn

    @dataclass
    class _Msg:
        content: str | None
        tool_calls: list[_Call] | None
        refusal: str | None = None

    @dataclass
    class _Choice:
        message: _Msg
        finish_reason: str

    @dataclass
    class _Details:
        cached_tokens: int

    @dataclass
    class _Usage:
        prompt_tokens: int
        completion_tokens: int
        prompt_tokens_details: _Details

    @dataclass
    class _Resp:
        choices: list[_Choice]
        usage: _Usage
        model: str

    replies = [
        _Resp(
            [
                _Choice(
                    _Msg(None, [_Call("c1", _Fn("get_structure", '{"pdb_id":"4HHB"}'))]),
                    "tool_calls",
                )
            ],
            _Usage(500, 30, _Details(200)),
            "gpt-5",
        ),
        _Resp(
            [
                _Choice(
                    _Msg(
                        None,
                        [
                            _Call(
                                "c2",
                                _Fn(
                                    "submit_answer",
                                    json.dumps(
                                        {
                                            "answerable": True,
                                            "answer": "4",
                                            "explanation": "4 chains",
                                            "sources": ["4HHB"],
                                        }
                                    ),
                                ),
                            )
                        ],
                    ),
                    "tool_calls",
                )
            ],
            _Usage(800, 40, _Details(400)),
            "gpt-5",
        ),
    ]

    class _FakeCompletions:
        def __init__(self) -> None:
            self.seen: list[dict[str, Any]] = []

        def create(self, **kwargs: Any) -> _Resp:
            self.seen.append(kwargs)
            return replies.pop(0)

    class _FakeChat:
        def __init__(self) -> None:
            self.completions = _FakeCompletions()

    class _FakeOpenAI:
        def __init__(self) -> None:
            self.chat = _FakeChat()

    fake = _FakeOpenAI()
    adapter = OpenAIMessages(client=fake)
    q = next(q for q in v3 if q.id == "assembly-count-4HHB")
    ep = run_episode(adapter, v3_offline, q, "tools", "gpt-5", prompt="unprimed")
    res = grade(q, ep.submission, ep.status, ep.retrieved)
    assert (res.outcome, res.grounded) == ("correct", True)
    assert ep.usage.cache_read_tokens == 600 and ep.usage.input_tokens == 700
    assert fake.chat.completions.seen[1]["messages"][-1]["role"] == "tool"
