"""Provider adapters so proteinground-eval runs on Anthropic, OpenAI, and Gemini.

Every provider is normalised into the same minimal message shape (`content`, `stop_reason`,
`usage`, `model`) that `agent.run_episode` already consumes. Provider SDKs stay optional
imports so core users pay zero dependency bloat.
"""

from __future__ import annotations

import itertools
import json
from dataclasses import dataclass, field
from typing import Any, Literal

from proteinground.eval.agent import AnthropicMessages, MessagesClient

Provider = Literal["auto", "anthropic", "openai", "gemini"]
_call_ids = itertools.count(1)


@dataclass
class NormalizedBlock:
    type: str
    text: str | None = None
    id: str | None = None
    name: str | None = None
    input: dict[str, Any] | None = None

    def model_dump(self, exclude_none: bool = False) -> dict[str, Any]:
        raw = {
            "type": self.type,
            "text": self.text,
            "id": self.id,
            "name": self.name,
            "input": self.input,
        }
        return {k: v for k, v in raw.items() if v is not None or not exclude_none}


@dataclass
class NormalizedUsage:
    input_tokens: int = 0
    output_tokens: int = 0
    cache_creation_input_tokens: int = 0
    cache_read_input_tokens: int = 0
    iterations: list[Any] = field(default_factory=list)


@dataclass
class NormalizedMessage:
    content: list[NormalizedBlock]
    stop_reason: str
    usage: NormalizedUsage
    model: str


def _system_text(system: Any) -> str:
    if isinstance(system, str):
        return system
    if isinstance(system, list):
        return "\n".join(str(b.get("text", "")) for b in system if isinstance(b, dict))
    return ""


def _to_openai_messages(system: Any, messages: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Translate Anthropic-shaped message history into OpenAI Chat Completions messages."""
    out: list[dict[str, Any]] = []
    sys_text = _system_text(system)
    if sys_text:
        out.append({"role": "system", "content": sys_text})
    for msg in messages:
        role = msg["role"]
        content = msg["content"]
        if isinstance(content, str):
            out.append({"role": role, "content": content})
            continue
        if role == "assistant":
            texts: list[str] = []
            tool_calls: list[dict[str, Any]] = []
            for block in content:
                btype = getattr(block, "type", None) or (
                    block.get("type") if isinstance(block, dict) else ""
                )
                if btype == "text":
                    txt = getattr(block, "text", None) or (
                        block.get("text") if isinstance(block, dict) else ""
                    )
                    if txt:
                        texts.append(str(txt))
                elif btype == "tool_use":
                    bid = getattr(block, "id", None) or block["id"]
                    bname = getattr(block, "name", None) or block["name"]
                    binput = getattr(block, "input", None)
                    if binput is None and isinstance(block, dict):
                        binput = block.get("input", {})
                    tool_calls.append(
                        {
                            "id": str(bid),
                            "type": "function",
                            "function": {
                                "name": str(bname),
                                "arguments": json.dumps(binput or {}, separators=(",", ":")),
                            },
                        }
                    )
            entry: dict[str, Any] = {"role": "assistant", "content": "\n".join(texts) or None}
            if tool_calls:
                entry["tool_calls"] = tool_calls
            out.append(entry)
        elif role == "user":
            for block in content:
                if isinstance(block, dict) and block.get("type") == "tool_result":
                    out.append(
                        {
                            "role": "tool",
                            "tool_call_id": str(block["tool_use_id"]),
                            "content": str(block.get("content", "")),
                        }
                    )
                elif isinstance(block, dict) and block.get("type") == "text":
                    out.append({"role": "user", "content": str(block.get("text", ""))})
    return out


def _to_openai_tools(tools: list[dict[str, Any]]) -> list[dict[str, Any]]:
    return [
        {
            "type": "function",
            "function": {
                "name": t["name"],
                "description": t.get("description", ""),
                "parameters": t["input_schema"],
            },
        }
        for t in tools
    ]


class OpenAIMessages:
    """Adapter over `openai.OpenAI().chat.completions.create`."""

    def __init__(self, client: Any | None = None) -> None:
        if client is None:
            try:
                import openai
            except ImportError as exc:
                raise RuntimeError(
                    "OpenAI provider requires the 'openai' package: uv sync --extra eval-all"
                ) from exc
            client = openai.OpenAI()
        self._client = client

    def create(self, **params: Any) -> NormalizedMessage:
        oai_messages = _to_openai_messages(params.get("system"), params["messages"])
        oai_tools = _to_openai_tools(params.get("tools", []))
        kwargs: dict[str, Any] = {
            "model": params["model"],
            "messages": oai_messages,
            "max_completion_tokens": params.get("max_tokens", 16000),
        }
        if oai_tools:
            kwargs["tools"] = oai_tools
        raw = self._client.chat.completions.create(**kwargs)
        choice = raw.choices[0]
        message = choice.message
        blocks: list[NormalizedBlock] = []
        if getattr(message, "content", None):
            blocks.append(NormalizedBlock(type="text", text=str(message.content)))
        for call in getattr(message, "tool_calls", None) or []:
            try:
                parsed = json.loads(call.function.arguments or "{}")
            except ValueError:
                parsed = {}
            blocks.append(
                NormalizedBlock(
                    type="tool_use",
                    id=str(call.id),
                    name=str(call.function.name),
                    input=parsed if isinstance(parsed, dict) else {},
                )
            )
        if getattr(message, "refusal", None):
            stop = "refusal"
        elif choice.finish_reason == "tool_calls" or any(b.type == "tool_use" for b in blocks):
            stop = "tool_use"
        elif choice.finish_reason == "length":
            stop = "max_tokens"
        else:
            stop = "end_turn"
        raw_usage = getattr(raw, "usage", None)
        prompt_tokens = int(getattr(raw_usage, "prompt_tokens", 0) or 0)
        details = getattr(raw_usage, "prompt_tokens_details", None)
        cached = int(getattr(details, "cached_tokens", 0) or 0)
        usage = NormalizedUsage(
            input_tokens=max(0, prompt_tokens - cached),
            output_tokens=int(getattr(raw_usage, "completion_tokens", 0) or 0),
            cache_read_input_tokens=cached,
        )
        return NormalizedMessage(
            content=blocks,
            stop_reason=stop,
            usage=usage,
            model=str(getattr(raw, "model", params["model"])),
        )


def _strip_gemini_schema(schema: Any) -> Any:
    """Clean JSON-schema keywords Gemini FunctionDeclaration does not accept."""
    if isinstance(schema, list):
        return [_strip_gemini_schema(item) for item in schema]
    if not isinstance(schema, dict):
        return schema
    if "anyOf" in schema and isinstance(schema["anyOf"], list):
        non_null = [
            s for s in schema["anyOf"] if not (isinstance(s, dict) and s.get("type") == "null")
        ]
        if len(non_null) == 1 and isinstance(non_null[0], dict):
            merged = {k: v for k, v in schema.items() if k != "anyOf"}
            merged.update(non_null[0])
            return _strip_gemini_schema(merged)
    drop = {"additionalProperties", "$defs", "title", "default", "exclusiveMinimum"}
    cleaned: dict[str, Any] = {}
    for key, value in schema.items():
        if key in drop:
            continue
        cleaned[key] = _strip_gemini_schema(value)
    return cleaned


class GeminiMessages:
    """Adapter over `google.genai.Client().models.generate_content`."""

    def __init__(self, client: Any | None = None) -> None:
        if client is None:
            try:
                from google import genai
            except ImportError as exc:
                raise RuntimeError(
                    "Gemini provider requires 'google-genai': uv sync --extra eval-all"
                ) from exc
            client = genai.Client()
        self._client = client

    def create(self, **params: Any) -> NormalizedMessage:
        from google.genai import types

        declarations = [
            types.FunctionDeclaration(
                name=t["name"],
                description=t.get("description", ""),
                parameters_json_schema=_strip_gemini_schema(t["input_schema"]),
            )
            for t in params.get("tools", [])
        ]
        contents: list[Any] = []
        id_to_name: dict[str, str] = {}
        for msg in params["messages"]:
            role = "model" if msg["role"] == "assistant" else "user"
            content = msg["content"]
            parts: list[Any] = []
            if isinstance(content, str):
                parts.append(types.Part.from_text(text=content))
            else:
                for block in content:
                    btype = getattr(block, "type", None) or (
                        block.get("type") if isinstance(block, dict) else ""
                    )
                    if btype == "text":
                        txt = getattr(block, "text", None) or (
                            block.get("text") if isinstance(block, dict) else ""
                        )
                        if txt:
                            parts.append(types.Part.from_text(text=str(txt)))
                    elif btype == "tool_use":
                        bid = str(getattr(block, "id", None) or block["id"])
                        bname = str(getattr(block, "name", None) or block["name"])
                        binput = getattr(block, "input", None)
                        if binput is None and isinstance(block, dict):
                            binput = block.get("input", {})
                        id_to_name[bid] = bname
                        parts.append(types.Part.from_function_call(name=bname, args=binput or {}))
                    elif btype == "tool_result":
                        tid = str(block["tool_use_id"])
                        fname = id_to_name.get(tid, "tool")
                        raw_text = str(block.get("content", ""))
                        try:
                            resp_obj = json.loads(raw_text)
                            if not isinstance(resp_obj, dict):
                                resp_obj = {"result": resp_obj}
                        except ValueError:
                            resp_obj = {"result": raw_text}
                        parts.append(
                            types.Part.from_function_response(name=fname, response=resp_obj)
                        )
            if parts:
                contents.append(types.Content(role=role, parts=parts))

        config = types.GenerateContentConfig(
            system_instruction=_system_text(params.get("system")) or None,
            tools=[types.Tool(function_declarations=declarations)] if declarations else None,
            max_output_tokens=params.get("max_tokens", 16000),
        )
        raw = self._client.models.generate_content(
            model=params["model"], contents=contents, config=config
        )
        blocks: list[NormalizedBlock] = []
        candidates = getattr(raw, "candidates", None) or []
        finish = ""
        if candidates:
            cand = candidates[0]
            finish = str(getattr(cand, "finish_reason", "") or "").upper()
            cand_content = getattr(cand, "content", None)
            for part in getattr(cand_content, "parts", None) or []:
                fc = getattr(part, "function_call", None)
                if fc is not None:
                    blocks.append(
                        NormalizedBlock(
                            type="tool_use",
                            id=f"gem_{next(_call_ids)}",
                            name=str(fc.name),
                            input=dict(fc.args or {}),
                        )
                    )
                elif getattr(part, "text", None):
                    blocks.append(NormalizedBlock(type="text", text=str(part.text)))
        if "SAFETY" in finish or "PROHIBITED" in finish:
            stop = "refusal"
        elif any(b.type == "tool_use" for b in blocks):
            stop = "tool_use"
        elif "MAX_TOKENS" in finish:
            stop = "max_tokens"
        else:
            stop = "end_turn"
        meta = getattr(raw, "usage_metadata", None)
        prompt_tokens = int(getattr(meta, "prompt_token_count", 0) or 0)
        cached = int(getattr(meta, "cached_content_token_count", 0) or 0)
        usage = NormalizedUsage(
            input_tokens=max(0, prompt_tokens - cached),
            output_tokens=int(getattr(meta, "candidates_token_count", 0) or 0),
            cache_read_input_tokens=cached,
        )
        return NormalizedMessage(
            content=blocks,
            stop_reason=stop,
            usage=usage,
            model=str(getattr(raw, "model_version", None) or params["model"]),
        )


def resolve_provider(provider: Provider, model: str) -> Literal["anthropic", "openai", "gemini"]:
    if provider != "auto":
        return provider
    lower = model.lower()
    if lower.startswith("gemini"):
        return "gemini"
    if lower.startswith(("gpt-", "o1", "o3", "o4", "chatgpt")):
        return "openai"
    return "anthropic"


def make_client(provider: Provider, model: str, fallbacks: bool = True) -> MessagesClient:
    chosen = resolve_provider(provider, model)
    if chosen == "openai":
        return OpenAIMessages()
    if chosen == "gemini":
        return GeminiMessages()
    return AnthropicMessages(fallbacks=fallbacks)
