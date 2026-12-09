# Dylan Kenneth Eliot & Kiro-dev

"""Extract ALL text from Kiro CLI session transcripts - nothing filtered.

Includes user prompts, assistant text, assistant thinking (when not redacted),
tool purposes, commands, file writes, and tool stdout/stderr.
"""
import json
import glob
import os

SESSIONS = sorted(glob.glob(os.path.expanduser("~/.kiro/sessions/cli/*.jsonl")))
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "corpus.txt")


def block_texts(data):
    out = []
    for block in data.get("content", []) or []:
        if not isinstance(block, dict):
            continue
        kind = block.get("kind")
        if kind == "text" and isinstance(block.get("data"), str):
            out.append(block["data"])
        elif kind == "thinking":
            t = block.get("text") or block.get("data")
            if isinstance(t, str) and t.strip():
                out.append("[thinking] " + t)
    return [t.strip() for t in out if t.strip()]


def flatten_result(v, depth=0):
    if depth > 6:
        return []
    if isinstance(v, str):
        return [v] if v.strip() else []
    if isinstance(v, dict):
        parts = []
        for k, x in v.items():
            if k in ("stdout", "stderr", "output", "result", "content", "data", "text"):
                parts.extend(flatten_result(x, depth + 1))
            else:
                parts.extend(flatten_result(x, depth + 1))
        return parts
    if isinstance(v, list):
        parts = []
        for x in v:
            parts.extend(flatten_result(x, depth + 1))
        return parts
    return []


def tool_texts(res_entry):
    texts = []
    tool = res_entry.get("tool") or {}
    purpose = tool.get("tool_use_purpose")
    if isinstance(purpose, str) and purpose.strip():
        texts.append("Tool purpose: " + purpose)
    kind = tool.get("kind") or {}
    builtin = kind.get("BuiltIn") or {}
    for op, spec in builtin.items():
        if isinstance(spec, dict):
            for field in ("command", "content", "query", "pattern", "path"):
                val = spec.get(field)
                if isinstance(val, str) and val.strip():
                    if field == "content":
                        texts.append("File written to " + str(spec.get("path", "?")) + ":\n" + val)
                    else:
                        texts.append(f"{op} {field}: " + val)
    result = res_entry.get("result")
    if isinstance(result, str):
        texts.append("Tool output: " + result)
    else:
        for t in flatten_result(result if result is not None else {}):
            texts.append("Tool output: " + t)
    return texts


def main():
    turns = []
    for path in SESSIONS:
        with open(path, "r", encoding="utf-8", errors="replace") as f:
            for line in f:
                try:
                    rec = json.loads(line)
                except json.JSONDecodeError:
                    continue
                kind = rec.get("kind")
                data = rec.get("data", {})
                if kind == "Prompt":
                    txts = block_texts(data)
                    if txts:
                        turns.append("User: " + "\n".join(txts))
                elif kind == "AssistantMessage":
                    txts = block_texts(data)
                    if txts:
                        turns.append("Assistant: " + "\n".join(txts))
                elif kind == "ToolResults":
                    results = data.get("results") or {}
                    if isinstance(results, dict):
                        for entry in results.values():
                            if isinstance(entry, dict):
                                for t in tool_texts(entry):
                                    turns.append(t)
    corpus = "\n\n".join(turns)
    with open(OUT, "w", encoding="utf-8") as f:
        f.write(corpus)
    print(f"wrote {len(corpus):,} chars, {len(turns)} entries -> {OUT}")


if __name__ == "__main__":
    main()
