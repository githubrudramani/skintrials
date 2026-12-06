"""Terminal chat over the stored data, using the Claude API with tool use.

Run:  python -m skintrials chat        (needs ANTHROPIC_API_KEY)
"""
import inspect
import json
import typing

from . import config, queries
from .mcp_server import INSTRUCTIONS

_PY_TO_JSON = {str: "string", int: "integer", bool: "boolean", float: "number"}


def _schema_for(fn) -> dict:
    """Build a JSON schema for a query function from its signature."""
    props, required = {}, []
    hints = typing.get_type_hints(fn)
    for name, param in inspect.signature(fn).parameters.items():
        hint = hints.get(name, str)
        base = next((a for a in typing.get_args(hint) if a is not type(None)), hint)
        prop = {"type": _PY_TO_JSON.get(base, "string")}
        if name == "tissue_state":
            prop["enum"] = queries.TISSUE_STATES
        elif name == "intervention_class":
            prop["enum"] = queries.INTERVENTION_CLASSES
        elif name in ("states", "require_states", "stages"):
            from .geo import TISSUE_STATES
            prop["description"] = "Comma-separated, from: " + ", ".join(TISSUE_STATES)
        elif name == "group_by":
            prop["enum"] = sorted(queries.GROUPABLE)
        elif name == "status":
            prop["description"] = ("Comma-separated, e.g. RECRUITING,ACTIVE_NOT_RECRUITING,COMPLETED,"
                                   "NOT_YET_RECRUITING,TERMINATED,WITHDRAWN")
        elif name == "datasets":
            prop["description"] = "Comma-separated GSE ids, e.g. GSE108008,GSE220998"
        elif name in ("started_after", "updated_since"):
            prop["description"] = "Date as YYYY-MM-DD"
        props[name] = prop
        if param.default is inspect.Parameter.empty:
            required.append(name)
    return {"type": "object", "properties": props, "required": required}


def tool_specs() -> list[dict]:
    return [{"name": fn.__name__, "description": inspect.getdoc(fn) or fn.__name__,
             "input_schema": _schema_for(fn)} for fn in queries.ALL_TOOLS]


def call_tool(name: str, args: dict) -> str:
    fn = {f.__name__: f for f in queries.ALL_TOOLS}.get(name)
    if fn is None:
        return json.dumps({"error": f"unknown tool {name}"})
    try:
        out = json.dumps(fn(**args), default=str)
        if len(out) > 60000:   # keep the tool result valid JSON when it is too long
            out = json.dumps({"truncated": True, "note": "result too long; narrow the query",
                              "start": out[:55000]})
        return out
    except Exception as e:
        return json.dumps({"error": f"{type(e).__name__}: {e}"})


def answer(client, history: list, model: str | None = None, max_steps: int = 12) -> str:
    """Run the tool-use loop until Claude gives a final text answer. Mutates history."""
    tools = tool_specs()
    for _ in range(max_steps):
        resp = client.messages.create(model=model or config.CHAT_MODEL, max_tokens=4000,
                                      system=INSTRUCTIONS, tools=tools, messages=history)
        history.append({"role": "assistant", "content": resp.content})
        uses = [b for b in resp.content if b.type == "tool_use"]
        if not uses:
            return "".join(b.text for b in resp.content if b.type == "text")
        results = []
        for u in uses:
            print(f"  · {u.name}({json.dumps(u.input)[:120]})")
            results.append({"type": "tool_result", "tool_use_id": u.id, "content": call_tool(u.name, u.input)})
        history.append({"role": "user", "content": results})
    return "(stopped after too many tool calls — try a narrower question)"


def main():
    import anthropic
    client = anthropic.Anthropic()
    history: list = []
    print("Ask about AK / cSCC / sun-damaged-skin trials and papers. Ctrl-C or 'exit' to quit.\n")
    while True:
        try:
            q = input("you › ").strip()
        except (EOFError, KeyboardInterrupt):
            print()
            return
        if q.lower() in {"exit", "quit"}:
            return
        if not q:
            continue
        history.append({"role": "user", "content": q})
        print("\nclaude › " + answer(client, history) + "\n")


if __name__ == "__main__":
    main()
