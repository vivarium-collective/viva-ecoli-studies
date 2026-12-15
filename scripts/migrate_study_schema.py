"""One-shot, idempotent migration of study.yaml files to the canonical study schema.
Round-trips with ruamel so comments/order on untouched keys are preserved."""
from __future__ import annotations
import re, sys, pathlib
from ruamel.yaml import YAML
from ruamel.yaml.comments import CommentedMap, CommentedSeq

yaml = YAML(); yaml.preserve_quotes = True; yaml.width = 10**9
yaml.indent(mapping=2, sequence=4, offset=2)

STATUS_MAP = {
    "proposed":"planned","planned":"planned","planning":"planned","designed":"planned",
    "design":"planned","drafted":"planned",
    "running":"running","in_progress":"running","in-progress":"running","building":"running",
    "ran":"completed","complete":"completed","completed":"completed","build-complete":"completed",
    "evaluated":"completed","evaluated_preliminary":"completed",
    "blocked":"planned","failed":"failed",
}

# (field, reason) pairs the caller prints for operator follow-up.
MANUAL: list[tuple[str, str]] = []

def _plain(x):
    """Comment-free deep copy (no shared anchors, no duplicated comments)."""
    if isinstance(x, dict):
        return CommentedMap((k, _plain(v)) for k, v in x.items())
    if isinstance(x, list):
        return CommentedSeq(_plain(v) for v in x)
    return x

def migrate_doc(doc: CommentedMap) -> list[str]:
    notes: list[str] = []
    if "status" in doc and "execution_status" not in doc:
        legacy = str(doc["status"])
        if legacy not in STATUS_MAP:
            raise ValueError(f"unmapped status value: {legacy!r}")
        idx = list(doc.keys()).index("status")
        doc.insert(idx, "execution_status", STATUS_MAP[legacy])
        if "status" in doc.ca.items:
            doc.ca.items["execution_status"] = doc.ca.items.pop("status")
        if legacy == "blocked" and "gate_status" not in doc:
            doc["gate_status"] = "blocked"
        del doc["status"]
        notes.append(f"status:{legacy} -> execution_status:{doc['execution_status']}")
    elif "status" in doc and "execution_status" in doc:
        notes.append("MANUAL: both status and execution_status present; reconcile by hand")

    def _obj(x, key):      # scalar/str -> {key: x}; dict passthrough
        return x if isinstance(x, dict) else CommentedMap([(key, x)])

    if "limitations" in doc and isinstance(doc["limitations"], str):
        doc["limitations"] = CommentedSeq([doc["limitations"]]); notes.append("limitations str->list")

    for field, key in [("enforced_params","name"),("expected_behavior","name"),
                       ("implementation_requirements","title")]:
        v = doc.get(field)
        if isinstance(v, str):
            doc[field] = CommentedSeq([_obj(v, key)])
            notes.append(f"{field} str->list of objects")
        elif isinstance(v, list) and any(not isinstance(e, dict) for e in v):
            doc[field] = CommentedSeq(_obj(e, key) for e in v)
            notes.append(f"{field} scalars->objects")

    # --- conformance transforms (tightened schema) ---
    if doc.get("implementation_status") == "in_progress":
        doc["implementation_status"] = "in-progress"; notes.append("implementation_status in_progress->in-progress")
    for r in (doc.get("runs") or []):
        if isinstance(r, dict) and r.get("status") in ("complete", "done"):
            notes.append(f"runs status {r['status']}->completed"); r["status"] = "completed"
    for fi in (doc.get("findings") or []):
        if isinstance(fi, dict) and fi.get("status") == "confirmed":
            fi["status"] = "confirms"; notes.append("findings status confirmed->confirms")
    for e in (doc.get("implementation_requirements") or []):
        if isinstance(e, dict) and "title" not in e and "name" in e:
            e["title"] = e["name"]; notes.append("implementation_requirements title<-name")
    la0 = doc.get("literature_anchors")
    if isinstance(la0, dict):
        out = CommentedSeq()
        for k in ("bib_keys", "expert_docs"):
            for c in (la0.get(k) or []):
                out.append(CommentedMap([("cite", c)]))
        if la0.get("note") is not None:
            if not out:
                out.append(CommentedMap())
            out[0]["note"] = la0["note"]
        doc["literature_anchors"] = out; notes.append("literature_anchors dict->list")

    la = doc.get("literature_anchors")
    if isinstance(la, list):
        for a in la:
            if isinstance(a, dict):
                if "key" in a and "cite" not in a: a["cite"] = a.pop("key"); notes.append("literature_anchors key->cite")
                if "source" in a and "cite" not in a: a["cite"] = a.pop("source"); notes.append("literature_anchors source->cite")
                if "relevance" in a and "note" not in a: a["note"] = a.pop("relevance"); notes.append("literature_anchors relevance->note")

    ro = doc.get("readouts")
    if isinstance(ro, list):
        if any(isinstance(r, str) for r in ro):
            for i, r in enumerate(ro):
                if isinstance(r, str):
                    ro[i] = CommentedMap([("name", r)])
            notes.append("readouts bare strings->objects")
        for r in ro:
            if isinstance(r, dict) and "path" in r and "store_path" not in r:
                r["store_path"] = r.pop("path"); notes.append("readouts path->store_path")

    dpr = doc.get("design_pivot_required")
    if dpr is False:
        doc["design_pivot_required"] = CommentedSeq(); notes.append("design_pivot_required false->[]")
    elif dpr is True or isinstance(dpr, (str, dict)):
        notes.append("MANUAL: design_pivot_required is a bool-true/str/dict; convert to [] or [{id,question}]")

    cv = doc.get("conclusion_verdicts")
    if isinstance(cv, dict):
        notes.append("MANUAL: conclusion_verdicts is a dict; convert to a list of {claim|statement, verdict}")

    for fi in (doc.get("findings") or []):
        if isinstance(fi, dict):
            missing = [k for k in ("id", "kind", "status", "statement") if k not in fi]
            if "summary" in fi and "statement" not in fi:
                notes.append("MANUAL: finding has only {summary}; map summary->statement + add id/kind/status")
            elif missing:
                notes.append(f"MANUAL: finding {fi.get('id', '?')} missing {missing}")
    # --- comparison operands (first-class comparison studies) ---
    rcr = doc.get("report_card_refs")
    if "comparison_operands" not in doc and isinstance(rcr, dict):
        for card in rcr.values():
            if not isinstance(card, dict):
                continue
            a = card.get("cultivation_group", card.get("operand_a"))
            if a is None:
                continue
            if card.get("operand_b") is not None:
                b = card["operand_b"]
            elif card.get("operand_b_run") is not None:
                b = _plain(card["operand_b_run"])
            else:
                b = "baseline"
            ops = CommentedMap([("operand_a", a), ("operand_b", b)])
            doc["comparison_operands"] = ops   # appended: keeps comments on existing keys in place
            notes.append("comparison_operands <- report_card_refs operands")
            break
    return notes

def migrate_file(path) -> list[str]:
    import io
    p = pathlib.Path(path)
    text = p.read_text()
    # Preserve each file's existing sequence style (flush `key:\n- x` vs indented `key:\n  - x`)
    # so the migration diff contains only real changes, not whitespace churn.
    flush = len(re.findall(r"^( *)[\w-]+:[ \t]*(?:#.*)?\n\1- ", text, re.M))
    indented = len(re.findall(r"^( *)[\w-]+:[ \t]*(?:#.*)?\n\1  - ", text, re.M))
    if flush > indented:
        yaml.indent(mapping=2, sequence=2, offset=0)
    else:
        yaml.indent(mapping=2, sequence=4, offset=2)
    doc = yaml.load(text)
    if not isinstance(doc, CommentedMap):
        return []
    notes = migrate_doc(doc)
    if notes and not all(n.startswith("MANUAL") for n in notes):
        buf = io.StringIO(); yaml.dump(doc, buf); p.write_text(buf.getvalue())
    return notes


if __name__ == "__main__":
    root = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else ".")
    manual = []
    for p in sorted(root.glob("workspace/studies/*/study.yaml")):
        for n in migrate_file(p):
            print(f"{p.parent.name}: {n}")
            if n.startswith("MANUAL"):
                manual.append((p.parent.name, n))
    print(f"\n{len(manual)} manual-review items across {len(set(s for s, _ in manual))} studies")
