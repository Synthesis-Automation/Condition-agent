"""Match reported fields inside a located excerpt while retaining surrounding source context."""

from __future__ import annotations

import re
from dataclasses import dataclass

from ..core.store import InvestigationStore
from .literature import load_source_passage

_CLAUSE_BREAK = re.compile(r"[;!?]|\.(?=\s|$)|\b(?:but|whereas)\b", re.I)
_NEGATION = re.compile(r"\b(?:no|not|never|without|absent|omitted|excluded|neither|failed)\b", re.I)
_YIELD_BASIS = r"(?:isolated|assay|q?NMR|HPLC|GC|analytical)"
_VALUE = r"(?:[+-]?(?:\d+(?:\.\d+)?|\.\d+)\s*%|trace)"
_YIELD = re.compile(
    rf"(?:\b(?:{_YIELD_BASIS}\s+)?yield\s*(?:(?:of|was|is)\s*|[:=]\s*)?{_VALUE}"
    rf"|{_VALUE}\s*(?:{_YIELD_BASIS}\s+)?yield\b)", re.I)
_NON_YIELD = re.compile(r"\b(?:conversion|purity|selectivity|recovery|ee|de)\b", re.I)


@dataclass(frozen=True)
class SourceFieldPassage:
    """The quoted portion of one source with adjacent words on both sides."""

    text: str
    before: str
    after: str

    def supports(self, field: str, claim: str) -> bool:
        """Require exact field text, retain local negation and bind percentages to explicit yield labels."""
        quote = " ".join(claim.split())
        if not quote:
            return False
        start = r"(?<![\w.,+−–<>≤≥=-])" if quote[0].isdigit() else r"(?<!\w)" if quote[0].isalnum() else ""
        end = r"(?!\w)" if quote[-1].isalnum() else ""
        pattern = re.compile(start + r"\s+".join(re.escape(word) for word in quote.split()) + end)
        context = self.before + self.text + self.after
        offset = len(self.before)
        for match in pattern.finditer(context, offset):
            if match.end() > offset + len(self.text):
                break
            left = _CLAUSE_BREAK.split(context[max(0, match.start() - 180):match.start()])[-1]
            right = _CLAUSE_BREAK.split(context[match.end():match.end() + 180])[0]
            if _NEGATION.search(left) or _NEGATION.search(right):
                continue
            if field == "conditions":
                return True
            if _NEGATION.search(match.group()) or _NON_YIELD.search(match.group()):
                continue
            clause = left + match.group() + right
            for measurement in _YIELD.finditer(clause):
                if measurement.start() <= len(left) and measurement.end() >= len(left) + len(match.group()):
                    if re.search(_VALUE, match.group(), re.I):
                        return True
        return False


def field_passage(store: InvestigationStore, reference: str) -> tuple[SourceFieldPassage, str]:
    """Retain context around the exact offsets even when an excerpt clips a qualifier."""
    source, text, root = load_source_passage(store, reference)
    location = store.read_artifact(reference).get("location", {}) if reference != root else {}
    full = source["extraction"]["text"]
    start, end = location.get("start", 0), location.get("end", len(full))
    return SourceFieldPassage(text, full[max(0, start - 180):start], full[end:end + 180]), root
