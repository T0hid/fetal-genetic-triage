"""Report -> findings. Two extractors share one output format:

- rules.RuleExtractor: deterministic dictionary + NegEx-style negation. Runs anywhere.
- llm.LLMExtractor: local LLM (OpenAI-compatible server) for finding spans and
  status, then candidate HPO search + LLM choice among candidates.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, field

# In a fetal report the fetal-specific HPO term is the right one. Extractors output
# it, and evaluation treats each pair as one concept. By label.
FETAL_PREFERRED = {
    "Pericardial effusion": "Fetal pericardial effusion",
    "Cystic hygroma": "Fetal cystic hygroma",
    "Megacystis": "Fetal megacystis",
    "Ascites": "Fetal ascites",
    "Short femur": "Short fetal femur length",
    "Microcephaly": "Decreased fetal head circumference",
    "Short humerus": "Short fetal humerus length",
    "Choroid plexus cyst": "Fetal choroid plexus cysts",
    "Pleural effusion": "Fetal pleural effusion",
    "Pyelectasis": "Fetal pyelectasis",
}


def fetal_map(ont) -> dict[str, str]:
    """HPO id -> fetal-preferred HPO id (only pairs whose labels resolve)."""
    out = {}
    for a, b in FETAL_PREFERRED.items():
        try:
            out[ont.id_for_label(a)] = ont.id_for_label(b)
        except KeyError:
            pass
    return out


@dataclass
class Finding:
    hpo_id: str
    label: str
    status: str            # "present" | "absent" | "uncertain"
    evidence: str          # text span from the report
    ga_weeks: float | None = None
    source: str = "rules"  # rules | llm | measurement | normal-statement

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class Extraction:
    findings: list[Finding] = field(default_factory=list)
    ga_weeks: float | None = None
    extractor: str = "rules"
    warnings: list[str] = field(default_factory=list)
    elsewhere: list[str] = field(default_factory=list)  # terms the text puts in a relative or an earlier pregnancy

    def present(self) -> list[str]:
        return [f.hpo_id for f in self.findings if f.status == "present"]

    def uncertain(self) -> list[str]:
        return [f.hpo_id for f in self.findings if f.status == "uncertain"]

    def absent(self) -> list[str]:
        return [f.hpo_id for f in self.findings if f.status == "absent"]
