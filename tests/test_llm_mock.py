"""Exercise the complete LLM request and response parsing without a network connection."""
import io
import json
import urllib.request
from fgt.extract.llm import LLMClient, LLMExtractor


def test_llm_picks_only_from_candidates(kb, monkeypatch):
    def answers(user):
        if user.startswith("Report:"):
            return json.dumps({"gestational_age_weeks": 21, "findings": [
                {"text": "short femur", "evidence": "femur is short", "status": "present"},
                {"text": "ventriculomegaly", "evidence": "no ventriculomegaly", "status": "absent"},
                {"text": "made up", "evidence": "made up", "status": "present"}]})
        # batched choice: 1 for each real finding, 99 (outside the list) for 'made up'
        return '```json\n{"choices": [1, 1, 99]}\n```'

    def fake_response(request, timeout):
        body = json.loads(request.data)
        content = answers(body["messages"][-1]["content"])
        return io.BytesIO(json.dumps({"choices": [{"message": {"content": content}}]}).encode())

    monkeypatch.setattr(urllib.request, "urlopen", fake_response)
    client = LLMClient("http://localhost/v1", "fake")
    ex = LLMExtractor(kb, client).extract("21 weeks. The femur is short. No ventriculomegaly.")
    assert ex.extractor != "rules"
    labels = {f.label: f.status for f in ex.findings}
    assert labels.get("Short fetal femur length") == "present"
    assert labels.get("Ventriculomegaly") == "absent"
    assert len(ex.findings) == 2
    assert any("made up" in w for w in ex.warnings)


def test_llm_unreachable_falls_back_to_rules(kb, monkeypatch):
    def unavailable(*args, **kwargs):
        raise TimeoutError("simulated timeout")

    monkeypatch.setattr(urllib.request, "urlopen", unavailable)
    client = LLMClient("http://127.0.0.1:9/v1", "none", timeout=1)
    ex = LLMExtractor(kb, client).extract("Polyhydramnios.")
    assert ex.extractor == "rules"
    assert ex.warnings and "LLM unavailable" in ex.warnings[0]
