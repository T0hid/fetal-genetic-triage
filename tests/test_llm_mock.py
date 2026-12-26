"""Exercise the complete LLM request and response parsing without a network connection."""
import io
import json
import urllib.error
import urllib.request

import pytest

from fgt.extract.llm import LLMClient, LLMError, LLMExtractor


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


def _reply(content, finish="stop"):
    return io.BytesIO(json.dumps({"choices": [{"message": {"content": content}, "finish_reason": finish}]}).encode())


def test_refused_options_are_dropped_but_never_the_privacy_settings(monkeypatch):
    seen = []

    def server(request, timeout):
        body = json.loads(request.data)
        seen.append(body)
        if "temperature" in body:
            raise urllib.error.HTTPError(request.full_url, 400, "temperature is not supported", {}, None)
        return _reply('{"ok": 1}')

    monkeypatch.setattr(urllib.request, "urlopen", server)
    assert LLMClient("https://openrouter.ai/api/v1", "m").chat_json("s", "u", {"type": "json_schema"}) == {"ok": 1}
    assert len(seen) == 2 and "response_format" in seen[0] and "response_format" not in seen[1]
    assert all(b["provider"] == {"data_collection": "deny", "zdr": True} for b in seen)


def test_other_server_errors_are_not_retried(monkeypatch):
    calls = []

    def server(request, timeout):
        calls.append(1)
        raise urllib.error.HTTPError(request.full_url, 401, "no key", {}, None)

    monkeypatch.setattr(urllib.request, "urlopen", server)
    with pytest.raises(LLMError):
        LLMClient("https://openrouter.ai/api/v1", "m").chat_json("s", "u")
    assert len(calls) == 1


def test_an_answer_that_was_cut_off_is_an_error(monkeypatch):
    monkeypatch.setattr(urllib.request, "urlopen", lambda *a, **k: _reply('{"findings": []}', "length"))
    with pytest.raises(LLMError, match="cut off"):
        LLMClient("http://localhost/v1", "m").chat_json("s", "u")


def test_a_short_list_of_choices_codes_nothing_and_says_so(kb, monkeypatch):
    def server(request, timeout):
        user = json.loads(request.data)["messages"][-1]["content"]
        if user.startswith("Report:"):
            return _reply(json.dumps({"gestational_age_weeks": None, "findings": [
                {"text": "short femur", "evidence": "short femur", "status": "present"},
                {"text": "polyhydramnios", "evidence": "polyhydramnios", "status": "present"}]}))
        return _reply('{"choices": [1]}')

    monkeypatch.setattr(urllib.request, "urlopen", server)
    ex = LLMExtractor(kb, LLMClient("http://localhost/v1", "m")).extract("Short femur. Polyhydramnios.")
    assert ex.findings == [] and any("1 answers for 2 findings" in w and "polyhydramnios" in w for w in ex.warnings)
