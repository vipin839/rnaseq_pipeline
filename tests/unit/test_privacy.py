"""F11: an access key or email address must not reach any file or screen, in whatever form it appears."""
import json
import logging
from urllib.parse import quote, urlencode

import pytest

from rnaseq_pipeline import PipelineError, entrez, headless, logger, net, secrets, ui

KEY = "FAKEkey+/0123456789==abcdef"            # characters that change when encoded
EMAIL = "some.researcher+rna@example.invalid"


@pytest.fixture(autouse=True)
def configured(monkeypatch):
    monkeypatch.setattr(entrez, "_state", dict(entrez._state))
    entrez.configure({"ncbi": {"email": EMAIL, "api_key": KEY}})


def leaks(text):
    text = str(text)
    forms = [f for v in (KEY, EMAIL) for f in (v, quote(v, safe=""), quote(v), quote(quote(v, safe=""), safe=""))]
    return [f for f in forms if f.lower() in text.lower()]


FORMS = {
    "plain": f"key {KEY} mail {EMAIL}",
    "url": "https://example.invalid/esearch?" + urlencode({"db": "sra", "api_key": KEY, "email": EMAIL}),
    "url in url": "https://proxy.example.invalid/?u=" + quote("https://x.invalid/?" + urlencode(
        {"api_key": KEY, "email": EMAIL}), safe=""),
    "json": json.dumps({"api_key": KEY, "n": {"email": EMAIL}}),
    "json in json": json.dumps({"args": json.dumps({"api_key": KEY, "email": EMAIL})}),
    "lower-case escapes": quote(EMAIL, safe="").lower() + " " + quote(KEY, safe="").replace("%2B", "%2b"),
}


@pytest.mark.parametrize("form", FORMS)
def test_every_form_is_removed(form):
    assert leaks(FORMS[form]), "the example must contain what is looked for"
    assert leaks(secrets.scrub(FORMS[form])) == []


@pytest.mark.parametrize("text", [
    "GET https://example.invalid/esearch?api_key=neverRegistered123&db=sra HTTP/1.1",
    "https://example.invalid/?email=other%40example.invalid&db=sra",
    '{"api_key": "neverRegistered123", "db": "sra"}',
    "Authorization: Bearer neverRegistered123 db=sra",
    "https://user:neverRegistered123@example.invalid/db=sra"])
def test_labelled_values_are_removed_without_registration(text):
    out = secrets.scrub(text)
    assert "neverRegistered123" not in out and "other" not in out
    assert "sra" in out and ("example.invalid" in out or "example" not in text)      # the diagnosis stays readable


@pytest.mark.parametrize("text", [
    "hisat2 -x /ref/index -1 a_R1.fastq.gz --rna-strandness RF", "samtools sort -@ 4 -o a.bam", "padj < 0.05",
    "token count: 5", "api_key: null", "email: ''", 'api_key: ""   # optional', "url https://example.invalid/a?b=c",
    "api_key: '***'", "Treatment_vs_Control: 12 up, 3 down", "secretion pathway genes: 14"])
def test_ordinary_text_is_untouched(text):
    assert secrets.scrub(text) == text


def test_log_files_commands_and_tracebacks(tmp_path):
    logger.init_base_logging()
    logger.attach_project(tmp_path)
    try:
        ui.warn(f"request failed: {FORMS['url']}")
        logger.log.debug("args %s", {"params": [KEY, {"email": EMAIL}]})
        try:
            raise ValueError(FORMS["url"])
        except ValueError:
            logger.log.error("search failed", exc_info=True)
        logger.record_command({"command": ["curl", "-H", f"api-key: {KEY}", ["nested", {"mail": EMAIL}]],
                               "command_str": f"curl '{FORMS['url']}'", "status": "FAILED", "exit_codes": [22]})
    finally:
        logger.detach_project()
    for f in tmp_path.iterdir():
        assert leaks(f.read_text()) == [], f.name
    assert "ValueError" in (tmp_path / "pipeline.log").read_text()
    entry = json.loads((tmp_path / "commands.jsonl").read_text())
    assert entry["exit_codes"] == [22] and entry["command"][0] == "curl"


def test_other_libraries_records_are_covered(tmp_path):
    logger.init_base_logging()
    logger.attach_project(tmp_path)
    try:
        logging.getLogger("rnaseq").getChild("net").error("%s", ValueError(FORMS["url in url"]))
    finally:
        logger.detach_project()
    assert leaks((tmp_path / "pipeline.log").read_text()) == []


def test_failed_search_error(monkeypatch):
    def refuse(req, *a, **k):
        raise net.urllib.error.URLError(f"cannot reach {getattr(req, 'full_url', req)}")
    monkeypatch.setattr(net.urllib.request, "urlopen", refuse)
    monkeypatch.setattr(net.time, "sleep", lambda s: None)
    with pytest.raises(PipelineError) as e:
        net.get_text(FORMS["url"])
    shown = " ".join(str(x) for x in (e.value, e.value.cause, e.value.remedy))
    assert leaks(shown) == [] and "example.invalid" in shown


def test_headless_files(tmp_path, capsys):
    s = headless.Session(tmp_path)
    s.capture_output()
    try:
        print(f"searching {FORMS['url']}")
        s.emit("message", level="ERROR", message=FORMS["url in url"], detail={"nested": [KEY]})
        with pytest.raises(headless.DecisionRequired):
            s.answer("choose", "strandedness.select", f"for {EMAIL}?", options=[KEY, "b"], extra={"who": [EMAIL]})
        s.finish("awaiting_decision", 75, error={"problem": KEY, "cause": [EMAIL]})
    finally:
        s.close()
    files = [f for f in (tmp_path / "headless").iterdir()]
    assert {"events.jsonl", "decision_request.json", "status.json"} <= {f.name for f in files}
    for f in files:
        assert leaks(f.read_text()) == [], f.name
