"""Keep credentials out of project files, reports, manifests, terminal output and logs.

User-level settings such as the NCBI API key (and the email NCBI asks for) belong to the user, not to a
project: they are never written into a project, and any registered secret value is scrubbed from text
before it is printed or logged.
"""
import base64
import copy
import html
import json
import logging
import re
from urllib.parse import quote, quote_plus

# (section, key) pairs that are credentials or personal data and must not be persisted in projects.
SECRET_KEYS = {("ncbi", "api_key")}
PERSONAL_KEYS = {("ncbi", "email")}

MASK = "***"
_values = {}          # registered value -> compiled pattern of every form it can take
_NAMES = r"(?:api[_-]?key|access[_-]?token|token|passw(?:or)?d|secret|e-?mail)"
# name=value (URL parameter, shell argument), also percent-encoded; quoted "name": "value" (JSON, YAML, Python)
_URL_SECRET_RE = re.compile(rf"(\b{_NAMES})(=|%3D)(?!\*\*\*)([^&\s'\"<>\\]+?)(?=%26|[&\s'\"<>\\]|$)", re.I)
_QUOTED_SECRET_RE = re.compile(rf"(\\?[\"']{_NAMES}\\?[\"']\s*:\s*\\?[\"'])(?!\*\*\*|\(set)([^\"'\\]+)", re.I)
_YAML_SECRET_RE = re.compile(rf"(^[ \t-]*{_NAMES}:[ \t]+)(?!\*\*\*|['\"]?\*\*\*|\(set|null\b|''|\"\"|['\"]?\s*$|[\[{{])(\S+)", re.I | re.M)
_AUTH_RE = re.compile(r"(authorization\s*[:=]\s*[\"']?(?:bearer|basic|token)\s+)([^\s\"',]+)", re.I)
_USERINFO_RE = re.compile(r"(\b[a-z][a-z0-9+.-]*://)([^/\s:@]+:[^/\s@]+)@", re.I)
_PATTERNS = (_URL_SECRET_RE, _QUOTED_SECRET_RE, _YAML_SECRET_RE, _AUTH_RE, _USERINFO_RE)
_NAME_RE = re.compile(rf"^{_NAMES}$", re.I)


def _forms(value):
    """The value as it may appear in text: plain, percent-encoded (once or twice), JSON- or HTML-escaped, base64."""
    once = quote(value, safe="")
    raw = value.encode()
    forms = {value, once, quote(value), quote_plus(value), quote(once, safe=""), json.dumps(value)[1:-1],
             html.escape(value), base64.b64encode(raw).decode(), base64.urlsafe_b64encode(raw).decode()}
    return sorted(forms, key=len, reverse=True)


def register(value):
    """Remember a secret or personal value so it is scrubbed from any text shown or logged."""
    if value and isinstance(value, str) and len(value) >= 6 and value not in _values:
        _values[value] = re.compile("|".join(re.escape(f) for f in _forms(value)), re.I)


def register_from_config(cfg):
    for section, key in SECRET_KEYS | PERSONAL_KEYS:
        register(((cfg or {}).get(section) or {}).get(key))


def scrub(text):
    """Replace registered values (in any encoding) and values labelled as credentials or email with ***."""
    if not isinstance(text, str) or not text:
        return text
    for pattern in _values.values():
        text = pattern.sub(MASK, text)
    text = _URL_SECRET_RE.sub(lambda m: f"{m.group(1)}{m.group(2)}{MASK}", text)
    for pattern in (_QUOTED_SECRET_RE, _YAML_SECRET_RE, _AUTH_RE):
        text = pattern.sub(lambda m: m.group(1) + MASK, text)
    return _USERINFO_RE.sub(lambda m: f"{m.group(1)}{MASK}@", text)


def scrub_data(value):
    """scrub() applied to every string in nested lists and dicts; values stored under a credential name are masked."""
    if isinstance(value, dict):
        return {(scrub(k) if isinstance(k, str) else k):
                (MASK if isinstance(k, str) and _NAME_RE.match(k) and isinstance(v, str) and v
                 and not v.startswith(("(set", MASK)) else scrub_data(v)) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [scrub_data(v) for v in value]
    return scrub(value) if isinstance(value, str) else value


def exposed(text):
    """True if the text holds a registered value or something labelled as a credential or email address."""
    return scrub(text) != text


def strip_user_settings(cfg):
    """Copy of a configuration without credentials/personal settings (what a project may store)."""
    out = copy.deepcopy(cfg or {})
    for section, key in SECRET_KEYS | PERSONAL_KEYS:
        if isinstance(out.get(section), dict):
            out[section].pop(key, None)
    return out


def redacted(cfg):
    """Copy of a configuration safe to show or archive: secrets masked, personal data marked."""
    out = copy.deepcopy(cfg or {})
    for section, key in SECRET_KEYS:
        if isinstance(out.get(section), dict) and out[section].get(key):
            out[section][key] = "*** (redacted)"
    for section, key in PERSONAL_KEYS:
        if isinstance(out.get(section), dict) and out[section].get(key):
            out[section][key] = "(set — not stored)"
    return out


class ScrubFormatter(logging.Formatter):
    """Scrubs the finished log line, so message, arguments and exception tracebacks are all covered."""

    def format(self, record):
        return scrub(super().format(record))
