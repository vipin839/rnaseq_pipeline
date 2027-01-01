"""Terminal output and prompts. All user interaction goes through here."""
import codecs
import logging
import os
import select
import shutil
import signal
import sys
import textwrap
import threading

from . import UserAbort, logger
from .secrets import scrub

log = logging.getLogger("rnaseq")

_COLORS = {
    "INFO": "\033[36m", "OK": "\033[32m", "WARNING": "\033[33m", "ERROR": "\033[31m",
    "FAILED": "\033[31;1m", "RUNNING": "\033[34m", "SKIPPED": "\033[90m", "ACTION": "\033[35m",
    "DRY-RUN": "\033[95m",
}
_RESET = "\033[0m"
_LEVELS = {"WARNING": logging.WARNING, "ERROR": logging.ERROR, "FAILED": logging.ERROR}

VERBOSE = False

# headless.Session while a headless run is active (answers come from the decisions file, not the keyboard)
HEADLESS = None


# characters of our own texts that a terminal without UTF-8 cannot show
_PLAIN = {"\u2014": "-", "\u2013": "-", "\u2192": "->", "\u2265": ">=", "\u2264": "<=", "\u00d7": "x", "\u2026": "...",
          "\u00b7": "-", "\u2248": "~", "\u2212": "-", "\u2018": "'", "\u2019": "'", "\u201c": '"', "\u201d": '"',
          "\u21d2": "=>", "\u00b5": "u"}


def _plain(e):
    if not isinstance(e, UnicodeEncodeError):
        return "\ufffd", e.end
    return "".join(_PLAIN.get(c, "?") for c in e.object[e.start:e.end]), e.end


codecs.register_error("rnaseq_plain", _plain)


def prepare_streams():
    """A terminal or pipe that cannot show a character gets a plain one; it never stops the program."""
    for s in (sys.stdout, sys.stderr, sys.stdin):
        try:
            s.reconfigure(errors="rnaseq_plain")
        except (AttributeError, ValueError, OSError):
            pass


def _use_color():
    return sys.stdout.isatty() and not os.environ.get("NO_COLOR") and os.environ.get("TERM") != "dumb"


def strong(text):
    return f"\033[1m{text}{_RESET}" if _use_color() else text


def fill(text, first="", rest=""):
    """Wrap for a terminal. Text for files and pipes stays on one line, so that programs can read it; words such as
    paths are never cut, so that they can be copied."""
    text = scrub(str(text))
    if not sys.stdout.isatty():
        return first + text
    return "\n".join(textwrap.fill(line, max(width(), 30), initial_indent=first if i == 0 else rest,
                                   subsequent_indent=rest, break_long_words=False, break_on_hyphens=False)
                     for i, line in enumerate(text.split("\n"))) or first


def status(tag, message):
    """Print '[TAG] message' and log it."""
    tag = tag.upper()
    label = f"[{tag}]"
    if _use_color() and tag in _COLORS:
        label = f"{_COLORS[tag]}{label}{_RESET}"
    message = scrub(str(message))
    shown = fill(message, " " * (len(tag) + 3), "  ")[len(tag) + 3:]     # the label is added after wrapping
    print(f"{label} {shown}", flush=True)
    log.log(_LEVELS.get(tag, logging.INFO), "[%s] %s", tag, message)
    if HEADLESS is not None:
        HEADLESS.message(tag, message)


def event(type_, **fields):
    """Machine-readable progress event (headless runs only; no output in the terminal)."""
    if HEADLESS is not None:
        HEADLESS.emit(type_, **fields)


def info(m): status("INFO", m)
def ok(m): status("OK", m)
def warn(m): status("WARNING", m)
def error(m): status("ERROR", m)
def failed(m): status("FAILED", m)
def running(m): status("RUNNING", m)
def skipped(m): status("SKIPPED", m)
def action(m): status("ACTION", m)


def debug(message):
    log.debug(message)
    if VERBOSE:
        print(f"[DEBUG] {message}", flush=True)


def width():
    return min(shutil.get_terminal_size((80, 20)).columns, 100)


def rule(char="-"):
    print(char * width())


def header(title, subtitle=None):
    print()
    rule("=")
    print(title.center(width()).rstrip())
    if subtitle:
        print(subtitle.center(width()).rstrip())
    rule("=")


def section(title):
    print()
    print(title)
    rule("-")


def kv(pairs, indent=0):
    if not pairs:
        return
    w = max(len(str(k)) for k, _ in pairs)
    for k, v in pairs:
        lead = " " * indent + f"{str(k) + ':':<{w + 1}} "
        print(fill(v, lead, " " * (len(lead) if width() - len(lead) >= 35 else indent + 4)))


def table(rows, headers, max_col=40):
    if not rows:
        print("  (none)")
        return
    cells = [[str(c) if c is not None else "" for c in r] for r in rows]
    cells = [[c if len(c) <= max_col else c[: max_col - 3] + "..." for c in r] for r in cells]
    widths = [max(len(h), *(len(r[i]) for r in cells)) for i, h in enumerate(headers)]
    if sys.stdout.isatty() and sum(widths) + 2 * len(widths) - 2 > shutil.get_terminal_size((80, 20)).columns:
        for r in cells:                          # too wide for this window: one value per line
            print(fill(r[0], f"- {headers[0]}: ", "    "))
            for h, c in zip(headers[1:], r[1:]):
                if c:
                    print(fill(c, f"    {h}: ", "      "))
        return
    fmt = "  ".join(f"{{:<{w}}}" for w in widths)
    print(fmt.format(*headers).rstrip())
    print("  ".join("-" * w for w in widths))
    for r in cells:
        print(fmt.format(*r).rstrip())


def _wait_for_line():
    """Sleep until a line was typed or a signal came. input() alone loses a signal that arrives in the instant between
    printing the question and sleeping (Ctrl+C or a stop request then has no effect until the next key); the wake-up pipe
    keeps it."""
    r, w = os.pipe()
    os.set_blocking(r, False)
    os.set_blocking(w, False)
    before = signal.set_wakeup_fd(w, warn_on_full_buffer=False)
    try:
        while sys.stdin.fileno() not in select.select([sys.stdin.fileno(), r], [], [])[0]:
            os.read(r, 64)                # the handler of the signal has run by now; it raises if the program shall stop
    finally:
        signal.set_wakeup_fd(before)
        os.close(r)
        os.close(w)


def _input(prompt):
    try:
        if sys.stdin is not None and sys.stdin.isatty() and threading.current_thread() is threading.main_thread():
            print(prompt, end="", flush=True)
            _wait_for_line()
            return input()
        return input(prompt)
    except EOFError:
        print()
        raise UserAbort("input closed") from None


def ask(prompt, default=None, validator=None, allow_empty=False, key=None):
    """Ask for free text. validator(value) returns the cleaned value or raises ValueError.

    key: the headless decision key (see headless.DECISION_KEYS); required for prompts reachable in headless runs."""
    if HEADLESS is not None:
        return HEADLESS.answer("text", key, prompt, default=default,
                               validate=(lambda v: validator(v.strip())) if validator else None)
    suffix = f" [{default}]" if default not in (None, "") else ""
    while True:
        raw = _input(f"{prompt}{suffix}: ").strip()
        if not raw and default is not None:
            raw = str(default)
        if not raw and not allow_empty:
            print("  A value is required.")
            continue
        if validator:
            try:
                return validator(raw)
            except ValueError as e:
                print(f"  Invalid: {e}")
                continue
        return raw


def ask_yes_no(prompt, default=False, key=None, extra=None):
    if HEADLESS is not None:
        return HEADLESS.answer("yes_no", key, prompt, default=default, extra=extra)
    hint = "[Y/n]" if default else "[y/N]"
    while True:
        raw = _input(f"{prompt} {hint}: ").strip().lower()
        if not raw:
            return default
        if raw in ("y", "yes"):
            return True
        if raw in ("n", "no"):
            return False
        print("  Please answer y or n.")


def choose(title, options, prompt="Select", default=None, key=None, allowed=None, extra=None, groups=None):
    """Numbered menu. Returns the 0-based index of the chosen option. groups: {index: heading printed before it}.

    allowed: in headless mode, the option indices a caller may choose (e.g. not "review again")."""
    if HEADLESS is not None:
        return HEADLESS.answer("choose", key, title or prompt, options=list(options), default=default,
                               allowed=allowed, extra=extra)
    if title:
        section(title)
    for i, opt in enumerate(options, 1):
        if groups and i - 1 in groups:
            print(f"\n {groups[i - 1]}")
        print(fill(opt, f"  {i:>{len(str(len(options)))}}. ", "      "))
    rule("-")
    while True:
        d = f" [{default + 1}]" if default is not None else ""
        raw = _input(f"{prompt}{d}: ").strip()
        if not raw and default is not None:
            return default
        if raw.isdigit() and 1 <= int(raw) <= len(options):
            return int(raw) - 1
        print(f"  Enter a number between 1 and {len(options)}.")


def choose_many(prompt, items, key=None):
    """Select a subset: 'all', or comma/range list like '1,3-5'. Returns list of indices."""
    if HEADLESS is not None:
        return HEADLESS.answer("choose_many", key, prompt, options=list(items))
    for i, it in enumerate(items, 1):
        print(f"  {i}. {it}")
    while True:
        raw = _input(f"{prompt} (e.g. all, 1,3-5): ").strip().lower()
        if raw in ("", "all", "a"):
            return list(range(len(items)))
        try:
            idx = set()
            for part in raw.split(","):
                part = part.strip()
                if "-" in part:
                    a, b = part.split("-", 1)
                    idx.update(range(int(a) - 1, int(b)))
                else:
                    idx.add(int(part) - 1)
            if not idx or min(idx) < 0 or max(idx) >= len(items):
                raise ValueError
            return sorted(idx)
        except ValueError:
            print("  Invalid selection.")


def explain(what, why, consequence, options=None):
    """Context shown before a scientific decision: what is decided, why it matters, what follows."""
    if HEADLESS is not None:
        HEADLESS.note_explain({"decision": what, "why": why, "consequence": consequence, "options": options})
    print()
    kv([("Decision", what), ("Why it matters", why)] + ([("Options", options)] if options else [])
       + [("Consequence", consequence)])
    print()


def pause():
    if HEADLESS is not None:
        return
    _input("Press Enter to continue...")


STAGE_TITLES = {}   # stage tag -> "STEP n: TITLE"; filled by workflow (ui must not import it)


def explain_failure(err):
    """Print a structured failure block for a PipelineError."""
    print()
    rule("!")
    print("STATUS: FAILED")
    pairs = []
    if getattr(err, "stage", None):
        pairs.append(("Stage", STAGE_TITLES.get(err.stage, err.stage)))
    if getattr(err, "sample", None):
        pairs.append(("Sample", err.sample))
    pairs.append(("Problem", scrub(str(err))))
    if getattr(err, "cause", None):
        pairs.append(("Likely cause", scrub(str(err.cause))))
    if getattr(err, "remedy", None):
        pairs.append(("Recommended action", scrub(str(err.remedy))))
    stage = getattr(err, "stage", None)
    impact = getattr(err, "impact", None) or (
        "no checkpoint was written for this step and its outputs are not used; earlier completed steps are kept"
        if stage else "nothing in the project was changed")
    retry = getattr(err, "retry", None) or (
        "safe after fixing the cause above; resuming repeats only this step (and the steps after it), nothing "
        "already completed is lost" if stage else "yes, after fixing the cause above")
    pairs += [("Impact", scrub(str(impact))), ("Retry", scrub(str(retry)))]
    where = logger.logs_dir()
    if where is not None:
        own = where / str(stage) if stage else None
        pairs.append(("Log files", str(own if own is not None and own.is_dir() else where / "pipeline_errors.log")))
    kv(pairs)
    rule("!")
    if HEADLESS is not None:
        HEADLESS.last_error = {"stage": stage, "sample": getattr(err, "sample", None), "problem": scrub(str(err)),
                               "cause": scrub(str(err.cause)) if getattr(err, "cause", None) else None,
                               "remedy": scrub(str(err.remedy)) if getattr(err, "remedy", None) else None,
                               "impact": scrub(str(impact)), "retry": scrub(str(retry))}
    log.error("FAILED stage=%s sample=%s problem=%s cause=%s remedy=%s impact=%s retry=%s",
              getattr(err, "stage", None), getattr(err, "sample", None), err,
              getattr(err, "cause", None), getattr(err, "remedy", None), impact, retry)
