"""Language of the current PDF layout, independent of the process locale."""

from collections.abc import Iterator
from contextlib import contextmanager
from contextvars import ContextVar

REPORT_LANGUAGES = ("en", "fr-CA")
_language = ContextVar("report_language", default="en")


@contextmanager
def report_language(language: str) -> Iterator[None]:
    """Scope the choice to one export, including deferred ReportLab callbacks."""
    if language not in REPORT_LANGUAGES:
        raise ValueError("Unsupported report language.")
    token = _language.set(language)
    try:
        yield
    finally:
        _language.reset(token)


def french() -> bool:
    return _language.get() == "fr-CA"


def tr(english: str, quebec_french: str) -> str:
    return quebec_french if french() else english
