"""EPA input limits are independent of simulated concentration and failed workers."""

import hashlib

import pytest

from rfproteina.disease import httk_quality as quality
from rfproteina.disease import httk_review
from scripts import install_httk_quality as installer

_REF = "Paini 2020"
_REJECTED = {"status": "untested", "blocker": httk_review.UNAVAILABLE}


def _measured(fraction=0.0001):
    return {"status": "reported", "human_in_vitro": {
        "clint_ul_min_per_million_hepatocytes": 1.0,
        "clint_reference": _REF,
        "fraction_unbound_plasma": fraction,
        "fraction_unbound_plasma_reference": _REF,
    }}


@pytest.mark.parametrize(("clint", "p", "fraction", "passed"), [
    ("1", "", "0.0001", True),
    ("1", "0.05", "0.0001", True),
    ("1", "0", "1", True),
    ("1,0,2,0.05", "0.051", "0.0001,0,1", True),
    ("1,0,2,0.051", "0.05", "0.0001", False),
    ("1", "0.05001", "0.0001", False),
    ("1", "0.05", "0.00009999", False),
    ("1", "0", "0", False),
])
def test_native_input_limits_and_agreement(clint, p, fraction, passed):
    measured = _measured(float(fraction.split(",")[0]))
    values = (clint, _REF, p, fraction, _REF)
    decision, reason = quality.check(measured if passed else _REJECTED, values)
    assert decision is passed and "input quality only" in reason
    if "," in clint:
        assert f"p = {clint.split(',')[3]} " in reason
    elif not p:
        assert "without a reported p-value" in reason
    assert quality.check(_REJECTED if passed else measured, values) is None
    assert quality.check(dict(_REJECTED, blocker="httk_worker_failed"), values) is None


@pytest.mark.parametrize(("position", "bad"), [
    (0, ""), (0, "1,0,2"), (0, "1,2,3,0.2"), (0, "1,0,2,-0.1"),
    (0, "1,0,2,1.1"), (0, "1,0,2,nan"), (0, "inf"), (0, "-1"),
    (1, "unknown"), (2, "-0.1"), (2, "1.1"), (2, "NaN"), (2, "0,0"),
    (3, ""), (3, "0.1,0"), (3, "0.0001,0,1.1"), (3, "0.0001,0.01,1"),
    (3, "-0.1"), (3, "inf"), (3, "nan"), (4, ""), (4, None),
])
def test_invalid_evidence_cannot_produce_an_input_verdict(position, bad):
    values = ["1", _REF, "0.05", "0.0001", _REF]
    values[position] = bad
    for row in (_measured(), _REJECTED):
        assert quality.check(row, tuple(values)) is None


def test_reference_build_filters_conflicts_and_unknown_sources():
    identities = {(letter, letter + "1"): letter for letter in "abcdef"}

    def row(cas, sid, source=_REF):
        return f"{cas}\t{sid}\t1\t{source}\t\t0.1\t{_REF}\n".encode()

    ambiguous = row("a", "a1") + row("a", "other") + row("b", "b1") + row("other", "b1")
    data = ambiguous + row("c", "c1", "unknown") + row("z", "z1") + row("e", "e1") + row("d", "d1")
    assert installer.build_index(data, identities) == row("d", "d1") + row("e", "e1")
    with pytest.raises(ValueError):
        installer.build_index(data + b"truncated\n", identities)


def test_unverified_index_cannot_be_installed_or_reused(monkeypatch, tmp_path):
    path = tmp_path / "assays.tsv"
    data = f"cas\tsid\t1\t{_REF}\t\t0.1\t{_REF}\n".encode()
    monkeypatch.setattr(quality, "index_path", lambda: path)
    monkeypatch.setattr(installer, "export", lambda: data)
    with pytest.raises(ValueError, match="differs"):
        installer.install()
    assert not path.exists()
    monkeypatch.setattr(quality, "INDEX_SHA256", hashlib.sha256(data).hexdigest())
    assert installer.install() == path
    assert quality.load_index() == {("cas", "sid"): ("1", _REF, "", "0.1", _REF)}
    path.write_bytes(data.replace(b"0.1", b"0.2"))
    with pytest.raises(ValueError, match="Unverified"):
        installer.install()
    assert b"0.2" in path.read_bytes()
