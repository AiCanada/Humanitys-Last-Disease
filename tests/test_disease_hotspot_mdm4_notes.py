"""Keep a structure of the MDM4 zinc finger distinct from studies of another domain or protein."""

from rfproteina.disease.hotspot_references import match_download


def test_mdm4_external_domain_and_paralog_records_provide_no_selectable_site():
    digest = "aeb96e7e07c93f3fecd9ed25e2f9b5e2d703a63e0b66ce46e5be862b365c1425"
    match = match_download("2CR8", "A", digest)
    assert match is not None and match.interface is None
    domain, paralog = match.notes
    assert domain.url == "https://pubmed.ncbi.nlm.nih.gov/18677113/" and "3DAB" in domain.locator
    assert paralog.url == "https://pmc.ncbi.nlm.nih.gov/articles/PMC4526736/" and "5D–E" in paralog.locator
    assert domain.positions == paralog.positions == ()
    assert match_download("3DAB", "A", digest) is None
    assert match_download("2CR8", "B", digest) is None
    assert match_download("2CR8", "A", "0" * 64) is None
