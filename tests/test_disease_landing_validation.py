"""The landing form distinguishes a new import from a retry of the previous search."""

import pytest

from rfproteina.disease import cli, ui
from rfproteina.disease.longevity import LONGEVITY_SEARCH_ACTION


@pytest.mark.parametrize("name", ["target_structure", "structures_csv"])
def test_new_upload_on_longevity_retry_defaults_to_import_unless_search_is_explicit(name, tmp_path):
    path = tmp_path / ("test.cif" if name == "target_structure" else "entries.csv")
    path.write_text("data_test\n" if name == "target_structure" else "ID\n1YCR\n", encoding="utf-8")
    fields = {"longevity_search": ["yes"], name: [str(path)]}
    for read in (ui.form_from_fields, ui.draft_from_fields):
        assert not read(fields).longevity_search
        assert read({**fields, "__action": [LONGEVITY_SEARCH_ACTION]}).longevity_search
        assert read({**fields, f"clear_{name}": ["yes"]}).longevity_search
    mixed = ui.form_from_fields({**fields, "__action": [LONGEVITY_SEARCH_ACTION]})
    page = ui.render_options(mixed, include_saved_results=False)
    assert 'name="longevity_search" value="with_uploads"' in page
    assert 'name="disease" value="" required' not in page
    assert ui.form_from_fields({**fields, "longevity_search": ["with_uploads"]}) == mixed


@pytest.mark.parametrize("uploads", [{}, {"target_structure": ["saved.cif"]}])
def test_catalog_without_disease_stays_on_landing_even_with_an_upload(uploads, monkeypatch, tmp_path):
    monkeypatch.setenv("RFD4_KEY_DIR", str(tmp_path / "keys"))
    fields = {"catalog": ["catalog.json"], "disease": ["  "], **uploads}
    pages = []

    def exchange(page):
        pages.append(page)
        if len(pages) == 1:
            return fields
        assert len(pages) == 2
        assert "A catalog needs a disease name." in page
        assert 'name="disease" value="" required' in page
        return {**fields, "disease": ["Asthma"]}

    parser = cli.build_parser()
    args = parser.parse_args(ui.OptionPanel(exchange).collect(["--ui"], parser))
    assert args.disease == "Asthma"
    assert str(args.catalog) == "catalog.json"
