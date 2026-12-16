"""The game UI can show the disease panel without opening a second window."""

from __future__ import annotations

import unittest
from unittest.mock import patch

from rfproteina.disease import cli, ui


class PanelEmbedTest(unittest.TestCase):
    def test_embed_flag_stays_out_of_the_parser_and_skips_a_new_window(self) -> None:
        seen: list[tuple[list[str], object]] = []

        def fake_run(argv: list[str], **kwargs: object) -> int:
            panel = kwargs["panel"]
            assert isinstance(panel, ui.OptionPanel)
            seen.append((list(argv), panel._opener))
            return 0

        with (
            patch("rfproteina.disease.cli.start_log", return_value=None),
            patch("rfproteina.disease.cli.stop_log"),
            patch("rfproteina.disease.cli._run", side_effect=fake_run),
        ):
            self.assertEqual(cli.main(["--ui", "--panel-embed"]), 0)
            self.assertEqual(cli.main(["--ui"]), 0)

        self.assertEqual(seen[0], (["--ui"], cli._keep_panel_in_place))
        self.assertEqual(seen[1][0], ["--ui"])
        self.assertIsNone(seen[1][1])

    def test_embedded_session_does_not_use_the_system_browser(self) -> None:
        panel = ui.OptionPanel(opener=cli._keep_panel_in_place)
        session = panel._new_session()
        self.assertIs(session._opener, cli._keep_panel_in_place)
        self.assertIsNot(session._opener, ui._open_browser)


if __name__ == "__main__":
    unittest.main()
