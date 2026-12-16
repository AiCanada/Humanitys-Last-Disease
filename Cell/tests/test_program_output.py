"""Terminal output and status polling, without starting a program."""

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from cell_program import MAX_BATCH, MAX_LINE_CHARS, MAX_LINES, Program


class ProgramOutputTest(unittest.TestCase):
    def setUp(self) -> None:
        self.program = Program(distro="", repo="", command="")

    def test_output_after_rollover_and_relay_reset(self) -> None:
        entries = [str(i) for i in range(MAX_LINES + MAX_BATCH + 3)]
        self.program._feed("\n".join(entries) + "\npartial")
        end = len(entries)
        for since in (-1, 0, end - MAX_BATCH - 1, end - MAX_BATCH, end - 3, end, end + 1):
            with self.subTest(since=since):
                start = 0 if since > end else max(since, 0)
                self.assertEqual(
                    self.program.output(since),
                    {
                        "lines": entries[start:][-MAX_BATCH:],
                        "partial": "partial",
                        "next": end,
                        "reset": since > end,
                    },
                )
        self.program._feed(" line\n\n")
        self.assertEqual(self.program.output(end)["lines"], ["partial line", ""])

    def test_each_chunk_boundary_preserves_terminal_output(self) -> None:
        text = "CELL-PID 23\n\x1b[31mred\x1b[0m  \r\n10%\r30%\r\r\nCELL-PID 42\npartial  \r"
        for split in range(len(text) + 1):
            with self.subTest(split=split):
                program = Program(distro="", repo="", command="")
                program._feed(text[:split])
                program._feed(text[split:])
                self.assertEqual(
                    program.output(0),
                    {
                        "lines": ["red", "30%", "CELL-PID 42"],
                        "partial": "partial  ",
                        "next": 3,
                        "reset": False,
                    },
                )
                self.assertEqual(program._linux_pid, 23)
                program._feed("replacement")
                self.assertEqual(program.output(3)["partial"], "replacement")

    def test_partial_keeps_its_tail_and_completed_line_keeps_its_head(self) -> None:
        full = "x" * MAX_LINE_CHARS
        self.program._feed("old")
        self.program._feed(full)
        self.assertEqual(self.program.output(0)["partial"], full)
        self.program._feed("more\n\x1b[32mnext")
        self.assertEqual(self.program.output(0)["lines"], [full])
        self.assertEqual(self.program.output(1)["partial"], "next")
