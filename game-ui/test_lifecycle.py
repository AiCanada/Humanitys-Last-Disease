"""Desktop launcher regression tests. Never signal real processes."""

import signal
import unittest
from unittest.mock import Mock, patch

from scripts import game_ui_lifecycle as lifecycle


def listener(port: int, pid: int, address: str = "127.0.0.1") -> str:
    return f'LISTEN 0 128 {address}:{port} 0.0.0.0:* users:(("python",pid={pid},fd=3))'


class LauncherTest(unittest.TestCase):
    def setUp(self) -> None:
        self.kill = self.enterContext(patch.object(lifecycle.os, "kill"))
        self.identity = self.enterContext(patch.object(lifecycle, "launcher_identity", return_value="start"))
        self.sockets = self.enterContext(patch.object(lifecycle, "sockets"))
        self.tasks = self.enterContext(patch.object(lifecycle.Path, "glob", return_value=[]))
        self.rows = [listener(4174, 21)]
        self.connections = []
        self.sockets.side_effect = lambda *args: self.rows if args == ("-ltnp",) else self.connections

    def test_running_child_reopens_matching_server_without_stopping_it(self) -> None:
        gone, child = Mock(), Mock()
        gone.read_text.side_effect = FileNotFoundError
        child.read_text.return_value = "78 "
        self.tasks.return_value = [gone, child]
        self.assertEqual(lifecycle.prepare_launch(4174, wait=0), lifecycle.REUSE_EXISTING)
        self.kill.assert_not_called()

    def test_browser_connection_reuses_existing_page(self) -> None:
        self.connections.append('0 0 127.0.0.1:4174 127.0.0.1:5000 users:(("python",pid=21,fd=5))')
        self.assertEqual(lifecycle.prepare_launch(4174), lifecycle.REUSE_EXISTING)
        self.kill.assert_not_called()

    def test_alternate_port_check_never_stops_either_server(self) -> None:
        self.assertEqual(lifecycle.prepare_launch(4175, inspect_only=True), 0)
        self.rows.append(listener(4175, 22))
        self.assertEqual(lifecycle.prepare_launch(4175, inspect_only=True), lifecycle.REUSE_EXISTING)
        self.identity.side_effect = lambda pid: "start" if pid == 21 else None
        with self.assertRaisesRegex(RuntimeError, "another program"):
            lifecycle.prepare_launch(4175, inspect_only=True)
        self.kill.assert_not_called()

    def test_busy_other_port_does_not_prevent_idle_restart(self) -> None:
        self.rows.append(listener(4200, 22))
        self.connections.append("users:((pid=22,fd=7))")
        self.kill.side_effect = lambda *_: self.rows.pop(0)
        self.assertEqual(lifecycle.prepare_launch(4174, wait=0), 0)
        self.kill.assert_called_once_with(21, signal.SIGTERM)
        self.assertEqual(self.rows, [listener(4200, 22)])

    def test_free_port_preserves_other_busy_server(self) -> None:
        self.rows = [listener(4200, 21)]
        self.connections.append("users:((pid=21,fd=7))")
        self.assertEqual(lifecycle.prepare_launch(4174), 0)
        self.kill.assert_not_called()

    def test_foreign_unknown_and_wildcard_owners_are_not_reused(self) -> None:
        self.identity.side_effect = lambda pid: "start" if pid == 21 else None
        for row in (
            listener(4174, 22),
            listener(4174, 21, "0.0.0.0"),
            "LISTEN 0 128 127.0.0.1:4174 0.0.0.0:*",
            listener(4174, 21) + ",pid=22,",
        ):
            with self.subTest(row=row), self.assertRaisesRegex(RuntimeError, "another program"):
                self.rows = [row]
                lifecycle.prepare_launch(4174)
        self.kill.assert_not_called()

    def test_replaced_process_is_not_reused(self) -> None:
        self.identity.side_effect = ["original", "replacement"]
        self.connections.append("users:((pid=21,fd=7))")
        with self.assertRaisesRegex(RuntimeError, "changed"):
            lifecycle.prepare_launch(4174)
        self.kill.assert_not_called()

    def test_work_arriving_after_the_first_scan_prevents_shutdown(self) -> None:
        with (
            patch.object(lifecycle, "busy_launchers", side_effect=[set(), {21}]),
            self.assertRaisesRegex(RuntimeError, "became busy"),
        ):
            lifecycle.prepare_launch(4174, wait=0)
        self.kill.assert_not_called()

    def test_shutdown_timeout_does_not_escalate(self) -> None:
        with self.assertRaisesRegex(RuntimeError, "No forced stop"):
            lifecycle.prepare_launch(4174, wait=0)
        self.kill.assert_called_once_with(21, signal.SIGTERM)
