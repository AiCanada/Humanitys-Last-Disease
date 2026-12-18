"""In-memory tests of Game UI attachments. No panel or browser is started."""

from __future__ import annotations

import unittest
from unittest.mock import Mock

if __package__:
    from .attached import AttachedWorkflow
    from .workflow import WorkflowError
else:
    from attached import AttachedWorkflow
    from workflow import WorkflowError


class AttachedWorkflowTest(unittest.TestCase):
    address = ("127.0.0.1", 43210)

    def test_only_a_concrete_loopback_port_is_accepted(self) -> None:
        cancel = Mock()
        for address in (
            ("localhost", 43210),
            ("0.0.0.0", 43210),
            ("127.0.0.2", 43210),
            ("127.0.0.1", 0),
            ("127.0.0.1", 65536),
            ("127.0.0.1", -1),
            ("127.0.0.1", True),
            ("127.0.0.1", "43210"),
        ):
            with self.subTest(address=address), self.assertRaises(ValueError):
                AttachedWorkflow(address, cancel)
        cancel.assert_not_called()

    def test_open_reuses_one_attachment_and_never_exposes_its_address(self) -> None:
        cancel = Mock()
        workflow = AttachedWorkflow(self.address, cancel)
        first = workflow.status()
        self.assertRegex(first["session"], r"^[0-9a-f]{32}$")
        self.assertEqual(
            first,
            {
                "running": True,
                "ready": True,
                "attached": True,
                "url": "/workflow/live/",
                "session": first["session"],
            },
        )
        self.assertEqual(workflow.open(), first)
        self.assertEqual(workflow.upstream(), self.address)
        other = AttachedWorkflow(self.address, cancel)
        self.assertNotEqual(other.open()["session"], first["session"])
        cancel.assert_not_called()

    def test_stop_cancels_once_and_does_not_allow_reopening(self) -> None:
        cancel = Mock()
        workflow = AttachedWorkflow(self.address, cancel)
        stopped = {"attached": True, "running": False, "ready": False, "url": ""}
        self.assertEqual(workflow.stop(), stopped)
        self.assertEqual(workflow.status(), stopped)
        self.assertIsNone(workflow.upstream())
        with self.assertRaisesRegex(WorkflowError, "closed"):
            workflow.open()
        self.assertEqual(workflow.stop(), stopped)
        cancel.assert_called_once_with()

    def test_busy_stop_keeps_the_original_binding_for_retry(self) -> None:
        cancel = Mock(side_effect=[ValueError("busy on 127.0.0.1:43210"), None])
        workflow = AttachedWorkflow(self.address, cancel)
        original = workflow.open()
        with self.assertRaisesRegex(WorkflowError, "busy") as caught:
            workflow.stop()
        self.assertNotIn("127.0.0.1", str(caught.exception))
        self.assertEqual(workflow.open(), original)
        self.assertEqual(workflow.upstream(), self.address)
        self.assertFalse(workflow.stop()["running"])
        self.assertEqual(cancel.call_count, 2)
