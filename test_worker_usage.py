"""Worker pickup/failure integration tests; all external services are mocked."""
import builtins
import importlib.util
import os
from pathlib import Path
import sqlite3
import subprocess
import sys
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import Mock, patch

ROOT = Path(__file__).resolve().parent

class TrackingCase(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.env = patch.dict(os.environ, {
            "MAB_USAGE_DIR": str(self.root / "usage"), "MAB_USAGE_NOTIFY": "0",
            "MAB_USAGE_DISABLED": "0", "AWS_EC2_METADATA_DISABLED": "true",
        })
        self.env.start(); self.addCleanup(self.env.stop)

    def load(self, path):
        spec = importlib.util.spec_from_file_location("worker_under_test", ROOT / path)
        worker = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = worker
        real_open = builtins.open
        def local_lock(path, *args, **kwargs):
            if str(path) == "/home/ark/MAB/houndsleuth/houndsleuth.lock":
                path = self.root / "hound.lock"
            return real_open(path, *args, **kwargs)
        with patch("boto3.client", return_value=Mock()), patch("logging.basicConfig"), \
             patch("builtins.open", side_effect=local_lock), patch("atexit.register"):
            spec.loader.exec_module(worker)
        if hasattr(worker, "lock_handle"):
            self.addCleanup(worker.lock_handle.close)
        return worker

    def events(self):
        db = self.root / "usage" / "usage.sqlite3"
        if not db.exists():
            return []
        with sqlite3.connect(db) as conn:
            return conn.execute("SELECT state,detail FROM events ORDER BY id").fetchall()

class LegacyWorkerTests(TrackingCase):
    def setUp(self):
        super().setUp()
        self.worker = self.load("check_and_run.py")

    def test_success_records_pickup_and_completion(self):
        with patch.object(self.worker, "download_folder"), \
             patch.object(self.worker.subprocess, "run"):
            self.worker.process_folder("fegenie-Example123")
        self.assertEqual([e[0] for e in self.events()], ["picked_up", "completed"])

    def test_download_failure_is_recorded_even_though_worker_handles_it(self):
        with patch.object(self.worker, "download_folder", side_effect=RuntimeError("download failed")), \
             patch.object(self.worker.subprocess, "run") as run:
            self.worker.process_folder("fegenie-Example123")
        self.assertEqual([e[0] for e in self.events()], ["picked_up", "failed"])
        self.assertIn("download failed", self.events()[-1][1])
        run.assert_not_called()

    def test_command_failure_is_recorded(self):
        with patch.object(self.worker, "download_folder"), \
             patch.object(self.worker.subprocess, "run", side_effect=subprocess.CalledProcessError(7, ["tool"])):
            self.worker.process_folder("fegenie-Example123")
        self.assertEqual([e[0] for e in self.events()], ["picked_up", "failed"])

    def test_idle_scan_does_not_emit_usage(self):
        name = "find_new_folders" if hasattr(self.worker, "find_new_folders") else "check_for_new_folders"
        with patch.object(self.worker, name, return_value=[]):
            self.worker.main()
        self.assertEqual(self.events(), [])

