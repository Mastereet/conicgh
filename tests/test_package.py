"""Basic import-level smoke test for the package scaffold."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

import conicgh


class PackageSmokeTest(unittest.TestCase):
    def test_project_name(self) -> None:
        self.assertEqual(conicgh.get_project_name(), "conicgh")


if __name__ == "__main__":
    unittest.main()
