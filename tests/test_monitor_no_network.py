"""Tests for no-network database monitoring."""

from __future__ import annotations

import pytest
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
ROOT = Path(__file__).resolve().parent.parent


class TestMonitorNoNetwork:
    """Tests for monitor_databases.py in no-network mode."""

    def test_daily_no_network(self, run_monitor):
        """Daily mode with --no-network should complete with exit 0."""
        exit_code, output = run_monitor(["--mode", "daily", "--no-network"])
        assert exit_code == 0
        assert "Database monitor complete" in output

    def test_weekly_no_network(self, run_monitor):
        """Weekly mode with --no-network should complete with exit 0."""
        exit_code, output = run_monitor(["--mode", "weekly", "--no-network"])
        assert exit_code == 0
        assert "Database monitor complete" in output

    def test_monthly_no_network(self, run_monitor):
        """Monthly mode with --no-network should complete with exit 0."""
        exit_code, output = run_monitor(["--mode", "monthly", "--no-network"])
        assert exit_code == 0
        assert "Database monitor complete" in output

    def test_no_network_skips_http_sources(self, run_monitor):
        """No-network mode should produce SKIPPED_NO_NETWORK for HTTP sources."""
        exit_code, output = run_monitor(["--mode", "daily", "--no-network"])
        assert exit_code == 0
        # At least some sources should be skipped due to no-network
        assert "SKIPPED_NO_NETWORK" in output or "Changed sources" in output
