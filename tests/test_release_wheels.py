"""Release selection and wheel checks without network access."""

import os
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from zipfile import ZipFile

from scripts import release_wheels as release


@patch.dict(os.environ, GITHUB_REPOSITORY="owner/tmmcore", GITHUB_EVENT_NAME="workflow_dispatch",
            GITHUB_REF="refs/heads/main", GITHUB_SHA="commit")
class ReleaseTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.run = dict(id=17, head_sha="commit", head_branch="main", event="push",
                        status="completed", conclusion="success", path=".github/workflows/python.yml",
                        head_repository={"full_name": "owner/tmmcore"})
        self.artifacts = [dict(name=name, expired=False) for name in release.PLATFORMS]

    @patch.object(release, "api")
    def test_only_successful_main_push_at_tag(self, api):
        for field, value in (("head_sha", "other"), ("event", "pull_request"),
                             ("head_branch", "other"), ("conclusion", "failure"),
                             ("path", "other.yml"), ("head_repository", {"full_name": "fork/tmmcore"})):
            with self.subTest(field=field):
                api.return_value = {"workflow_runs": [{**self.run, field: value}]}
                self.assertIsNone(release.tested_run("commit"))

    @patch.object(release, "api")
    def test_reuse_requires_all_five_artifacts(self, api):
        for expired, expected in ((False, 17), (True, None)):
            self.artifacts[0]["expired"] = expired
            api.side_effect = [{"workflow_runs": [self.run]}, {"artifacts": self.artifacts}]
            self.assertEqual(release.tested_run("commit"), expected)

    @patch.object(release, "api", return_value={"version": "0.6.1"})
    @patch.object(release, "tested_run", return_value=None)
    def test_only_tag_push_can_fall_back_to_building_wheels(self, _run, _api):
        with self.assertRaisesRegex(ValueError, "No complete"):
            release.select_build("v0.6.1", "commit")
        output = self.root / "output"
        with patch.dict(os.environ, GITHUB_EVENT_NAME="push", GITHUB_OUTPUT=str(output)):
            release.select_build("v0.6.1", "commit")
            self.assertIn("run_id=\n", output.read_text())
            with self.assertRaisesRegex(ValueError, "version"):
                release.select_build("v0.6.2", "commit")
            with self.assertRaisesRegex(ValueError, "triggering"):
                release.select_build("v0.6.1", "other")

    def test_dispatch_requires_main(self):
        with patch.dict(os.environ, GITHUB_REF="refs/tags/v0.6.1"):
            with self.assertRaisesRegex(ValueError, "main"):
                release.select_build("v0.6.1", "commit")

    def test_wheel_name_platform_and_metadata(self):
        path = self.root / "tmmcore-0.6.1-py3-none-manylinux2014_x86_64.manylinux_2_28_x86_64.whl"
        platform = release.PLATFORMS["wheels-ubuntu-latest"]
        for version in ("0.6.1", "0.6.0"):
            with ZipFile(path, "w") as archive:
                archive.writestr("tmmcore-0.6.1.dist-info/METADATA", f"Name: tmmcore\nVersion: {version}\n")
            if version == "0.6.1":
                release.check_wheel(path, version, platform)
            else:
                with self.assertRaisesRegex(ValueError, "metadata"):
                    release.check_wheel(path, "0.6.1", platform)
        with self.assertRaisesRegex(ValueError, "Unexpected wheel"):
            release.check_wheel(path, "0.6.1", release.PLATFORMS["wheels-ubuntu-24.04-arm"])
        with self.assertRaisesRegex(ValueError, "each supported platform"):
            release.collect(self.root, "0.6.1", self.root / "dist")
