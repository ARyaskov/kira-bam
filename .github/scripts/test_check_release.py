from pathlib import Path
import subprocess
import tempfile
import tomllib
import unittest
from unittest.mock import patch

from check_release import is_available, main, release_version


class ReleaseTests(unittest.TestCase):
    def test_tag_must_match_the_exact_crate_version(self):
        for version in ("1.2.3", "1.2.3-rc.1"):
            package = {"name": "kira-bam", "version": version}
            for tag in (version, "v" + version):
                self.assertEqual(release_version(package, tag), version)
            for tag in ("v1.2.30", "other", "v1.2.3-rc.2", "v1.2.3\n"):
                with self.assertRaises(ValueError):
                    release_version(package, tag)
        with self.assertRaises(ValueError):
            release_version({"name": "other", "version": "1.2.3"}, "v1.2.3")

    def test_previously_published_and_yanked_versions_are_reserved(self):
        index = (
            b'{"name":"kira-bam","vers":"1.2.2","yanked":true}\n'
            b'{"name":"kira-bam","vers":"1.2.3","yanked":false}\n'
        )
        self.assertFalse(is_available(index, "1.2.2"))
        self.assertFalse(is_available(index, "1.2.3"))
        self.assertTrue(is_available(index, "1.2.4"))

    def test_invalid_index_fails_closed(self):
        for index in (
            b"", b"invalid", b"null", b'{"name":"other","vers":"1.0.0"}',
            b'{"name":"kira-bam","vers":1}',
        ):
            with self.assertRaises(ValueError):
                is_available(index, "1.2.3")

    def test_outputs_for_new_and_repeated_events(self):
        version = tomllib.loads(Path("Cargo.toml").read_text())["package"]["version"]
        index = b'{"name":"kira-bam","vers":"0.0.0"}'
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "github-output"
            for published in (False, True):
                if published:
                    index = b'{"name":"kira-bam","vers":"' + version.encode() + b'"}'
                with (
                    patch.dict("os.environ", GITHUB_REF_NAME="v" + version, GITHUB_OUTPUT=str(output)),
                    patch("check_release.subprocess.check_output", return_value=index),
                ):
                    main()
                lines = output.read_text().splitlines()
                self.assertEqual(lines, [f"version={version}", f"available={str(not published).lower()}"])
                output.unlink()

    def test_registry_failure_stops_the_workflow(self):
        error = subprocess.CalledProcessError(22, "curl")
        with patch("check_release.release_version", return_value="1.2.3"), \
             patch.dict("os.environ", GITHUB_REF_NAME="v1.2.3"), \
             patch("check_release.subprocess.check_output", side_effect=error):
            with self.assertRaises(subprocess.CalledProcessError):
                main()
