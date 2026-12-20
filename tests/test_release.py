"""Offline checks for release preparation, recovery and wheel selection."""

from contextlib import redirect_stderr, redirect_stdout
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
import zipfile
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import release


class Versions(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.addCleanup(os.chdir, Path.cwd())
        os.chdir(tmp.name)
        for name in (*release.FIELDS, "LICENSE", "scripts/syncpy.sh", "scripts/syncR.sh",
                     "scripts/process-markdown.py", "python/docs/math.md",
                     "python/docs/math-v0.2-draft.md"):
            Path(name).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(ROOT / name, name)
        Path("r-package/inst").mkdir()
        self.old = release.local_version()
        self.new = ("1" if self.old[0] != "1" else "2") + self.old[1:]
        quiet = patch.object(release, "run", self.run_sync)
        quiet.start()
        self.addCleanup(quiet.stop)

    def bump(self):
        with redirect_stdout(io.StringIO()):
            release.versions(release.local_version(), self.new)
            release.versions(release.local_version())
        self.assertEqual(release.local_version(), self.new)

    def test_same_size_and_timestamp(self):
        # Give the new header the same mtime as both existing copies.
        header = Path("src/varmapack.h")
        self.run_sync("scripts/syncpy.sh")
        self.run_sync("scripts/syncR.sh")
        timestamp = header.stat().st_mtime_ns
        replace = Path.replace

        def same_time(path, dest):
            if dest == header:
                os.utime(path, ns=(timestamp, timestamp))
            return replace(path, dest)

        with patch.object(Path, "replace", same_time):
            self.bump()

    @staticmethod
    def run_sync(*args):
        subprocess.run(args, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, check=True)

    def test_interrupted_replace_and_sync(self):
        replace = Path.replace

        def interrupt(path, dest):
            if dest == Path("python/pyproject.toml"):
                raise OSError("interrupted")
            return replace(path, dest)

        with redirect_stderr(io.StringIO()):
            with patch.object(Path, "replace", interrupt), self.assertRaises(OSError):
                self.bump()
            self.assertEqual(release.local_version(), self.old)
            with patch.object(release, "run", side_effect=OSError), \
                 self.assertRaises(OSError):
                self.bump()
            self.assertEqual(release.local_version(), self.new)
        self.bump()

    def test_mismatch_before_writes(self):
        Path("meson.build").write_text("  version: '99.99.99',\n", encoding="utf-8")
        header = Path("src/varmapack.h").read_bytes()
        with self.assertRaisesRegex(ValueError, "meson.build"):
            self.bump()
        self.assertEqual(Path("src/varmapack.h").read_bytes(), header)
        for invalid in ("01.2.3", "1.02.3", "1.2.03", "1.2", "1a2b3"):
            with self.assertRaises(ValueError):
                release.version_number(invalid)

    def test_untagged(self):
        subprocess.run(["git", "init", "-q"], check=True)
        self.assertIsNone(release.tagged_commit(self.new, optional=True))
        with self.assertRaisesRegex(ValueError, "Missing local tag"):
            release.tagged_commit(self.new)

    def test_stale_copy_detected_without_writes(self):
        self.bump()
        Path("src/example.c").write_text("/* new source */\n")
        with self.assertRaises(subprocess.CalledProcessError):
            release.versions(self.new)
        self.assertFalse(Path("python/src/example.c").exists())


class Wheels(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.enterContext(patch.object(release, "ROOT", Path(tmp.name)))
        self.enterContext(redirect_stdout(io.StringIO()))
        self.version = "1.2.3"
        self.out = release.release_dir(self.version)
        self.row = dict(headSha="abc", headBranch="v1.2.3", event="release",
                        databaseId=42, conclusion="success", url="run-url")
        self.jobs = [dict(name=job, conclusion="success")
                     for job, _, _ in release.MATRIX.values()]

    def test_local_tag_only(self):
        with patch.object(release, "output", return_value="") as lookup, \
             patch.object(release, "verified_tag") as verify:
            self.assertEqual(release.tag_and_wheel_status(self.version, "abc"),
                             "local tag only")
            verify.assert_not_called()
            lookup.side_effect = subprocess.CalledProcessError(1, "gh")
            with self.assertRaises(subprocess.CalledProcessError):
                release.tag_and_wheel_status(self.version, "abc")

    def test_wrong_tag_commit_or_event(self):
        for key in ("headSha", "headBranch", "event"):
            row = dict(self.row, **{key: "unexpected"})
            with patch.object(release, "output", return_value=json.dumps([row])), \
                 self.assertRaisesRegex(ValueError, "Unexpected run"):
                release.latest_run("v1.2.3", "abc", "release")

    def test_missing_job(self):
        with patch.object(release, "latest_run", return_value=self.row), \
             patch.object(release, "output", return_value=json.dumps({"jobs": self.jobs[:-1]})), \
             self.assertRaisesRegex(ValueError, "six wheel jobs"):
            release.passed_run("v1.2.3", "abc", "release")

    def test_failed_latest_run_blocks_download(self):
        row = dict(self.row, conclusion="failure")
        with patch.object(release, "latest_run", return_value=row), \
             patch.object(release, "verified_tag", return_value="abc"), \
             patch.object(release, "run") as download, self.assertRaises(ValueError):
            release.wheels(self.version)
        download.assert_not_called()

    def test_mismatched_upstream_tag_blocks_dispatch(self):
        with patch.object(release, "tagged_commit", return_value="abc"), \
             patch.object(release, "upstream_commit", return_value="def"), \
             patch.object(release, "run") as run, self.assertRaises(ValueError):
            release.dispatch(self.version)
        run.assert_not_called()

    def download(self, *args):
        folder = Path(args[-1])
        for name, (_, platform, pythons) in release.MATRIX.items():
            (folder / name).mkdir(parents=True)
            tag = platform.replace("macosx", "macosx_11_0").replace(
                "manylinux", "manylinux_2_28")
            if tag.endswith("aarch64"):
                tag += ".manylinux2014_aarch64"
            for py in pythons:
                path = folder / name / f"varmapack-1.2.3-{py}-{py}-{tag}.whl"
                with zipfile.ZipFile(path, "w") as archive:
                    archive.writestr("varmapack-1.2.3.dist-info/METADATA", "Version: 1.2.3")

    def test_incomplete_download_is_retryable(self):
        def incomplete(*args):
            self.download(*args)
            next(Path(args[-1]).glob("wheels-linux-aarch64-cp314/*.whl")).unlink()

        with patch.object(release, "verified_tag", return_value="abc"), \
             patch.object(release, "passed_run", return_value="42") as verify, \
             patch.object(release, "run") as download:
            download.side_effect = incomplete
            with self.assertRaisesRegex(ValueError, "cp314-manylinux_aarch64"):
                release.wheels(self.version)
            verify.assert_called_once_with("v1.2.3", "abc", "release")
            self.assertEqual(list(self.out.iterdir()), [])
            download.side_effect = self.download
            release.wheels(self.version, manual=True)
            verify.assert_called_with("v1.2.3", "abc", "workflow_dispatch")
            self.assertEqual(len(list((self.out / "wheels").iterdir())), 25)
            with self.assertRaisesRegex(ValueError, "existing"):
                release.wheels(self.version)

    def test_interrupted_manifest_is_retryable(self):
        def interrupt(path, content, **kwargs):
            path.write_bytes(content[:8].encode())
            raise KeyboardInterrupt()

        self.out.mkdir(parents=True)
        sums = self.out / "R-SHA256SUMS"
        archive = self.out / "varmapack_1.2.3.tar.gz"
        archive.write_bytes(b"candidate")
        with patch.object(Path, "write_text", interrupt), self.assertRaises(KeyboardInterrupt):
            release.check_manifest(sums, [archive], record=True)
        self.assertEqual(list(self.out.iterdir()), [archive])
        release.check_manifest(sums, [archive], record=True)
        release.check_manifest(sums, [archive], record=False)
        self.assertTrue(sums.read_text().endswith("  varmapack_1.2.3.tar.gz\n"))

    def test_original_files_required_for_upload(self):
        with patch.object(release, "verified_tag", return_value="abc"), \
             patch.object(release, "passed_run", return_value="42"), \
             patch.object(release, "run", self.download):
            release.wheels(self.version)
        sdist = self.out / "varmapack-1.2.3.tar.gz"
        sdist.touch()
        release.check_dist(self.version, record=True)
        release.check_dist(self.version)
        digest, path = (self.out / "SHA256SUMS").read_text().splitlines()[1].split()
        item = {"filename": Path(path).name, "digests": {"sha256": digest}}
        with patch.object(release, "read", return_value=json.dumps({"urls": [item]})), \
             self.assertRaisesRegex(ValueError, "Missing on testpypi") as error:
            release.check_dist(self.version, index="testpypi")
        missing = str(error.exception).splitlines()[1:]
        self.assertEqual(set(missing), {str(sdist)} | {
            str(p) for p in (self.out / "wheels").iterdir() if p.name != item["filename"]})
        item["digests"]["sha256"] = "wrong"
        with patch.object(release, "read", return_value=json.dumps({"urls": [item]})), \
             self.assertRaisesRegex(ValueError, "differing digest"):
            release.check_dist(self.version, index="testpypi")
        sdist.write_bytes(b"rebuilt")
        with self.assertRaises(FileExistsError):
            release.check_dist(self.version, record=True)
        with self.assertRaisesRegex(ValueError, "differ"):
            release.check_dist(self.version)


if __name__ == "__main__":
    unittest.main()
