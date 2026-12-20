#!/usr/bin/env python3
"""Prepare releases, inspect registries and manage tagged wheel builds."""

import argparse
import concurrent.futures
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
REPO = "jonasson2/varmapack"
WORKFLOW = "python-wheels.yml"
PYTHONS = ("cp310", "cp311", "cp312", "cp313", "cp314")
# Artifact, job name, wheel platform and CPython targets in python-wheels.yml.
MATRIX = {
    "wheels-linux-x86_64": ("Linux x86_64", "manylinux_x86_64", PYTHONS),
    "wheels-linux-aarch64": ("Linux ARM64", "manylinux_aarch64", PYTHONS[:-1]),
    "wheels-linux-aarch64-cp314": ("Linux ARM64 CPython 3.14", "manylinux_aarch64",
                                   ("cp314",)),
    "wheels-macos-arm64": ("macOS ARM64", "macosx_arm64", PYTHONS),
    "wheels-macos-x86_64": ("macOS x86_64", "macosx_x86_64", PYTHONS),
    "wheels-windows-amd64": ("Windows AMD64", "win_amd64", PYTHONS),
}
NUMBER = r"(?:0|[1-9][0-9]*)(?:\.(?:0|[1-9][0-9]*)){2}"
FIELDS = {
    "src/varmapack.h": '#define VARMAPACK_VERSION "@"',
    "python/pyproject.toml": 'version = "@"',
    "r-package/DESCRIPTION": "Version: @",
    "python/uv.lock": r'name = "varmapack"\r?\nversion = "@"',
    "meson.build": r"project\('varmapack', 'c', 'fortran', version : '@', default_options : \[",
    "python/meson.build": "  version: '@',",
    # Replace VERSION last so a retry still knows the original version.
    "VERSION": "@",
}


def output(*args):
    return subprocess.check_output(args, encoding="utf-8").strip()


def run(*args):
    subprocess.run(args, check=True)


def version_number(value):
    if not re.fullmatch(NUMBER, value):
        raise ValueError("Expected X.Y.Z without leading zeros")
    return value


def update_files(changes):
    with tempfile.TemporaryDirectory(dir=".") as tmp:
        for path, content in changes.items():
            staged = Path(tmp) / path
            staged.parent.mkdir(parents=True, exist_ok=True)
            staged.write_bytes(content.encode("utf-8"))
            shutil.copymode(path, staged)
        for path in changes:
            (Path(tmp) / path).replace(path)
    run("scripts/syncpy.sh")
    run("scripts/syncR.sh")


def versions(version, new=None):
    changes = {}
    for name, pattern in FIELDS.items():
        path = Path(name)
        old = path.read_bytes().decode("utf-8")
        field = pattern.replace("@", f"({NUMBER})")
        matches = list(re.finditer(rf"^{field}\r?$", old, re.M))
        if len(matches) != 1:
            raise ValueError(f"Expected one version field in {name}")
        start, end = matches[0].span(1)
        if old[start:end] not in (version, new):
            raise ValueError(f"{name} has {old[start:end]}, expected {version}")
        if new:
            changes[path] = old[:start] + new + old[end:]
    try:
        if new:
            update_files(changes)
        for script in ("scripts/syncpy.sh", "scripts/syncR.sh"):
            run(script, "--check")
    except (OSError, ValueError, subprocess.CalledProcessError, KeyboardInterrupt):
        if new:
            print("Version fields or synced sources may be partially updated.",
                  f"Review git status and retry scripts/set_version.sh {new}.",
                  file=sys.stderr)
        raise
    print("Version fields and source snapshots agree:", new or version)
    print("Review CHANGELOG.md and r-package/NEWS.md.")


def read(url):
    # Use the host's TLS trust store even in an isolated Python environment.
    return output("curl", "-fsSL", "--max-time", "30", url)


def cran():
    url = "https://cran.r-project.org/web/packages/varmapack/DESCRIPTION"
    match = re.search(r"^Version: (\S+)", read(url), re.M)
    if not match:
        raise ValueError("No version in CRAN DESCRIPTION")
    return match[1]


def tagged_commit(version, optional=False):
    tag = "v" + version
    try:
        commit = output("git", "rev-parse", "--verify", "--quiet",
                        f"refs/tags/{tag}^{{commit}}")
    except subprocess.CalledProcessError as error:
        if error.returncode != 1:
            raise
        if optional:
            return None
        raise ValueError(f"Missing local tag {tag}") from error
    if output("git", "show", commit + ":VERSION") != version:
        raise ValueError("Tag and VERSION disagree")
    return commit


def upstream_commit(ref):
    return output("gh", "api", f"repos/{REPO}/commits/refs/{ref}", "--jq", ".sha")


def verified_tag(version):
    commit = tagged_commit(version)
    if upstream_commit("tags/v" + version) != commit:
        raise ValueError("Upstream and local tags disagree")
    return commit


def latest_run(ref, commit, event):
    rows = json.loads(output(
        "gh", "run", "list", "-R", REPO, "--workflow", WORKFLOW, "--event", event,
        "--commit", commit, "--branch", ref, "--limit", "1", "--json",
        "databaseId,headBranch,headSha,event,conclusion,status,url"))
    if not rows:
        return None
    row = rows[0]
    if (row["headBranch"], row["headSha"], row["event"]) != (ref, commit, event):
        raise ValueError(f"Unexpected run for {event} at {ref}")
    return row


def passed_run(ref, commit, event):
    row = latest_run(ref, commit, event)
    if not row or row["conclusion"] != "success":
        raise ValueError(f"No successful latest {event} run at {ref} ({commit})")
    jobs = json.loads(output("gh", "run", "view", str(row["databaseId"]), "-R", REPO,
                             "--json", "jobs"))["jobs"]
    expected = sorted(job for job, _, _ in MATRIX.values())
    if sorted(job["name"] for job in jobs if job["conclusion"] == "success") != expected:
        raise ValueError("Expected all six wheel jobs to pass")
    print(row["url"], commit)
    return str(row["databaseId"])


def trial():
    commit = output("git", "rev-parse", "HEAD")
    if commit != upstream_commit("heads/main"):
        raise ValueError("Candidate HEAD differs from upstream main")
    passed_run("main", commit, "workflow_dispatch")


def tag_and_wheel_status(version, local):
    ref = output("gh", "api", f"repos/{REPO}/git/matching-refs/tags/v{version}",
                 "--jq", f'.[] | select(.ref=="refs/tags/v{version}") | .ref')
    if not ref:
        return "local tag only" if local else "no tag"
    if not local:
        return f"{ref}, no local tag"
    commit = verified_tag(version)
    rows = []
    for event in ("release", "workflow_dispatch"):
        row = latest_run("v" + version, commit, event)
        if row:
            rows.append(f"{event} {row['conclusion'] or row['status']} {row['url']}")
    return f"{ref}, " + (", ".join(rows) or "no runs")


def github_status(version):
    tag = "v" + version
    releases = json.loads(output("gh", "release", "list", "-R", REPO,
                                 "--limit", "100", "--json", "tagName,isDraft,isPrerelease"))
    for item in releases:
        if item["tagName"] == tag:
            if item["isDraft"]:
                return "draft"
            return "prerelease" if item["isPrerelease"] else "published"
    return "not listed among last 100 releases"


INDEXES = {"testpypi": "https://test.pypi.org", "pypi": "https://pypi.org"}


def registry(index, version):
    data = json.loads(read(INDEXES[index] + "/pypi/varmapack/json"))
    files = data["releases"].get(version, [])
    return f"latest {data['info']['version']}, {len(files)} files for {version}"


def status(version):
    print("Local VERSION:", local_version())
    print("Working tree:", output("git", "status", "--short", "--branch"))
    print("HEAD:", output("git", "rev-parse", "HEAD"))
    local = tagged_commit(version, optional=True)
    print("Local tag:", local or "absent")
    out = release_dir(version)
    print("Local artifacts:", out)
    if out.is_dir():
        print("Contents:", ", ".join(sorted(p.name for p in out.iterdir())) or "empty")
    checks = {
        "Upstream main": lambda: upstream_commit("heads/main"),
        f"Tag/wheels v{version}": lambda: tag_and_wheel_status(version, local),
        f"GitHub v{version}": lambda: github_status(version),
        "Open PRs": lambda: output("gh", "pr", "list", "-R", REPO, "--json", "url",
                                   "--jq", ".[].url") or "none",
        "TestPyPI": lambda: registry("testpypi", version),
        "PyPI": lambda: registry("pypi", version),
        "CRAN": cran,
    }
    failed = False
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
        results = {name: pool.submit(check) for name, check in checks.items()}
        for name, result in results.items():
            try:
                print(f"{name:22} {result.result()}")
            except Exception as error:
                print(f"{name:22} unknown ({error})")
                failed = True
    print("Check CRAN confirmation mail and pending submissions before uploading.")
    return int(failed)


def dispatch(version):
    verified_tag(version)
    selector = " ".join(py + "-*" for py in PYTHONS)
    run("gh", "workflow", "run", WORKFLOW, "-R", REPO, "--ref", "v" + version,
        "-f", "build=" + selector)


def release_dir(version):
    return ROOT / "nogit" / ("release-" + version)


def platform_name(tag):
    if tag == "win_amd64":
        return tag
    tag = tag.replace("manylinux2014_", "manylinux_2_17_")
    match = re.fullmatch(r"(manylinux|macosx)_\d+_\d+_(.+)", tag)
    if not match:
        raise ValueError(f"Unexpected platform tag: {tag}")
    return f"{match[1]}_{match[2]}"


def check_wheels(files, version, platforms, pythons=PYTHONS):
    missing = {(py, platform) for py in pythons for platform in platforms}
    for wheel in files:
        match = re.fullmatch(rf"varmapack-{re.escape(version)}-(cp[0-9]+)-\1-(.+)\.whl",
                             wheel.name)
        if not match:
            raise ValueError(f"Unexpected wheel: {wheel.name}")
        # Multiple manylinux policy tags can describe the same architecture.
        tags = {platform_name(tag) for tag in match[2].split(".")}
        if len(tags) != 1:
            raise ValueError(f"Mixed platforms: {wheel.name}")
        key = (match[1], tags.pop())
        if key not in missing:
            raise ValueError(f"Unexpected or duplicate wheel: {wheel.name}")
        metadata = f"varmapack-{version}.dist-info/METADATA"
        with zipfile.ZipFile(wheel) as archive:
            if archive.testzip() or metadata not in archive.namelist():
                raise ValueError(f"Invalid wheel: {wheel.name}")
        missing.remove(key)
    if missing:
        raise ValueError("Missing wheels: " + ", ".join(
            f"{py}-{platform}" for py, platform in sorted(missing)))


def wheels(version, manual=False):
    commit = verified_tag(version)
    dest = release_dir(version) / "wheels"
    if (dest.parent / "SHA256SUMS").exists():
        raise ValueError("Manifest already exists. Restore the recorded wheels.")
    if dest.exists():
        raise ValueError(f"Review existing {dest} before downloading again")
    event = "workflow_dispatch" if manual else "release"
    run_id = passed_run("v" + version, commit, event)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        staged = Path(tmp) / "wheels"
        staged.mkdir()
        folder = Path(tmp) / "artifacts"
        run("gh", "run", "download", run_id, "-R", REPO, "-p", "wheels-*",
            "-D", str(folder))
        if {p.name for p in folder.iterdir()} != MATRIX.keys():
            raise ValueError("Unexpected or missing wheel artifacts")
        for name, (_, platform, pythons) in MATRIX.items():
            files = list((folder / name).iterdir())
            check_wheels(files, version, [platform], pythons)
            for wheel in files:
                wheel.rename(staged / wheel.name)
        staged.rename(dest)
    print("Verified wheel coverage in", dest)


def check_manifest(sums, files, record):
    lines = []
    hashes = {}
    for path in files:
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        hashes[path.name] = digest
        lines.append(f"{digest}  {path.relative_to(sums.parent).as_posix()}\n")
    content = "".join(lines)
    if record:
        # Publish only a complete file, without replacing an existing manifest.
        with tempfile.TemporaryDirectory(dir=sums.parent) as tmp:
            staged = Path(tmp) / sums.name
            staged.write_text(content, encoding="utf-8")
            os.link(staged, sums)
        print("Recorded", sums)
    elif sums.read_text(encoding="utf-8") != content:
        raise ValueError(f"Distributions differ from {sums}")
    else:
        print("Verified", sums)
    return hashes


def check_dist(version, record=False, index=None):
    out = release_dir(version)
    wheel_files = sorted((out / "wheels").iterdir())
    check_wheels(wheel_files, version, {platform for _, platform, _ in MATRIX.values()})
    files = [out / f"varmapack-{version}.tar.gz", *wheel_files]
    hashes = check_manifest(out / "SHA256SUMS", files, record)
    if index:
        data = json.loads(read(f"{INDEXES[index]}/pypi/varmapack/{version}/json"))
        remote = {item["filename"]: item["digests"]["sha256"] for item in data["urls"]}
        if any(hashes.get(k) != v for k, v in remote.items()):
            raise ValueError(f"Unexpected file or differing digest on {index}")
        missing = [str(path) for path in files if path.name not in remote]
        if missing:
            raise ValueError(f"Missing on {index}:\n" + "\n".join(missing))
        print("Verified all files on", index)


def local_version():
    return version_number(Path("VERSION").read_text(encoding="utf-8").strip())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("check")
    commands.add_parser("set-version").add_argument("new", type=version_number)
    commands.add_parser("check-trial")
    actions = {"status": status, "dispatch": dispatch}
    for name in (*actions, "wheels", "check-dist", "check-r"):
        command = commands.add_parser(name)
        command.add_argument("--version", type=version_number, help="defaults to VERSION")
        if name == "wheels":
            command.add_argument("--manual", action="store_true",
                                 help="use the latest manual build on the tag")
        if name in ("check-dist", "check-r"):
            group = command.add_mutually_exclusive_group()
            group.add_argument("--record", action="store_true", help="create the manifest")
            if name == "check-dist":
                group.add_argument("--index", choices=INDEXES, help="verify remote files")
    args = parser.parse_args()
    if args.command in ("set-version", "check"):
        versions(local_version(), getattr(args, "new", None))
        return
    if args.command == "check-trial":
        return trial()
    version = args.version or local_version()
    if args.command == "check-dist":
        return check_dist(version, args.record, args.index)
    if args.command == "check-r":
        out = release_dir(version)
        archive = out / f"varmapack_{version}.tar.gz"
        check_manifest(out / "R-SHA256SUMS", [archive], args.record)
        return
    if args.command == "wheels":
        return wheels(version, args.manual)
    return actions[args.command](version)


if __name__ == "__main__":
    os.chdir(ROOT)
    try:
        sys.exit(main())
    except (ValueError, OSError, subprocess.CalledProcessError, zipfile.BadZipFile) as error:
        sys.exit(str(error))
