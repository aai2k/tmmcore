"""Find the tested Python build for a release tag and check its wheels."""

import json
import os
import re
import shutil
import subprocess
import sys
from email.parser import BytesParser
from pathlib import Path
from zipfile import ZipFile


PLATFORMS = {
    "wheels-ubuntu-latest": r"manylinux(?:\d+|_\d+_\d+)_x86_64",
    "wheels-ubuntu-24.04-arm": r"manylinux(?:\d+|_\d+_\d+)_aarch64",
    "wheels-windows-latest": r"win_amd64",
    "wheels-macos-15-intel": r"macosx_\d+_\d+_x86_64",
    "wheels-macos-latest": r"macosx_\d+_\d+_arm64",
}


def api(path):
    repo = os.environ["GITHUB_REPOSITORY"]
    return json.loads(subprocess.check_output([
        "gh", "api", f"repos/{repo}/{path}", "-H", "Accept: application/vnd.github.raw+json"
    ]))


def tested_run(commit):
    query = f"event=push&branch=main&status=success&head_sha={commit}"
    runs = api(f"actions/workflows/python.yml/runs?{query}")["workflow_runs"]
    for run in runs:
        if (run["head_sha"] != commit or run["head_branch"] != "main"
                or run["event"] != "push" or run["status"] != "completed"
                or run["conclusion"] != "success" or run["path"] != ".github/workflows/python.yml"
                or run["head_repository"]["full_name"] != os.environ["GITHUB_REPOSITORY"]):
            continue
        artifacts = api(f"actions/runs/{run['id']}/artifacts")["artifacts"]
        names = {a["name"] for a in artifacts if not a["expired"]}
        if PLATFORMS.keys() <= names:
            return run["id"]
    return None


def select_build(tag, commit):
    manual = os.environ["GITHUB_EVENT_NAME"] == "workflow_dispatch"
    if manual and os.environ["GITHUB_REF"] != "refs/heads/main":
        raise ValueError("Dispatch Python releases from main")
    if not manual and commit != os.environ["GITHUB_SHA"]:
        raise ValueError("Tag no longer points to the triggering commit")
    version = api(f"contents/package.json?ref={commit}")["version"]
    if tag != f"v{version}":
        raise ValueError("Release tag must match the package version")
    run_id = tested_run(commit)
    if manual and not run_id:
        raise ValueError("No complete, successful Python build on main for this tag")
    print(f"{tag} at {commit}: " + (f"reusing run {run_id}" if run_id else "building wheels"))
    with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as outputs:
        print(f"version={version}\ncommit={commit}\nrun_id={run_id or ''}", file=outputs)


def check_wheel(path, version, platform):
    prefix = f"tmmcore-{version}-py3-none-"
    tags = path.stem.removeprefix(prefix).split(".")
    if (path.suffix != ".whl" or not path.name.startswith(prefix)
            or not all(re.fullmatch(platform, tag) for tag in tags)):
        raise ValueError(f"Unexpected wheel {path}")
    with ZipFile(path) as wheel:
        metadata = BytesParser().parsebytes(wheel.read(f"tmmcore-{version}.dist-info/METADATA"))
    if metadata["Name"] != "tmmcore" or metadata["Version"] != version:
        raise ValueError(f"Wrong package metadata in {path}")


def collect(source, version, destination):
    if {entry.name for entry in source.iterdir()} != PLATFORMS.keys():
        raise ValueError("Expected one artifact for each supported platform")
    destination.mkdir()
    for name, platform in PLATFORMS.items():
        (path,) = (source / name).iterdir()
        check_wheel(path, version, platform)
        shutil.copyfile(path, destination / path.name)
        print(f"Checked {path.name}")


def main():
    tag = os.environ["RELEASE_TAG"]
    if not re.fullmatch(r"v[0-9]+\.[0-9]+\.[0-9]+", tag):
        raise ValueError("Expected vX.Y.Z")
    commit = api(f"commits/refs/tags/{tag}")["sha"]
    if len(sys.argv) == 1:
        select_build(tag, commit)
    else:
        if commit != os.environ["RELEASE_COMMIT"]:
            raise ValueError("Release tag moved since build selection")
        collect(Path(sys.argv[1]), tag[1:], Path("dist"))


if __name__ == "__main__":
    main()
