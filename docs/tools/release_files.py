"""The files of a release: a wheel and a source package.  Run by .github/workflows/release.yml.

    python docs/tools/release_files.py prepare build/source --tag v1.9.0      the source of that tag, ready to build
    python -m build --outdir build/files build/source
    python docs/tools/release_files.py check build/files --tag v1.9.0         are they what they should be?
    python docs/tools/release_files.py try build/source/tests                 the installed software: version, viewer, sample harbor

Without --tag the commit that is checked out is used (a trial).

The source is taken with `git archive`, which writes the commit into the software (a plain copy would say "commit unknown").  Links and
pictures of the README are written out in full in that copy, as the Python Package Index shows the README without the rest of the repository.

Author: Keith Roberts.
"""
from __future__ import annotations

import argparse
import io
import re
import subprocess
import sys
import tarfile
import time
import urllib.request
import zipfile
from pathlib import Path

HOME = "krober10nd/OceanMeshStudio"
PICTURES = (".png", ".jpg", ".jpeg", ".gif", ".svg", ".webp")
RELATIVE = re.compile(r"\]\((?![a-z][a-z0-9+.-]*:|#|//)([^)\s]+)\)", re.I)          # ](docs/hero.png), but not ](https://...) or ](#part)


def full_links(text, ref):
    """The text (Markdown) with its relative links and pictures written out in full, as they are at ref."""
    def full(m):
        to = m[1][2:] if m[1].startswith("./") else m[1]
        if to.split("#")[0].lower().endswith(PICTURES):
            return f"](https://raw.githubusercontent.com/{HOME}/{ref}/{to})"
        return f"](https://github.com/{HOME}/blob/{ref}/{to})"
    return RELATIVE.sub(full, text)


def version_of(source):
    """The version written in the software, without running it."""
    m = re.search(r'^__version__ = "([^"]+)"$', (Path(source) / "oceanmeshstudio" / "__init__.py").read_text(encoding="utf-8"), re.M)
    if not m:
        raise SystemExit("no __version__ in oceanmeshstudio/__init__.py")
    return m[1]


def agree(tag, version):
    if tag and tag != "v" + version:
        raise SystemExit(f"The tag is {tag}, but the software's version is {version}: nothing is made. Either the tag should be v{version}, "
                         "or __version__ in oceanmeshstudio/__init__.py was not raised before the release.")


def prepare(out, tag="", repo="."):
    """The source of a tag (or of the commit checked out) in the folder out.  Returns its version and commit."""
    out = Path(out)
    if out.exists() and any(out.iterdir()):
        raise SystemExit(f"{out} is not empty")
    ref = f"refs/tags/{tag}" if tag else "HEAD"
    git = lambda *a: subprocess.run(["git", "-C", str(repo), *a], check=True, stdout=subprocess.PIPE).stdout
    commit = git("rev-parse", "--verify", ref + "^{commit}").decode().strip()
    out.mkdir(parents=True, exist_ok=True)
    with tarfile.open(fileobj=io.BytesIO(git("archive", "--format=tar", commit))) as t:
        t.extractall(out, **({"filter": "data"} if hasattr(tarfile, "data_filter") else {}))
    version = version_of(out)
    agree(tag, version)
    readme = out / "README.md"
    readme.write_bytes(full_links(readme.read_text(encoding="utf-8"), tag or commit).encode("utf-8"))
    return version, commit


def check(files, tag=""):
    """One wheel and one source package of the same version, which know their commit and have no relative links left."""
    files = Path(files)
    names = sorted(p.name for p in files.iterdir())
    wheels, sources = list(files.glob("*.whl")), list(files.glob("*.tar.gz"))
    if len(wheels) != 1 or len(sources) != 1 or len(names) != 2:
        raise SystemExit(f"one wheel and one source package are expected in {files}, not: {', '.join(names) or 'nothing'}")
    with zipfile.ZipFile(wheels[0]) as z:
        inside = {n: z.read(n) for n in z.namelist() if n.endswith((".dist-info/METADATA", "/_commit.txt"))}
        wheel = {n for n in z.namelist() if n.startswith("oceanmeshstudio/")}
    with tarfile.open(sources[0]) as t:
        top = sources[0].name[:-len(".tar.gz")] + "/"
        source = {n[len(top):] for n in t.getnames()}
        stamp = t.extractfile(top + "oceanmeshstudio/_commit.txt").read().decode().strip()
    about = next(v for n, v in inside.items() if n.endswith("METADATA")).decode("utf-8")
    version = re.search(r"^Version: (\S+)$", about, re.M)[1]
    agree(tag, version)
    if names != [f"oceanmeshstudio-{version}-py3-none-any.whl", f"oceanmeshstudio-{version}.tar.gz"]:
        raise SystemExit(f"unexpected names: {', '.join(names)}")
    for where, c in (("wheel", inside["oceanmeshstudio/_commit.txt"].decode().strip()), ("source package", stamp)):
        if not re.fullmatch(r"[0-9a-f]{7,40}", c):
            raise SystemExit(f"the {where} does not know its commit ({c})")
    if wheel - source:
        raise SystemExit("in the wheel, but not in the source package: " + ", ".join(sorted(wheel - source)))
    left = RELATIVE.findall(about)
    if left:
        raise SystemExit("links that would be broken outside the repository: " + ", ".join(left))
    return version, stamp


def attempt(tests):
    """Try the software that is installed: not the copy in the repository."""
    import oceanmeshstudio as O
    if Path(O.__file__).resolve().parent.parent == Path(__file__).resolve().parents[2]:
        raise SystemExit("this is the copy in the repository: install the wheel, and run this from another folder")
    said = subprocess.run(["oceanmeshstudio", "--version"], check=True, stdout=subprocess.PIPE).stdout.decode("utf-8", "replace").strip()
    print(ascii(said), "in", Path(O.__file__).parent, flush=True)
    if "unknown" in said or O.__version__ not in said:
        raise SystemExit("the version or the commit is missing")
    port = 8790
    viewer = subprocess.Popen(["oceanmeshstudio", "gui", "--no-browser", "--port", str(port)])
    try:
        for k in range(60):
            try:
                page = urllib.request.urlopen(f"http://127.0.0.1:{port}/", timeout=5).read()
                break
            except OSError:
                if viewer.poll() is not None or k == 59:
                    raise SystemExit("the viewer did not start")
                time.sleep(1)
    finally:
        viewer.terminate(); viewer.wait(20)
    if b"OceanMeshStudio" not in page:
        raise SystemExit("the viewer's page is not right")
    print(f"viewer: a page of {len(page):,} bytes", flush=True)
    raise SystemExit(subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", str(Path(tests).resolve() / "test_headless.py")]).returncode)      # the sample harbor, built and fixed


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("what", choices=["prepare", "check", "try"]); ap.add_argument("folder"); ap.add_argument("--tag", default="")
    a = ap.parse_args(argv)
    if a.what == "try":
        attempt(a.folder)
    version, commit = (prepare if a.what == "prepare" else check)(a.folder, a.tag)
    print(f"{a.what}: OceanMeshStudio {version}, commit {commit}" + ("" if a.tag else " (a trial: no tag)"))


if __name__ == "__main__":
    main()
