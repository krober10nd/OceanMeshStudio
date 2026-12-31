"""The files of a release (docs/tools/release_files.py): made from the tag, and stopped when something does not fit."""
import importlib.util
import io
import os
import shutil
import subprocess
import tarfile
import zipfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("release_files", ROOT / "docs" / "tools" / "release_files.py")
R = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(R)


def test_links_are_written_out_in_full():
    t = R.full_links("![a](docs/hero.png) [g](docs/GUIDE.md#part) [s](./LICENSE.txt) [w](https://x.org/a.png) [h](#here) [m](mailto:a@b.c)", "v9.9.9")
    raw, blob = "https://raw.githubusercontent.com/krober10nd/OceanMeshStudio/v9.9.9/", "https://github.com/krober10nd/OceanMeshStudio/blob/v9.9.9/"
    assert t == f"![a]({raw}docs/hero.png) [g]({blob}docs/GUIDE.md#part) [s]({blob}LICENSE.txt) [w](https://x.org/a.png) [h](#here) [m](mailto:a@b.c)"
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    for to in R.RELATIVE.findall(readme):                       # and what they point at is there
        assert (ROOT / to.split("#")[0]).exists(), to
    assert R.RELATIVE.findall(readme) and not R.RELATIVE.findall(R.full_links(readme, "v9.9.9"))


def test_one_place_for_the_version():
    import oceanmeshstudio
    assert R.version_of(ROOT) == oceanmeshstudio.__version__
    assert f'"{oceanmeshstudio.__version__}"' not in (ROOT / "pyproject.toml").read_text(encoding="utf-8")


@pytest.mark.skipif(not shutil.which("git"), reason="needs git")
def test_source_of_a_tag(tmp_path):
    repo = tmp_path / "repo"
    (repo / "oceanmeshstudio").mkdir(parents=True)
    env = {**os.environ, **{f"GIT_{w}_{k}": v for w in ("AUTHOR", "COMMITTER") for k, v in (("NAME", "a"), ("EMAIL", "a@b.c"))}}
    git = lambda *a: subprocess.run(["git", "-C", str(repo), *a], check=True, env=env, stdout=subprocess.PIPE).stdout.decode().strip()
    git("init", "-q")
    (repo / ".gitattributes").write_text("oceanmeshstudio/_commit.txt export-subst\n")
    (repo / "oceanmeshstudio" / "_commit.txt").write_text("$Format:%h$\n")
    (repo / "oceanmeshstudio" / "__init__.py").write_text('__version__ = "1.2.3"\n')
    (repo / "README.md").write_text("![a](docs/a.png)\n")
    git("add", "-A"); git("commit", "-qm", "one"); git("tag", "v1.2.3"); git("tag", "v1.3.0")
    first = git("rev-parse", "HEAD")
    (repo / "README.md").write_text("later\n"); git("commit", "-qam", "two")
    assert R.prepare(tmp_path / "a", "v1.2.3", repo) == ("1.2.3", first)
    assert first.startswith((tmp_path / "a" / "oceanmeshstudio" / "_commit.txt").read_text().strip())
    assert "/v1.2.3/docs/a.png" in (tmp_path / "a" / "README.md").read_text()
    with pytest.raises(SystemExit, match="v1.3.0.*1.2.3"):
        R.prepare(tmp_path / "b", "v1.3.0", repo)
    with pytest.raises(SystemExit, match="not empty"):
        R.prepare(tmp_path / "a", "v1.2.3", repo)
    with pytest.raises(subprocess.CalledProcessError):
        R.prepare(tmp_path / "c", "v7", repo)
    assert R.prepare(tmp_path / "d", "", repo)[1] == git("rev-parse", "HEAD")          # a trial: what is checked out


def _files(folder, version="1.2.3", commit="abc1234", readme="[a](https://x.org)", drop=()):
    folder.mkdir()
    code = {"oceanmeshstudio/__init__.py": "", "oceanmeshstudio/_commit.txt": commit}
    with zipfile.ZipFile(folder / f"oceanmeshstudio-{version}-py3-none-any.whl", "w") as z:
        for n, t in {**code, f"oceanmeshstudio-{version}.dist-info/METADATA": f"Metadata-Version: 2.4\nName: oceanmeshstudio\nVersion: {version}\n\n{readme}\n"}.items():
            z.writestr(n, t)
    with tarfile.open(folder / f"oceanmeshstudio-{version}.tar.gz", "w:gz") as t:
        for n, c in code.items():
            if n not in drop:
                i = tarfile.TarInfo(f"oceanmeshstudio-{version}/{n}"); i.size = len(c); t.addfile(i, io.BytesIO(c.encode()))
    return folder


def test_files_are_checked(tmp_path):
    assert R.check(_files(tmp_path / "a"), "v1.2.3") == ("1.2.3", "abc1234")
    for k, (word, kw) in enumerate({"software's version": {"version": "1.2.4"}, "does not know its commit": {"commit": "$Format:%h$"}, "docs/a.png": {"readme": "![a](docs/a.png)"},
                                    "not in the source package": {"drop": ("oceanmeshstudio/__init__.py",)}}.items()):
        with pytest.raises(SystemExit, match=word):
            R.check(_files(tmp_path / str(k), **kw), "v1.2.3")
    (tmp_path / "a" / "more.whl").write_text("")
    with pytest.raises(SystemExit, match="one wheel"):
        R.check(tmp_path / "a", "v1.2.3")
