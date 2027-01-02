"""The guide's command line section: every line of its first run works as it stands, and no command or option is missing."""
import argparse
import re
import shlex
from pathlib import Path

import pytest

from oceanmeshstudio import cli, read_mesh, sample

GUIDE = (Path(__file__).parents[1] / "docs" / "GUIDE.md").read_text(encoding="utf-8")
SECTION = GUIDE[GUIDE.index("## 3. Command line"):GUIDE.index("\n## 4.")]


def commands():
    """Every command with its options, from the parser itself."""
    got = {}

    class Stop(Exception):
        pass

    def parse(self, *a, **k):
        for act in self._actions:
            if isinstance(act, argparse._SubParsersAction):
                got.update({n: [o for x in p._actions for o in x.option_strings if o not in ("-h", "--help")] for n, p in act.choices.items()})
        raise Stop
    with pytest.MonkeyPatch.context() as m:
        m.setattr(argparse.ArgumentParser, "parse_args", parse)
        with pytest.raises(Stop):
            cli._main(["list"])
    return got


def test_no_command_and_no_option_is_missing():
    C = commands()
    assert len(C) > 25
    rows = {r.split("`")[1].split()[0]: r for r in SECTION.split("\n") if r.startswith("| `") and not r.startswith("| `-")}
    assert set(rows) == set(C)
    shared = "\n".join(r for r in SECTION.split("\n") if r.startswith("| `--"))
    for name, options in C.items():
        for o in options:
            own = re.search(rf"{o}(?![\w-])", rows[name])
            if not own and re.search(rf"{o}(?![\w-])", shared):
                row = next(r for r in shared.split("\n") if re.search(rf"{o}(?![\w-])", r.split("|")[1]))
                assert o == "--overwrite" or f"`{name}`" in row.split("|")[2], f"{name} {o}"
                continue
            assert own or re.search(rf"oceanmeshstudio (--cores 8 )?{name} [^`\n]*{o}(?![\w-])|{o}(?![\w-])", GUIDE), f"{name} {o}"
    for o in re.findall(r"`(--[a-z][\w-]*)", "\n".join(rows.values()) + shared):                       # and none that does not exist
        assert any(o in v for v in C.values()), o


def test_the_first_run_works_as_it_stands(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    first = SECTION[SECTION.index("### A first run"):SECTION.index("### The commands")]
    lines = [x for b in re.findall(r"```\n(.*?)```", first, re.S) for x in b.strip().split("\n")]
    assert lines[0] == "oceanmeshstudio sample harbor" and len(lines) > 12
    said = {}
    for x in lines:
        a = shlex.split(x)
        if a[0] == "cd":
            monkeypatch.chdir(a[1])
        elif a[1] != "gui":
            assert a[0] == "oceanmeshstudio" and not cli.main(a[1:]), x
            said[x] = capsys.readouterr().out
    built = said["oceanmeshstudio build harbor.om2c"]
    m, better = read_mesh("harbor.14"), read_mesh("better.14")
    assert f"wrote {Path('harbor.14').resolve()}: {m.n_nodes:,} nodes, {m.n_elems:,} elements" in built and m.boundaries and abs(m.n_nodes / 11746 - 1) < 0.02
    step = next(v for k, v in said.items() if " timestep " in k)
    assert "nodes to fix for a larger time step: 3 s: " in step
    from oceanmeshstudio import timestep
    assert timestep.steps(m).now < 3 <= timestep.steps(better).now * (1 + 1e-9)
    assert "Courant" not in next(v for k, v in said.items() if k.startswith("oceanmeshstudio check better.14"))
    assert Path("left.csv").exists() and "Sample harbor" in Path("report.html").read_text(encoding="utf-8") and read_mesh("harbor_30m.14").n_nodes > 1.3 * m.n_nodes
    # a second time nothing is replaced, and it says what to do
    assert cli.main(["renumber", "harbor.14", "better.14"]) == 1 and "better.14 is there already: give another name, or --overwrite" in capsys.readouterr().err


def test_the_samples_project_is_the_sample(tmp_path):
    import json
    r = sample.write(tmp_path / "s", project=True)
    d = json.loads(Path(r["project"]).read_text())
    nests = d["state"]["build_request"]["nests"]
    for n, p in zip(nests, sample.plan()):
        assert (n["name"], n["h0"], n["floodplain"]) == (p["name"], p["h0"], p["floodplain"]) and (n["size"]["max_el"], n["size"]["max_el_land"]) == (p["max_el"], p["max_el_land"])
        assert all(n["size"][k] == v for k, v in p["size"].items())
    assert d["state"]["build_request"]["weirs"][0]["crest"] == sample.CREST and not any("path" in e for e in d["layers"])
    # someone's own project of that name is let be, and the viewer's sample comes without one
    Path(r["project"]).write_text("mine")
    assert Path(sample.write(tmp_path / "s", project=True)["project"]).read_text() == "mine" and "project" not in sample.write(tmp_path / "t")


def test_the_samples_project_opens_in_the_viewer(tmp_path):
    from oceanmeshstudio.gui.server import State
    st = State(None, None)
    r = st.load_project({"path": sample.write(tmp_path / "s", project=True)["project"]})
    assert r["ok"] and not r["missing"] and len(r["layers"]) == 6 and len(r["state"]["nests"]) == 2
