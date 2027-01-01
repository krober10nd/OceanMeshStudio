"""The Windows app: a package (.msix) that holds its own Python, numpy and scipy.  Run on Windows by .github/workflows/release.yml.

    python packaging/windows/build.py files/oceanmeshstudio-2.0.0-py3-none-any.whl out

makes out/app (what is in the package) and out/OceanMeshStudio-2.0.0-x64.msix.  It is not signed: the Microsoft Store signs it.  try_app.py
signs a copy for the trial.  Needs Pillow, the Windows SDK and the C compiler of Visual Studio (both are on GitHub's Windows machines).

Author: Keith Roberts.
"""
from __future__ import annotations

import hashlib
import io
import json
import re
import shutil
import subprocess
import sys
import urllib.request
import zipfile
from pathlib import Path
from xml.sax.saxutils import escape

HERE = Path(__file__).resolve().parent
PYTHON = "3.13.17"
PYTHON_SHA256 = "9e35319bffedab8b36ad44d8f377cb4f1733bcec257a0b6d04d94f01486ddb38"      # of python-<PYTHON>-embed-amd64.zip, as python.org says beside it (.spdx.json)
ICON = HERE.parents[1] / "docs" / "logo" / "oceanmeshstudio_icon_universal.png"

SHARP = """<assembly xmlns="urn:schemas-microsoft-com:asm.v1" manifestVersion="1.0"><application xmlns="urn:schemas-microsoft-com:asm.v3"><windowsSettings>
<dpiAwareness xmlns="http://schemas.microsoft.com/SMI/2016/WindowsSettings">PerMonitorV2</dpiAwareness></windowsSettings></application></assembly>
"""                                            # text that is not blurred on fine screens


def four(version):
    """2.0.0 as the Store wants it: 2.0.0.0 (the last number is the Store's)."""
    m = re.fullmatch(r"(\d+)\.(\d+)\.(\d+)", version)
    if not m:
        raise SystemExit(f"the Store takes only versions such as 2.0.0, not {version}")
    return version + ".0"


def manifest(version, who):
    t = (HERE / "AppxManifest.xml").read_text(encoding="utf-8")
    head, body = t.split("-->", 1)
    for k, v in {"NAME": who["name"], "PUBLISHER": who["publisher"], "SHOWN": who["shown"], "VERSION": four(version)}.items():
        body = body.replace("{" + k + "}", escape(v, {'"': "&quot;"}))
    return head.split("<!--")[0] + body.lstrip("\n")


def icons(folder):
    """The logo in the sizes of the Start menu, the taskbar and the Store."""
    from PIL import Image
    logo = Image.open(ICON).convert("RGBA")
    folder.mkdir(parents=True)

    def put(name, size, share=1.0):
        k = max(1, round(size * share))
        im = Image.new("RGBA", (size, size), (0, 0, 0, 0))
        im.alpha_composite(logo.resize((k, k), Image.LANCZOS), ((size - k) // 2, (size - k) // 2))
        im.save(folder / name)
    for name, size, share in (("Square44x44Logo", 44, 1.0), ("Square150x150Logo", 150, 0.66), ("StoreLogo", 50, 1.0)):
        put(f"{name}.png", size, share)
        for scale in (200, 400) if size < 100 else (200,):          # (the Store wants each under 200 KB)
            put(f"{name}.scale-{scale}.png", size * scale // 100, share)
    for size in (16, 24, 32, 48, 256):
        put(f"Square44x44Logo.targetsize-{size}.png", size)
        put(f"Square44x44Logo.targetsize-{size}_altform-unplated.png", size)
    logo.save(folder / "app.ico", sizes=[(s, s) for s in (16, 24, 32, 48, 64, 128, 256)])


def python(folder, wheel):
    """Python, with the software, numpy and scipy; it looks nowhere else for anything."""
    name = f"python-{PYTHON}-embed-amd64.zip"
    with urllib.request.urlopen(f"https://www.python.org/ftp/python/{PYTHON}/{name}", timeout=120) as r:
        data = r.read()
    got = hashlib.sha256(data).hexdigest()
    if got != PYTHON_SHA256:
        raise SystemExit(f"{name} is not the file that was expected (sha256 {got})")
    zipfile.ZipFile(io.BytesIO(data)).extractall(folder)
    for p in folder.glob("python3*._pth"):
        p.write_text(f"{p.stem}.zip\n.\nsite-packages\n", encoding="ascii")
    packages = folder / "site-packages"
    subprocess.run([sys.executable, "-m", "pip", "install", "--no-compile", "--only-binary", ":all:", "--platform", "win_amd64", "--python-version", ".".join(PYTHON.split(".")[:2]),
                    "--target", str(packages), str(wheel)], check=True)
    shutil.rmtree(packages / "bin", ignore_errors=True)
    for d in sorted(packages.rglob("tests"), reverse=True):        # the tests of numpy and scipy
        if d.is_dir():
            shutil.rmtree(d)
    # (an app cannot write in its own folder: compiled now, or at every start)
    subprocess.run([str(folder / "python.exe"), "-I", "-m", "compileall", "-q", "-j", "0", "--invalidation-mode", "unchecked-hash", str(packages)], check=True)


def sdk(tool):
    """A program of the Windows SDK, of its newest version."""
    found = sorted(Path(r"C:\Program Files (x86)\Windows Kits\10\bin").glob(f"10.*/x64/{tool}"), key=lambda p: [int(x) for x in p.parts[-3].split(".")])
    if not found:
        raise SystemExit(f"{tool} of the Windows SDK is not here")
    return str(found[-1])


def launcher(app, work):
    where = subprocess.run([r"C:\Program Files (x86)\Microsoft Visual Studio\Installer\vswhere.exe", "-latest", "-products", "*", "-property", "installationPath"],
                           check=True, stdout=subprocess.PIPE, text=True).stdout.strip()
    work.mkdir(parents=True)
    shutil.move(app / "images" / "app.ico", work)
    shutil.copy(HERE / "launcher.c", work)
    (work / "launcher.rc").write_text('1 ICON "app.ico"\n', encoding="ascii")
    (work / "sharp.manifest").write_text(SHARP, encoding="ascii")
    (work / "make.bat").write_text(f'@call "{where}\\VC\\Auxiliary\\Build\\vcvars64.bat" >nul || exit /b 1\nrc /nologo launcher.rc || exit /b 1\n'
                                   'cl /nologo /W4 /WX /O1 /MT launcher.c launcher.res user32.lib /Fe:OceanMeshStudio.exe /link /SUBSYSTEM:WINDOWS /MANIFEST:EMBED /MANIFESTINPUT:sharp.manifest || exit /b 1\n', encoding="ascii")
    subprocess.run(["cmd", "/c", "make.bat"], cwd=work, check=True)
    shutil.copy(work / "OceanMeshStudio.exe", app)


def main(wheel, out):
    wheel, out = Path(wheel).resolve(), Path(out).resolve()
    version = re.match(r"oceanmeshstudio-([^-]+)-", wheel.name)[1]
    who = json.loads((HERE / "identity.json").read_text(encoding="utf-8"))
    app = out / "app"
    if app.exists():
        raise SystemExit(f"{app} is there already")
    app.mkdir(parents=True)
    (app / "AppxManifest.xml").write_text(manifest(version, who), encoding="utf-8")
    icons(app / "images")
    python(app / "python", wheel)
    launcher(app, out / "launcher")
    shutil.copy(HERE.parents[1] / "LICENSE.txt", app)
    subprocess.run([sdk("makepri.exe"), "createconfig", "/cf", str(out / "priconfig.xml"), "/dq", "en-US", "/o"], check=True, stdout=subprocess.DEVNULL)
    cf = out / "priconfig.xml"                                     # one file for all sizes of the icons, not packages of their own
    cf.write_text(re.sub(r"<packaging>.*?</packaging>", "", cf.read_text(encoding="utf-8"), flags=re.S), encoding="utf-8")
    subprocess.run([sdk("makepri.exe"), "new", "/pr", str(app), "/cf", str(cf), "/mn", str(app / "AppxManifest.xml"), "/of", str(app / "resources.pri"), "/o"], check=True, stdout=subprocess.DEVNULL)
    package = out / f"OceanMeshStudio-{version}-x64.msix"
    subprocess.run([sdk("makeappx.exe"), "pack", "/d", str(app), "/p", str(package), "/o"], check=True, stdout=subprocess.DEVNULL)
    size = sum(p.stat().st_size for p in app.rglob("*") if p.is_file())
    print(f"{package.name}: {package.stat().st_size / 1e6:.0f} MB, {size / 1e6:.0f} MB once installed" + ("" if who["store"] else "; for a trial: identity.json has no name from the Store yet"))


if __name__ == "__main__":
    main(*sys.argv[1:])
