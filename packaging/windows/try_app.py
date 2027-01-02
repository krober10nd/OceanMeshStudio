"""Try the Windows app as a user gets it: installed, started, the sample harbor built, a file opened with it, ended, removed.

    python packaging/windows/try_app.py out          (out: what build.py made; on a Windows machine that may be changed, such as GitHub's)

The package is signed with a certificate made for this and trusted on this computer only; the Store signs the real one.

Author: Keith Roberts.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import time
import urllib.request
from pathlib import Path
from xml.etree import ElementTree as ET

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build import sdk  # noqa: E402

START = r'''
Add-Type -TypeDefinition @"
using System; using System.Runtime.InteropServices;
[ComImport, Guid("2e941141-7f97-4756-ba1d-9decde894a3d"), InterfaceType(ComInterfaceType.InterfaceIsIUnknown)]
interface IApplicationActivationManager { int ActivateApplication([MarshalAs(UnmanagedType.LPWStr)] string id, [MarshalAs(UnmanagedType.LPWStr)] string args, int options, out uint pid); }
[ComImport, Guid("45BA127D-10A8-46EA-8AB7-56EA9078943C")] class Manager {}
public static class Start { public static uint App(string id) { uint pid; Marshal.ThrowExceptionForHR(((IApplicationActivationManager)new Manager()).ActivateApplication(id, null, 0, out pid)); return pid; } }
"@
[Start]::App("%s")
'''


def shell(script):
    env = {k: v for k, v in os.environ.items() if k.lower() != "psmodulepath"}        # (that of PowerShell 7, when it started this, does not suit the one of Windows)
    r = subprocess.run(["powershell", "-NoProfile", "-ExecutionPolicy", "Bypass", "-Command", "$ErrorActionPreference='Stop'; $ProgressPreference='SilentlyContinue'; " + script],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)
    if r.returncode:
        raise SystemExit(f"PowerShell: {r.stdout}")
    return r.stdout.strip()


def say(*a):
    print(*a, flush=True)


def until(what, f, seconds=90):
    end = time.time() + seconds
    while time.time() < end:
        try:
            r = f()
        except (OSError, ValueError):
            r = None
        if r:
            return r
        time.sleep(0.5)
    log = Path.home() / ".cache" / "oceanmeshstudio" / "logs" / "app.log"
    raise SystemExit(f"{what}: not within {seconds} s\n" + (log.read_text(encoding="utf-8", errors="replace") if log.exists() else "(no app.log)"))


def ask(url, req=None, timeout=600):
    r = urllib.request.Request(url, None if req is None else json.dumps(req).encode(), {"Content-Type": "application/json"})
    with urllib.request.urlopen(r, timeout=timeout) as f:
        return json.loads(f.read())


def software(app, work):
    """The Python in the package, before it is installed: it uses only its own, helpers can be started, and the sample harbor is built and fixed."""
    py = app / "python" / "python.exe"
    env = {**os.environ, "PYTHONPATH": str(work), "PYTHONHOME": str(work), "OCEANMESHSTUDIO_CACHE": str(work / "cache")}       # as another Python may have set them
    (work / "numpy.py").write_text("raise SystemExit('another numpy')")
    def run(*a):
        r = subprocess.run([str(py), *a], cwd=work, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8", errors="replace")
        if r.returncode:
            raise SystemExit(f"{' '.join(map(str, a))}:\n{r.stdout}")
        return r.stdout
    code = ("import sys, os, numpy, scipy, oceanmeshstudio as o; from oceanmeshstudio import crew; home = os.path.dirname(sys.executable).lower();"
            "assert all(m.__file__.lower().startswith(home) for m in (numpy, scipy, o)), sys.path;"
            "h = crew._Helper(); assert h.do('builtins:abs', -3) == (True, 3); h.close();"
            "b = o.build_info(); assert b['commit'] != 'unknown', b; print(o.version_text().encode('ascii', 'replace').decode(), '- Python', sys.version.split()[0], '- numpy', numpy.__version__, '- scipy', scipy.__version__)")
    say(run("-c", code).strip())
    run("-m", "oceanmeshstudio", "sample", "harbor")
    t = time.time()
    said = run("-m", "oceanmeshstudio", "--cores", "2", "build", "harbor/harbor.om2c", "harbor.14", "--fix", "--target", "1")
    say(f"the sample harbor: built and fixed in {time.time() - t:.0f} s;", said.strip().splitlines()[-1])
    if not (work / "harbor.14").exists():
        raise SystemExit("no mesh was written")


KNOWN = {}                                      # checks that fail for a reason that does not matter to the Store, and why


def certify(package, work):
    """The checks that the Store makes too (Windows App Certification Kit).  Returns what failed."""
    kit = Path(r"C:\Program Files (x86)\Windows Kits\10\App Certification Kit\appcert.exe")
    if not kit.exists():
        return say("the certification kit is not on this computer")
    report = work / "certification.xml"
    subprocess.run([str(kit), "reset"], stdout=subprocess.DEVNULL)
    r = subprocess.run([str(kit), "test", "-appxpackagepath", str(package), "-reportoutputpath", str(report)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace")
    if not report.exists():
        raise SystemExit(f"the certification kit made no report:\n{r.stdout[-3000:]}")
    bad, n = [], 0
    for t in ET.parse(report).getroot().iter("TEST"):
        n += 1
        said = (t.findtext("RESULT") or "").strip()
        if said != "PASS":
            say(f"  {said}{' (optional)' if t.get('OPTIONAL', '').upper() == 'TRUE' else ''}: {t.get('NAME')}:", "; ".join(m.get("TEXT", "") for m in t.iter("MESSAGE"))[:1500])
            if said == "FAIL" and t.get("OPTIONAL", "").upper() != "TRUE" and t.get("NAME") not in KNOWN:
                bad.append(t.get("NAME"))
    say(f"certification kit: {n} checks, {len(bad)} failed")
    return bad


def main(out):
    out = Path(out).resolve()
    work = out / "try"
    work.mkdir()
    software(out / "app", work)

    made, = out.glob("OceanMeshStudio-*-x64.msix")
    package = work / "signed.msix"
    shutil.copy(made, package)
    who = ET.parse(out / "app" / "AppxManifest.xml").getroot().find("{*}Identity").attrib
    thumb = shell(f"(New-SelfSignedCertificate -Type Custom -Subject '{who['Publisher']}' -KeyUsage DigitalSignature -CertStoreLocation Cert:\\CurrentUser\\My "
                  "-TextExtension @('2.5.29.37={text}1.3.6.1.5.5.7.3.3','2.5.29.19={text}')).Thumbprint").split()[-1]
    shell(f"Export-Certificate -Cert Cert:\\CurrentUser\\My\\{thumb} -FilePath '{work / 'trial.cer'}' | Out-Null; Import-Certificate -FilePath '{work / 'trial.cer'}' -CertStoreLocation Cert:\\LocalMachine\\TrustedPeople | Out-Null")
    subprocess.run([sdk("signtool.exe"), "sign", "/fd", "SHA256", "/sha1", thumb, str(package)], check=True, stdout=subprocess.DEVNULL)
    shell(f"Add-AppxPackage -Path '{package}'")
    family = shell(f"(Get-AppxPackage -Name '{who['Name']}').PackageFamilyName")
    say("installed:", family)

    note = Path.home() / ".cache" / "oceanmeshstudio" / "app" / "running.json"
    start = lambda: shell(START % (family + "!OceanMeshStudio"))
    there = lambda: (lambda p: ask(f"http://127.0.0.1:{p}/api/app", timeout=5) and p)(json.loads(note.read_text())["port"])
    t = time.time()
    start()
    port = until("the app was started", there)
    url = f"http://127.0.0.1:{port}/"
    say(f"started in {time.time() - t:.0f} s, at {url}")
    until("the browser shows the page", lambda: ask(url + "api/app")["pages"] == 1)
    say("the browser shows the page")
    start()
    until("the second start shows the same viewer", lambda: ask(url + "api/app")["pages"] == 2)
    if json.loads(note.read_text())["port"] != port or shell("@(Get-Process pythonw).Count") != "1":
        raise SystemExit("a second viewer was started")
    say("a second start shows the viewer that runs")

    os.startfile(str(work / "harbor" / "harbor.om2c"))              # as by a double click
    until("the project is opened with it", lambda: len(ask(url + "api/layers")) >= 4)
    say("a project is opened with it")
    r = ask(url + "api/quit", {"layers": [], "ui_layers": {}, "state": {"nests": []}, "discard": True})
    if not r["ok"]:
        raise SystemExit(f"Quit: {r}")
    until("it has ended", lambda: shell("@(Get-Process pythonw, OceanMeshStudio -ErrorAction SilentlyContinue).Count") == "0", 30)
    shell(f"Get-AppxPackage -Name '{who['Name']}' | Remove-AppxPackage")
    if shell(f"@(Get-AppxPackage -Name '{who['Name']}').Count") != "0":
        raise SystemExit("it is still installed")
    say("ended, and removed")
    bad = certify(package, work)
    if bad:
        raise SystemExit("the Store would refuse it: " + "; ".join(bad))


if __name__ == "__main__":
    main(*sys.argv[1:])
