"""Deploy the DEPICT desktop app as a self-contained shared copy that any user of the lab share can start.

Usage (from the project checkout, with any Python 3.11):
  python -E -s scripts/app_deploy.py [DEST] [--rebuild-python] [--launcher-only]

--launcher-only: update only the start files (DEPICT_desktop.bat, the shortcut, app/DEPICT_desktop.pyw, README.md and the
Visual C++ runtime DLLs in python/), leaving the deployed code and its version as they are.

DEST defaults to R:/Speliotes-Lab/Chinmay/depict_hg38_data/DEPICT_desktop. It sits next to data_hg38/ and tools/R-4.2.1,
which the app finds relative to itself. Re-run after changing the app or the pipeline code: the code folders are
replaced, the large parts (python/, tools/) are copied only once (python/ again with --rebuild-python).

Layout of DEST:
  DEPICT desktop.lnk, DEPICT_desktop.bat   start the app: a check with python.exe (errors stay on screen), then
                                           python/pythonw.exe app/DEPICT_desktop.pyw
  app/, scripts/run_depict.py, depict/, config_hg38_template.cfg, downloads/chain/   code, as in the checkout
  python/                                  copy of Python 3.11.9 + app/requirements_app.txt (no registry, no user site),
                                           plus the Visual C++ runtime DLLs (VC_DLLS) so it doesn't depend on the
                                           Visual C++ Redistributable being installed on the computer
  tools/jdk, tools/plink2, tools/plink1.9  as in the checkout
  VERSION.txt                              git commit deployed
Log: logs/app_deploy.log in the checkout.
"""
import datetime, os, shutil, subprocess, sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DEFAULT_DEST = "R:/Speliotes-Lab/Chinmay/depict_hg38_data/DEPICT_desktop"
CODE = ["app", "scripts/run_depict.py", "depict/src/python", "depict/src/java/dist", "depict/LICENSE", "depict/README.md",
        "depict/CHANGES_py3.md", "config_hg38_template.cfg", "downloads/chain/hg19ToHg38.over.chain.gz"]
TOOLS = ["tools/jdk", "tools/plink2", "tools/plink1.9"]
# Visual C++ 2015-2022 runtime, copied app-locally next to python.exe (allowed by the redistributable's license).
# pandas' bundled msvcp140 imports concrt140.dll, which is not part of Windows itself.
VC_DLLS = ["vcruntime140.dll", "vcruntime140_1.dll", "msvcp140.dll", "msvcp140_1.dll", "msvcp140_2.dll", "concrt140.dll"]
BAT = r"""@echo off
rem Start the DEPICT desktop app (GRCh38). See README.md.
rem First a quick check with the console Python, so that a failure stays on screen instead of vanishing.
title DEPICT desktop
echo Starting DEPICT desktop: checking the setup (the first start on a computer can take a few minutes)...
"%~dp0python\python.exe" -E -s "%~dp0app\DEPICT_desktop.pyw" --check
if errorlevel 1 (
  echo.
  echo DEPICT desktop could not start. Please send a screenshot of this window to whoever maintains DEPICT.
  pause
  exit /b 1
)
start "" "%~dp0python\pythonw.exe" -E -s "%~dp0app\DEPICT_desktop.pyw"
"""
IGNORE = shutil.ignore_patterns("__pycache__", "*.pyc", "settings.json")
LOG = open(os.path.join(ROOT, "logs", "app_deploy.log"), "a", encoding="utf-8")


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True); LOG.write(s + "\n"); LOG.flush()


def copy(rel, dest, replace):
    src, dst = os.path.join(ROOT, rel), os.path.join(dest, rel)
    if os.path.isdir(src):
        if os.path.isdir(dst):
            if not replace:
                log(f"  keep    {rel}/ (exists)"); return
            shutil.rmtree(dst)
        shutil.copytree(src, dst, ignore=IGNORE)
    else:
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        shutil.copy2(src, dst)
    log(f"  copied  {rel}")


def build_python(dest, rebuild):
    py = os.path.join(dest, "python")
    if os.path.isdir(py) and not rebuild:
        log("  keep    python/ (exists; --rebuild-python to rebuild)")
    else:
        base = sys.base_prefix
        if sys.version_info[:3] != (3, 11, 9):
            sys.exit(f"Run this with Python 3.11.9 (the tested version), not {sys.version.split()[0]}")
        if os.path.isdir(py):
            shutil.rmtree(py)
        # the base install, without the packages installed into it (only pip is kept, to install the pinned set)
        shutil.copytree(base, py, ignore=shutil.ignore_patterns("__pycache__", "Scripts", "Doc"))
        sp = os.path.join(py, "Lib", "site-packages")
        for name in os.listdir(sp):
            if not (name.startswith("pip") or name == "README.txt"):
                p = os.path.join(sp, name)
                shutil.rmtree(p) if os.path.isdir(p) else os.remove(p)
        log(f"  copied  Python {sys.version.split()[0]} from {base} -> python/")
        r = subprocess.run([os.path.join(py, "python.exe"), "-E", "-s", "-m", "pip", "install", "--no-cache-dir",
                            "--no-warn-script-location", "--disable-pip-version-check", "-q",
                            "-r", os.path.join(ROOT, "app", "requirements_app.txt")], capture_output=True, text=True)
        log(r.stdout.strip(), r.stderr.strip())
        if r.returncode:
            sys.exit("pip install failed")
    # the installed set must be exactly the pinned one
    frz = subprocess.run([os.path.join(py, "python.exe"), "-E", "-s", "-m", "pip", "freeze", "--disable-pip-version-check"],
                         capture_output=True, text=True).stdout.split()
    want = open(os.path.join(ROOT, "app", "requirements_app.txt")).read().split()
    if sorted(frz) != sorted(want):
        sys.exit(f"python/ packages differ from app/requirements_app.txt:\n  have {frz}\n  want {want}")
    chk = subprocess.run([os.path.join(py, "python.exe"), "-E", "-s", "-c",
                          "import sys, site, numpy, pandas, scipy, pyliftover, intervaltree, tkinter; "
                          "print(sys.version.split()[0], numpy.__version__, pandas.__version__, tkinter.TkVersion, site.ENABLE_USER_SITE)"],
                         capture_output=True, text=True)
    log("  python/ check:", chk.stdout.strip() or chk.stderr.strip())
    if chk.returncode:
        sys.exit("python/ check failed")


def vc_runtime(dest):
    sysdir = os.path.join(os.environ.get("SystemRoot", r"C:\Windows"), "System32")
    for name in VC_DLLS:
        src, dst = os.path.join(sysdir, name), os.path.join(dest, "python", name)
        if os.path.isfile(dst):        # Python ships vcruntime140*.dll itself; files in use can't be replaced anyway
            log(f"  keep    python/{name} (exists)"); continue
        if not os.path.isfile(src):
            sys.exit(f"{src} not found: install the Visual C++ 2015-2022 x64 Redistributable on this computer first")
        shutil.copy2(src, dst)
        log(f"  copied  python/{name}")


def launcher(dest):
    open(os.path.join(dest, "DEPICT_desktop.bat"), "w", newline="\r\n").write(BAT)
    log("  wrote   DEPICT_desktop.bat")
    shortcut(dest)


def shortcut(dest):
    # The shortcut starts the .bat, so it gets the same check; the icon is Python's.
    lnk = os.path.join(dest, "DEPICT desktop.lnk")
    bat = os.path.join(dest, "DEPICT_desktop.bat")
    icon = os.path.join(dest, "python", "pythonw.exe")
    ps = (f"$s=(New-Object -ComObject WScript.Shell).CreateShortcut('{lnk}'); $s.TargetPath='{bat}'; "
          f"$s.Arguments=''; $s.WorkingDirectory='{dest}'; "
          f"$s.IconLocation='{icon},0'; $s.Description='DEPICT (GRCh38) desktop app'; $s.Save()")
    subprocess.run(["powershell", "-NoProfile", "-NonInteractive", "-Command", ps], check=True)
    log("  wrote   DEPICT desktop.lnk")


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    dest = os.path.normpath(args[0] if args else DEFAULT_DEST)
    rebuild = "--rebuild-python" in sys.argv
    commit = subprocess.run(["git", "-C", ROOT, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(["git", "-C", ROOT, "status", "--porcelain", "--", *CODE], capture_output=True, text=True).stdout.strip()
    log(f"\n===== deploy {datetime.datetime.now():%Y-%m-%d %H:%M:%S} commit {commit}{' (+uncommitted changes)' if dirty else ''} -> {dest}")
    os.makedirs(dest, exist_ok=True)
    if "--launcher-only" in sys.argv:
        log("  launcher only: code folders and VERSION.txt left as they are")
        copy("app/DEPICT_desktop.pyw", dest, replace=True)
        shutil.copy2(os.path.join(ROOT, "app", "README.md"), os.path.join(dest, "README.md"))
        log("  copied  README.md")
        vc_runtime(dest)
        launcher(dest)
        open(os.path.join(dest, "VERSION.txt"), "a").write(
            f"launcher updated {datetime.datetime.now():%Y-%m-%d %H:%M} from commit {commit}"
            f"{' with uncommitted changes' if dirty else ''}\n")
        log("done"); return
    for rel in CODE:
        copy(rel, dest, replace=True)
    for rel in TOOLS:
        copy(rel, dest, replace=False)
    build_python(dest, rebuild)
    vc_runtime(dest)
    launcher(dest)
    shutil.copy2(os.path.join(ROOT, "app", "README.md"), os.path.join(dest, "README.md"))
    open(os.path.join(dest, "VERSION.txt"), "w").write(
        f"DEPICT desktop app, deployed {datetime.datetime.now():%Y-%m-%d %H:%M} from {ROOT}\n"
        f"git commit {commit}{' with uncommitted changes' if dirty else ''}\n")
    log("done")


if __name__ == "__main__":
    main()
