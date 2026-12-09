"""Run the Python 3 DEPICT driver with one command and one config.

Usage:
  python -P -E scripts/run_depict.py <config.cfg>

Puts Java on PATH (directory of [MISC SETTINGS] java_executable if it is a path, else the project's
tools/jdk/jdk8u512-b09/bin if present), checks that java and PLINK start, then runs
depict/src/python/depict.py <config.cfg> with this Python interpreter. Exit status = DEPICT's exit status.
"""
import configparser
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEPICT_PY = ROOT / "depict" / "src" / "python" / "depict.py"
DEFAULT_JDK_BIN = ROOT / "tools" / "jdk" / "jdk8u512-b09" / "bin"


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    cfg_path = Path(sys.argv[1]).resolve()
    if not cfg_path.is_file():
        sys.exit(f"Config not found: {cfg_path}")
    cfg = configparser.ConfigParser(interpolation=None, strict=False)
    cfg.read(cfg_path)

    env = dict(os.environ)
    java = cfg.get("MISC SETTINGS", "java_executable", fallback="").strip()
    java_dir = None
    if java and (os.sep in java or "/" in java):
        java_dir = Path(java).parent
    elif DEFAULT_JDK_BIN.is_dir():
        java_dir = DEFAULT_JDK_BIN
    if java_dir is not None:
        env["PATH"] = str(java_dir) + os.pathsep + env.get("PATH", "")
    java_cmd = java or "java"
    java_resolved = java_cmd if Path(java_cmd).is_file() else shutil.which(java_cmd, path=env["PATH"])
    if not java_resolved:
        sys.exit(f"Java not found ({java_cmd}); set java_executable in [MISC SETTINGS] or install a JDK under {DEFAULT_JDK_BIN}")
    jv = subprocess.run([java_resolved, "-version"], capture_output=True, text=True)
    java_version = (jv.stderr or jv.stdout or "?").splitlines()[0]
    print(f"Java : {java_resolved} :: {java_version}")
    print(f"PLINK: {cfg.get('PLINK SETTINGS', 'plink_executable', fallback='?')}")
    print(f"Config: {cfg_path}", flush=True)

    t0 = time.time()
    rc = subprocess.run([sys.executable, "-P", "-E", str(DEPICT_PY), str(cfg_path)], env=env).returncode
    print(f"DEPICT exit status {rc} after {time.time() - t0:.0f} s")
    sys.exit(rc)


if __name__ == "__main__":
    main()
