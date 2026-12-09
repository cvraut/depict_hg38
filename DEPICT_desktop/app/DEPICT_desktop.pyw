#! python3.11
"""Start the DEPICT desktop app (no console window).

The app needs Python 3.11 with numpy 2.1.3, pandas 2.2.3, scipy 1.14.1, pyliftover 0.4.1 and intervaltree 3.1.0
(app/requirements_app.txt). It uses, in this order:
  1. <install folder>/python/pythonw.exe: the self-contained Python of the shared copy made by scripts/app_deploy.py;
  2. R:/.../tools/py311_app_venv: the environment used from the project checkout.
If this file was started with another Python, it re-launches itself with the first of these that exists.

pythonw has no console, so errors would vanish. Everything that goes to stderr (Python tracebacks, and native crashes via
faulthandler) is appended to an error log: logs/app_errors.log in the checkout, or the user's own
Documents/DEPICT_results/app_errors.log for the shared copy (other users may not be able to write to it). If that folder
can't be created, the log goes to %TEMP%/DEPICT_app_errors.log.

--check: run with the console python.exe (DEPICT_desktop.bat does this first). Loads every package the app needs and
opens and closes a Tk window, prints the result and exits with 1 on failure, so a broken setup on another computer shows
an error in the console window instead of a window that never appears.
"""
import datetime, faulthandler, os, subprocess, sys, traceback

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PYTHONS = [os.path.join(ROOT, "python"),
           "R:/Speliotes-Lab/Chinmay/depict_hg38_data/tools/py311_app_venv"]
CHECK = "--check" in sys.argv
_T0 = datetime.datetime.now()


def _step(msg):
    """--check only: show progress in the console, so a hang shows where it is stuck."""
    if CHECK:
        print(f"  [{(datetime.datetime.now() - _T0).total_seconds():6.1f} s] {msg}", flush=True)


_step(f"Python {sys.version.split()[0]} started from {sys.executable}")

# Tcl/Tk must use the copy that belongs to this Python, even if another program set TCL_LIBRARY/TK_LIBRARY
for _var, _sub in (("TCL_LIBRARY", "tcl8.6"), ("TK_LIBRARY", "tk8.6")):
    for _base in (sys.base_prefix, sys.prefix):
        _d = os.path.join(_base, "tcl", _sub)
        if os.path.isdir(_d):
            os.environ[_var] = _d
            break


def _same(a, b):
    try:
        return os.path.samefile(a, b)
    except OSError:
        return False


def _pythonw(prefix):
    for p in (os.path.join(prefix, "pythonw.exe"), os.path.join(prefix, "Scripts", "pythonw.exe")):
        if os.path.isfile(p):
            return p
    return None


_target = next((p for p in PYTHONS if _pythonw(p)), None)
if (_target and not CHECK and not _same(sys.prefix, _target) and not os.environ.get("DEPICT_APP_RELAUNCHED")):
    os.environ["DEPICT_APP_RELAUNCHED"] = "1"
    subprocess.Popen([_pythonw(_target), "-E", "-s", os.path.abspath(__file__)], env=os.environ.copy(), close_fds=True)
    sys.exit(0)


def _open_log():
    dirs = [os.path.join(ROOT, "logs")] if os.path.isdir(os.path.join(ROOT, ".git")) else []
    dirs.append(os.path.join(os.path.expanduser("~"), "Documents", "DEPICT_results"))
    for d in dirs:
        try:
            os.makedirs(d, exist_ok=True)
            p = os.path.join(d, "app_errors.log")
            return p, open(p, "a", buffering=1, encoding="utf-8", errors="replace")
        except OSError:
            pass
    p = os.path.join(os.environ.get("TEMP") or os.path.expanduser("~"), "DEPICT_app_errors.log")
    return p, open(p, "a", buffering=1, encoding="utf-8", errors="replace")


_step("opening the error log (Documents\\DEPICT_results\\app_errors.log)")
ERR_LOG, _err = _open_log()
_step(f"error log: {ERR_LOG}")
_err.write(f"\n===== app {'check' if CHECK else 'started'} {datetime.datetime.now():%Y-%m-%d %H:%M:%S}  "
           f"python {sys.version.split()[0]} ({sys.executable}; prefix {sys.prefix}) =====\n")

if CHECK:
    sys.path.insert(0, HERE)
    try:
        # Only the quick parts: numpy/pandas/scipy load in the app itself, behind a "Loading" window (loading them
        # from the network share can take minutes on some computers, and the check would double that).
        _step("loading tkinter")
        import tkinter
        _step("opening a test window (Tk)")
        _r = tkinter.Tk(); _r.withdraw(); _r.update(); _r.destroy()
        _step("test window closed")
        msg = f"DEPICT desktop check OK: python {sys.version.split()[0]}, Tk {tkinter.TkVersion}. Starting the app..."
        print(msg); _err.write(msg + "\n")
        sys.exit(0)
    except Exception:
        tb = traceback.format_exc()
        print(tb, file=sys.stderr); _err.write(tb)
        print(f"(also written to {ERR_LOG})", file=sys.stderr)
        sys.exit(1)

if sys.stderr is None or not sys.stderr.isatty():
    sys.stderr = _err
if sys.stdout is None:
    sys.stdout = _err
faulthandler.enable(file=_err, all_threads=True)      # native crashes (access violations) leave a stack trace here
os.environ["DEPICT_APP_ERROR_LOG"] = ERR_LOG

sys.path.insert(0, HERE)
try:
    # numpy/pandas/scipy load slowly from a network share: show a small window meanwhile
    _splash = None
    try:
        import tkinter as _tk
        _splash = _tk.Tk(); _splash.title("DEPICT desktop"); _splash.resizable(False, False)
        _tk.Label(_splash, text="Loading DEPICT desktop...\n\nThe first start on a computer can take a few minutes.",
                  padx=40, pady=30, justify="center").pack()
        _splash.update()
    except Exception:
        traceback.print_exc(file=_err)
    _t = datetime.datetime.now()
    from depict_app.gui import main
    _err.write(f"packages loaded in {(datetime.datetime.now() - _t).total_seconds():.1f} s\n")
    if _splash is not None:
        _splash.destroy()
    main()
except Exception:
    traceback.print_exc(file=_err)
    _err.write(f"sys.path={sys.path!r}\n")
    try:
        import tkinter as tk
        from tkinter import messagebox
        r = tk.Tk(); r.withdraw()
        messagebox.showerror("DEPICT desktop", "The app stopped with an error. Details are in\n" + ERR_LOG +
                             "\n\n" + traceback.format_exc()[-2000:])
    except Exception:
        pass
