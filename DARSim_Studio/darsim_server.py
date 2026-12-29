#!/usr/bin/env python3
"""
DARSim Studio - local backend for DARSim_Studio.html

Interface for the DARSim simulator released at https://github.com/ADMIRE-Public/darsim

Pure Python standard library (no pip installs needed). It:
  * keeps a local clone of the DARSim GitHub repository up to date (on start-up and on demand),
  * lists the Examples and IntegrationTests of that repository as runnable cases,
  * writes run folders and launches the locally installed MATLAB in batch mode
    (fracture pre-processing with DARSimFracGen is done automatically when a case needs it),
  * streams the MATLAB log, compares integration-test runs with their benchmark, and
  * parses DARSim's legacy VTK output and field files into compact binary arrays for the viewer.

Usage:  python3 darsim_server.py [--port 8766] [--no-browser] [--no-update]
Then open http://127.0.0.1:8766/
"""
import argparse
import array
import glob
import hashlib
import json
import os
import re
import shutil
import signal
import struct
import subprocess
import sys
import threading
import time
import traceback
import webbrowser
from datetime import datetime
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import urlparse, parse_qs
import urllib.request
import zipfile
import io
import tempfile

HERE = os.path.dirname(os.path.realpath(__file__))   # realpath: _static() compares against realpath()
CONFIG_FILE = os.path.join(HERE, "darsim_config.json")
HTML_FILE = "DARSim_Studio.html"
# version of this server's code: a newer start replaces an older server that still holds the port (see take_over_port)
CODE_VERSION = "%d" % os.path.getmtime(os.path.realpath(__file__))
COMPAT_DIR = os.path.join(HERE, "matlab_compat")
STOP_DIR = os.path.join(COMPAT_DIR, "studio_stop")   # end_of_sim_evaluator.m: TIMESTEPS limit and the graceful Stop
# Permeability library of DARSim Studio: field files a new case can start from (see Permeabilities/README.md)
PERM_LIB_DIR = os.path.join(HERE, "Permeabilities")

DEFAULT_CONFIG = {
    # The repository is cloned to <workspace>/darsim; runs go to <workspace>/Runs.
    # Keep the workspace outside cloud-synced folders (large VTK output).
    "workspace": os.path.join(os.path.expanduser("~"), "DARSim_Studio_Workspace"),
    "matlab": "auto",
    "port": 8766,
    "auto_update_on_start": True,
    "repo": {"url": "https://github.com/ADMIRE-Public/darsim.git", "branch": "main"},
}


# --------------------------------------------------------------------------- config
def load_config():
    cfg = json.loads(json.dumps(DEFAULT_CONFIG))
    if os.path.isfile(CONFIG_FILE):
        try:
            with open(CONFIG_FILE, encoding="utf-8") as f:
                user = json.load(f)
            for k, v in user.items():
                if isinstance(v, dict) and isinstance(cfg.get(k), dict):
                    cfg[k].update(v)
                else:
                    cfg[k] = v
        except Exception as e:
            print("WARNING: could not read %s: %s" % (CONFIG_FILE, e))
    else:
        save_config(cfg)
    cfg["workspace"] = os.path.abspath(os.path.expanduser(cfg["workspace"]))
    return cfg


def save_config(cfg):
    with open(CONFIG_FILE, "w", encoding="utf-8") as f:
        json.dump(cfg, f, indent=2)


CFG = load_config()


def ws(*p):
    return os.path.join(CFG["workspace"], *p)


def repo_dir(*p):
    return ws("darsim", *p)


def runs_dir(*p):
    return ws("Runs", *p)


def cases_dir(*p):
    """Your own cases (made with New case): <workspace>/Cases/<name>."""
    return ws("Cases", *p)


def fracgen_dir():
    return repo_dir("src", "darsim_legacy", "FracturesGenerator")


ROOTS = {
    "repo": lambda: repo_dir(),
    "src": lambda: repo_dir("src"),
    "examples": lambda: repo_dir("Examples"),
    "tests": lambda: repo_dir("IntegrationTests"),
    "runs": lambda: runs_dir(),
    "perms": lambda: PERM_LIB_DIR,
    "cases": lambda: cases_dir(),
}


def resolve(root, rel):
    """Map (root, relative path) to an absolute path, refusing to escape the root."""
    if root not in ROOTS:
        raise ValueError("unknown root %r" % root)
    base = os.path.realpath(ROOTS[root]())
    p = os.path.realpath(os.path.join(base, rel or ""))
    if p != base and not p.startswith(base + os.sep):
        raise ValueError("path outside of root")
    return p


# --------------------------------------------------------------------------- MATLAB
def matlab_candidates():
    found = []
    pats = ["/Applications/MATLAB_R*.app/bin/matlab",
            os.path.expanduser("~/Applications/MATLAB_R*.app/bin/matlab"),
            "/usr/local/MATLAB/R*/bin/matlab", "/opt/MATLAB/R*/bin/matlab",
            r"C:\Program Files\MATLAB\R*\bin\matlab.exe"]
    for pat in pats:
        found += glob.glob(pat)
    w = shutil.which("matlab")
    if w:
        found.append(os.path.realpath(w))

    def rel(p):
        m = re.search(r"R(\d{4})([ab])", p)
        return (m.group(1), m.group(2)) if m else ("0", "a")
    return sorted(set(found), key=rel, reverse=True)


def matlab_path():
    m = CFG.get("matlab", "auto")
    if m and m != "auto" and os.path.isfile(m):
        return m
    c = matlab_candidates()
    return c[0] if c else None


# Toolboxes named in DARSim's README / used by its code. Detected from the install folder,
# so no MATLAB start is needed.  folder name under <matlabroot>/toolbox -> (label, consequence)
TOOLBOXES = {
    "curvefit": ("Curve Fitting Toolbox", "required by DARSim (README)"),
    "parallel": ("Parallel Computing Toolbox", "DARSim Studio substitutes a serial stand-in for gcp(); "
                 "parallel runs (cores > 1) are not possible"),
    "symbolic": ("Symbolic Math Toolbox", "needed by the BlackOil fluid models (vpasolve in "
                 "Thermo_CO2_Brine_BlackOil / Thermo_H2_Brine_BlackOil)"),
}


def matlab_root(mat):
    if not mat:
        return None
    d = os.path.dirname(os.path.dirname(os.path.realpath(mat)))  # .../bin/matlab -> root
    return d if os.path.isdir(os.path.join(d, "toolbox")) else None


def toolbox_info(mat):
    root = matlab_root(mat)
    if not root:
        return {}
    return {k: {"name": n, "why": why, "installed": os.path.isdir(os.path.join(root, "toolbox", k))}
            for k, (n, why) in TOOLBOXES.items()}


# --------------------------------------------------------------------------- git
UPDATE = {"running": False, "log": "", "last": None, "error": None}
UPDATE_LOCK = threading.Lock()


def git(args, cwd=None, timeout=1800):
    try:
        r = subprocess.run(["git"] + args, cwd=cwd, capture_output=True, text=True, timeout=timeout)
    except FileNotFoundError:
        return 127, "git is not installed"
    return r.returncode, (r.stdout + r.stderr).strip()


def have_git():
    rc, _ = git(["--version"], timeout=60)
    return rc == 0


# Without git (common on student laptops) DARSim is downloaded as a zip archive from GitHub instead.
# The copy then carries a marker file with the commit it was downloaded from.
ZIP_MARKER = ".darsim_studio_download.json"


def github_slug():
    m = re.match(r"https?://github\.com/([^/]+)/([^/.]+)", CFG["repo"]["url"])
    return (m.group(1), m.group(2)) if m else None


def http_get(url, timeout=60):
    req = urllib.request.Request(url, headers={"User-Agent": "DARSim-Studio"})
    return urllib.request.urlopen(req, timeout=timeout)


def latest_commit_github(branch):
    owner, repo = github_slug()
    with http_get("https://api.github.com/repos/%s/%s/commits/%s" % (owner, repo, branch)) as r:
        c = json.load(r)
    return {"sha": c["sha"], "commit": c["sha"][:7], "date": c["commit"]["committer"]["date"].replace("T", " ").replace("Z", " +0000"),
            "message": c["commit"]["message"].split("\n")[0], "author": c["commit"]["author"]["name"]}


def download_zip(branch):
    if not github_slug():
        raise RuntimeError("git is not installed, and the zip download only works for GitHub repositories")
    owner, repo = github_slug()
    try:
        info = latest_commit_github(branch)
    except Exception as e:          # API limit / offline: download anyway, without commit details
        _ulog("(could not read the latest commit from the GitHub API: %s)" % e)
        info = {"sha": None, "commit": "zip"}
    d = repo_dir()
    old = {}
    if os.path.isfile(os.path.join(d, ZIP_MARKER)):
        old = json.load(open(os.path.join(d, ZIP_MARKER), encoding="utf-8"))
        if info["sha"] and old.get("sha") == info["sha"] and os.path.isfile(os.path.join(d, "src", "DARSim.m")):
            _ulog("already up to date (%s)" % info["commit"])
            return
    url = "https://codeload.github.com/%s/%s/zip/refs/heads/%s" % (owner, repo, branch)
    _ulog("git not found - downloading %s (about 150 MB) ..." % url)
    tmp = ws(".download")
    shutil.rmtree(tmp, ignore_errors=True)
    os.makedirs(tmp)
    zp = os.path.join(tmp, "darsim.zip")
    with http_get(url, timeout=600) as r, open(zp, "wb") as f:
        shutil.copyfileobj(r, f, 1 << 20)
    _ulog("extracting ...")
    with zipfile.ZipFile(zp) as z:
        z.extractall(tmp)
    inner = [x for x in os.listdir(tmp) if os.path.isdir(os.path.join(tmp, x))]
    if len(inner) != 1 or not os.path.isfile(os.path.join(tmp, inner[0], "src", "DARSim.m")):
        raise RuntimeError("the downloaded archive does not look like DARSim")
    info.update(branch=branch, url=CFG["repo"]["url"], downloaded=datetime.now().isoformat(timespec="seconds"))
    with open(os.path.join(tmp, inner[0], ZIP_MARKER), "w", encoding="utf-8") as f:
        json.dump(info, f, indent=1)
    if os.path.isdir(d):
        if not os.path.isfile(os.path.join(d, ZIP_MARKER)) and os.listdir(d):
            raise RuntimeError("%s exists but is not a DARSim download - move it away and try again" % d)
        shutil.rmtree(d)
    os.replace(os.path.join(tmp, inner[0]), d)
    shutil.rmtree(tmp, ignore_errors=True)
    _ulog("downloaded %s" % info["commit"] if not old else "updated %s -> %s" % (old.get("commit"), info["commit"]))


def repo_installed():
    return os.path.isfile(repo_dir("src", "DARSim.m"))


def repo_info():
    d = repo_dir()
    if os.path.isfile(os.path.join(d, ZIP_MARKER)) and repo_installed():
        m = json.load(open(os.path.join(d, ZIP_MARKER), encoding="utf-8"))
        return {"exists": True, "path": d, "url": m.get("url"), "commit": m.get("commit"), "date": m.get("date") or m.get("downloaded"),
                "message": m.get("message", ""), "author": m.get("author", ""), "branch": m.get("branch"), "download": True}
    if not os.path.isdir(os.path.join(d, ".git")):
        return {"exists": False}
    rc, out = git(["log", "-1", "--format=%h|%ci|%s|%an"], cwd=d)
    info = {"exists": True, "path": d, "url": CFG["repo"]["url"]}
    if rc == 0 and out:
        h, date, msg, author = (out.split("|", 3) + ["", "", "", ""])[:4]
        info.update(commit=h, date=date, message=msg, author=author)
    rc, br = git(["rev-parse", "--abbrev-ref", "HEAD"], cwd=d)
    if rc == 0:
        info["branch"] = br
    return info


def _ulog(msg):
    UPDATE["log"] += msg.rstrip() + "\n"
    print("[update] " + msg.rstrip())


def update_repo():
    with UPDATE_LOCK:
        if UPDATE["running"]:
            return False
        UPDATE.update(running=True, log="", error=None)
    try:
        os.makedirs(ws(), exist_ok=True)
        os.makedirs(runs_dir(), exist_ok=True)
        url, branch = CFG["repo"]["url"], CFG["repo"].get("branch") or "main"
        d = repo_dir()
        if not os.path.isdir(os.path.join(d, ".git")) and (os.path.isfile(os.path.join(d, ZIP_MARKER)) or not have_git()):
            download_zip(branch)
        elif not os.path.isdir(os.path.join(d, ".git")):
            _ulog("Cloning %s (about 180 MB; this takes a minute the first time) ..." % url)
            rc, out = git(["clone", "--depth", "1", "--branch", branch, url, d])
            _ulog(out or "done")
            if rc != 0:
                shutil.rmtree(d, ignore_errors=True)
                _ulog("git clone failed - trying the zip download instead")
                download_zip(branch)
        else:
            # Only tracked files count: DARSim itself writes CornerPointGridData.mat / Output folders
            # into the repository when people run examples there, which must not block an update.
            rc, dirty = git(["status", "--porcelain", "--untracked-files=no"], cwd=d)
            if dirty:
                _ulog("The local DARSim copy has modified files - skipping the update so nothing is lost:\n" + dirty)
            else:
                rc, cur = git(["remote", "get-url", "origin"], cwd=d)
                if cur.strip() != url:
                    _ulog("Repository moved, switching origin %s -> %s" % (cur.strip(), url))
                    git(["remote", "set-url", "origin", url], cwd=d)
                before = repo_info().get("commit")
                _ulog("Fetching latest DARSim (%s) ..." % branch)
                rc, out = git(["fetch", "--depth", "1", "origin", branch], cwd=d)
                if rc != 0:
                    _ulog(out)
                    raise RuntimeError("git fetch failed (offline?)")
                git(["reset", "--hard", "FETCH_HEAD"], cwd=d)
                after = repo_info().get("commit")
                _ulog("already up to date (%s)" % after if before == after else "updated %s -> %s" % (before, after))
        _CASE_CACHE["key"] = None
        UPDATE["last"] = datetime.now().isoformat(timespec="seconds")
        _ulog("DARSim is up to date.")
    except Exception as e:
        UPDATE["error"] = str(e)
        _ulog("ERROR: %s" % e)
    finally:
        UPDATE["running"] = False
    return True


# --------------------------------------------------------------------------- deck reading (server side)
def deck_lines(text):
    return [l.strip() for l in text.replace("\r", "").split("\n")]


def kw_value(lines, kw, off=1):
    """Value `off` non-comment lines after keyword `kw` (None if absent)."""
    pat = re.compile(r"^" + re.escape(kw) + r"(?![A-Za-z0-9_])")
    for i, l in enumerate(lines):
        if l.startswith("--") or not pat.match(l):
            continue
        j, c = i, 0
        while c < off:
            j += 1
            if j >= len(lines):
                return None
            if lines[j] and not lines[j].startswith("--"):
                c += 1
        return lines[j]
    return None


def is_number(s):
    try:
        float(s)
        return True
    except (TypeError, ValueError):
        return False


def case_summary(text, settings):
    """Short description of a case, derived from its deck (used for the case menu)."""
    L, S = deck_lines(text), deck_lines(settings)
    grid = kw_value(L, "GRID_DISCRETIZATION") or "CartesianGrid"
    fm = kw_value(L, "FLUID_MODEL") or "?"
    comps = kw_value(L, "COMPONENT_LIST") or ""
    frac = (kw_value(L, "FRACTURED") or "OFF").upper() == "ON"
    adm = kw_value(S, "ADM") == "1"
    perm = [kw_value(L, "PERMEABILITY_" + a) for a in "XYZ"]
    perm = [kw_value(L, "PERMEABILITY_" + a, 2) if p == "INCLUDE" else p for p, a in zip(perm, "XYZ")]
    tags = [{"CartesianGrid": "Cartesian", "CornerPointGrid": "Corner-point",
             "UnstructuredGrid": "Unstructured"}.get(grid, grid), fm]
    if comps:
        tags.append(comps)
    if frac:
        tags.append("pEDFM fractures")
    if adm:
        tags.append("ADM")
    if any(p and not is_number(p) for p in perm):
        tags.append("heterogeneous k")
    elif all(p and is_number(p) for p in perm) and len({float(p) for p in perm}) > 1:
        tags.append("anisotropic k")
    if kw_value(L, "FACIES_INDEX"):
        tags.append("facies")
    if (kw_value(L, "HYSTERESIS") or "").upper() == "ON":
        tags.append("hysteresis")
    if kw_value(L, "DIFFUSION_CONSTANTS") is not None:
        tags.append("diffusion")
    if kw_value(L, "INITIAL_STATE"):
        tags.append("initial-state file")
    if "Energy" in fm or "Geothermal" in fm:
        tags.append("thermal")
    N = [kw_value(L, "SPECGRID", k) for k in (1, 2, 3)]
    cells = None
    if grid != "UnstructuredGrid" and all(is_number(n) for n in N):
        cells = int(float(N[0]) * float(N[1]) * float(N[2]))
    return {"title": kw_value(L, "TITLE") or "", "grid": grid, "fluidModel": fm, "components": comps,
            "fractured": frac, "adm": adm, "tags": tags, "cells": cells,
            "wells": sum(1 for l in L if l.startswith("WELL_START")),
            "needsSymbolic": fm == "BlackOil"}


# --------------------------------------------------------------------------- cases
MAIN_INPUT_RE = re.compile(r"^\s*TOTAL_TIME\b", re.M)
_CASE_CACHE = {"key": None, "cases": []}


def is_main_input(path):
    try:
        if os.path.getsize(path) > 2_000_000:
            return False
        with open(path, errors="replace", encoding="utf-8") as f:
            txt = f.read()
        return bool(MAIN_INPUT_RE.search(txt)) and "WELL_START" in txt
    except Exception:
        return False


def read_text(path):
    with open(path, errors="replace", encoding="utf-8") as f:
        return f.read()


def find_description(d, stop):
    """Example_Description*.pdf in the case folder or one of its parents (up to `stop`)."""
    d, stop = os.path.realpath(d), os.path.realpath(stop)
    while True:
        pdfs = sorted(glob.glob(os.path.join(d, "*.pdf")))
        if pdfs:
            return pdfs[0]
        if d == stop or len(d) <= len(stop):
            return None
        d = os.path.dirname(d)


def scan_root(root):
    base = ROOTS[root]()
    out = []
    if not os.path.isdir(base):
        return out
    for dirpath, dirnames, filenames in os.walk(base):
        dirnames[:] = sorted(x for x in dirnames if not x.startswith(".") and x not in
                             ("Output", "Output_benchmark", "Output_FracGen", "helper_scripts"))
        if "SimulatorSettings.txt" not in filenames:
            continue
        inputs = [f for f in sorted(filenames) if f.lower().endswith(".txt") and f != "SimulatorSettings.txt"
                  and is_main_input(os.path.join(dirpath, f))]
        if not inputs:
            continue
        rel = os.path.relpath(dirpath, base).replace(os.sep, "/")   # "/" on every OS (used in URLs and the UI)
        try:
            summ = case_summary(read_text(os.path.join(dirpath, inputs[0])),
                                read_text(os.path.join(dirpath, "SimulatorSettings.txt")))
        except Exception:
            summ = {"tags": []}
        pdf = find_description(dirpath, base)
        c = {"root": root, "dir": rel, "inputs": inputs, **summ,
             "benchmark": os.path.isdir(os.path.join(dirpath, "Output_benchmark")),
             "description": os.path.relpath(pdf, repo_dir()).replace(os.sep, "/") if pdf else None}
        out.append(c)
    return out


def list_cases():
    key = repo_info().get("commit")
    if key and _CASE_CACHE["key"] == key:
        return _CASE_CACHE["cases"]
    cases = scan_root("examples") + scan_root("tests")
    _CASE_CACHE.update(key=key, cases=cases)
    return cases


def list_all_cases():
    """Examples and tests of the repository (cached) plus your own cases (always re-read)."""
    return list_cases() + scan_root("cases")


# --------------------------------------------------------------------------- permeability library
# Field files a case can take its permeability from: the files in DARSim Studio's Permeabilities/
# folder, and the permeability files the Examples and IntegrationTests of the DARSim clone include.
# Only files with an "nx ny nz" header are listed (their grid size is known).
FIELD_EXT = (".txt", ".dat")
_PERMLIB_CACHE = {"key": None, "data": None}


_FIELD_INFO = {}


def field_info(path):
    """(dims or None, n, (min, max) or None) of a field file, read once per file version."""
    st = os.stat(path)
    k = (path, st.st_mtime, st.st_size)
    if k not in _FIELD_INFO:
        dims, n, mm = None, 0, None
        if st.st_size < 60e6:
            with open(path, "rb") as f:
                toks = f.read().split()
            dims, n = field_header_tokens(toks)
            try:
                vals = [float(t) for t in (toks[3:] if dims else toks)]
                vals = [v for v in vals if v == v]
                mm = (min(vals), max(vals)) if vals else None
            except ValueError:
                pass
        _FIELD_INFO[k] = (dims, n, mm)
    return _FIELD_INFO[k]


def guess_perm_unit(stats):
    # values below 1e-6 can only be m2; larger ones are mD (DARSim's two permeability units)
    return None if not stats else ("m2" if stats[1] < 1e-6 else "mD")


def _lib_entry(root, rel, path, dims, n, extra):
    st = field_info(path)[2]
    e = {"root": root, "path": rel, "name": os.path.basename(rel), "dims": dims, "n": n,
         "min": st[0] if st else None, "max": st[1] if st else None,
         "unit": None, "scale": "Linear", "length": None, "description": "", "usedBy": []}
    e.update({k: v for k, v in extra.items() if v is not None})
    if not e["unit"]:
        e["unit"] = guess_perm_unit(st) if e["scale"] == "Linear" else "m2"
    return e


def perm_library():
    # Permeabilities/ and its sub-folders; a folder's _info.json gives defaults for its files, <name>.json overrides them
    listing = []
    if os.path.isdir(PERM_LIB_DIR):
        for dp, dn, fn in os.walk(PERM_LIB_DIR):
            dn[:] = sorted(x for x in dn if not x.startswith("."))
            rel = os.path.relpath(dp, PERM_LIB_DIR)
            listing += [(f if rel == "." else rel.replace(os.sep, "/") + "/" + f) for f in sorted(fn) if not f.startswith(".")]
    key = (repo_info().get("commit"),
           tuple((f, os.path.getmtime(os.path.join(PERM_LIB_DIR, f))) for f in listing))
    if _PERMLIB_CACHE["key"] == key:
        return _PERMLIB_CACHE["data"]

    def read_json(p):
        try:
            with open(p, encoding="utf-8") as fh:
                return json.load(fh)
        except Exception as ex:
            return {"description": "(could not read %s: %s)" % (os.path.basename(p), ex)}

    library, folder_info = [], {}
    for f in listing:
        if not f.lower().endswith(FIELD_EXT) or os.path.basename(f).lower() == "readme.txt":
            continue
        p = os.path.join(PERM_LIB_DIR, f)
        folder = os.path.dirname(f)
        if folder not in folder_info:
            fi = os.path.join(PERM_LIB_DIR, folder, "_info.json")
            folder_info[folder] = read_json(fi) if os.path.isfile(fi) else {}
        meta = dict(folder_info[folder])
        # a set ("set": {"X", "Y", "Z", "POROSITY": file}) is listed once, under its X file
        fset = meta.get("set") or {}
        if fset and os.path.basename(f) in [v for k, v in fset.items() if k != "X"]:
            continue
        side = os.path.splitext(p)[0] + ".json"     # optional: {"unit", "scale", "length", "description"}
        if os.path.isfile(side):
            meta.update(read_json(side))
        dims, n, _ = field_info(p)
        e = _lib_entry("perms", f, p, dims, n, {k: meta.get(k) for k in ("unit", "scale", "length", "description")})
        e["folder"] = folder
        if fset and fset.get("X") == os.path.basename(f):
            e["set"] = {k: (folder + "/" + v if folder else v) for k, v in fset.items()}
        if not dims:
            e["problem"] = "no 'nx ny nz' header, or the header does not match the number of values"
        library.append(e)

    repo, by_hash = [], {}
    for c in (list_cases() if repo_installed() else []):
        d = resolve(c["root"], c["dir"])
        try:
            L = deck_lines(read_text(os.path.join(d, c["inputs"][0])))
        except OSError:
            continue
        if (kw_value(L, "GRID_DISCRETIZATION") or "CartesianGrid") != "CartesianGrid":
            continue
        refs = {kw: f for kw, f in deck_field_files(L).items() if kw.startswith("PERMEABILITY_")}
        unit, scale = kw_value(L, "PERMEABILITY_UNIT"), kw_value(L, "PERMEABILITY_SCALE") or "Linear"
        length = [kw_value(L, "DIMENSION", k) for k in (1, 2, 3)]
        length = [float(x) for x in length] if all(is_number(x) for x in length) else None
        label = ("Examples/" if c["root"] == "examples" else "IntegrationTests/") + c["dir"]
        for kw, f in refs.items():
            p = os.path.join(d, f)
            if not os.path.isfile(p):
                continue
            dims, n, _ = field_info(p)
            if not dims:
                continue
            with open(p, "rb") as fh:
                h = hashlib.md5(fh.read()).hexdigest()
            if h not in by_hash:
                rel = (c["dir"] + "/" + f) if c["dir"] != "." else f
                by_hash[h] = _lib_entry(c["root"], rel, p, dims, n, {"unit": unit, "scale": scale, "length": length})
                repo.append(by_hash[h])
            e = by_hash[h]
            use = "%s (k%s)" % (label, kw[-1].lower())
            if use not in e["usedBy"]:
                e["usedBy"].append(use)
    data = {"libDir": PERM_LIB_DIR, "library": library, "repo": repo}
    _PERMLIB_CACHE.update(key=key, data=data)
    return data


def case_payload(root, rel, input_name=None):
    d = resolve(root, rel)
    files = sorted(f for f in os.listdir(d) if os.path.isfile(os.path.join(d, f)) and not f.endswith(".original"))
    if not input_name:
        cands = [f for f in files if f.lower().endswith(".txt") and f != "SimulatorSettings.txt"
                 and is_main_input(os.path.join(d, f))]
        input_name = cands[0] if cands else None
    if not input_name:
        raise ValueError("no DARSim input file found in %s" % rel)
    sp = os.path.join(d, "SimulatorSettings.txt")
    out = {
        "root": root, "dir": rel, "absDir": d, "inputName": input_name,
        "input": read_text(os.path.join(d, input_name)),
        "settings": read_text(sp) if os.path.isfile(sp) else "",
        "files": files,
        "fieldDims": case_field_dims(d, files),
    }
    if root not in ("runs", "cases"):
        pdf = find_description(d, ROOTS[root]())
        out["description"] = os.path.relpath(pdf, repo_dir()).replace(os.sep, "/") if pdf else None
        out["benchmark"] = os.path.isdir(os.path.join(d, "Output_benchmark"))
    return out


# --------------------------------------------------------------------------- numeric field files
_FIELD_CACHE = {}


def load_field(path):
    """DARSim field file (permeability, porosity, facies, ...): 'nx ny nz' followed by the values
    (x fastest), or just one value per cell without header (facies index files)."""
    st = os.stat(path)
    k = (path, st.st_mtime)
    if k in _FIELD_CACHE:
        return _FIELD_CACHE[k]
    with open(path, "rb") as f:
        toks = f.read().split()
    dims, vals = None, toks
    if len(toks) > 3:
        try:
            h = [float(t) for t in toks[:3]]
            if all(x > 0 and x == int(x) for x in h) and int(h[0] * h[1] * h[2]) == len(toks) - 3:
                dims, vals = [int(x) for x in h], toks[3:]
        except ValueError:
            pass
    a = array.array("f", map(float, vals))
    res = ({"dims": dims, "n": len(a)}, a.tobytes())
    _FIELD_CACHE.clear()
    _FIELD_CACHE[k] = res
    return res


# --------------------------------------------------------------------------- property files vs. grid
# DARSim requires a property file to match SPECGRID exactly (generate_permeability_field.m). For a
# smaller Cartesian grid, Studio crops the file in the run folder to its first Nx x Ny x Nz cells
# (the region at the origin), keeping the values exactly as written.
FIELD_KWS = ("PERMEABILITY_X", "PERMEABILITY_Y", "PERMEABILITY_Z", "POROSITY", "FACIES_INDEX")


def field_header(path):
    """(dims or None, number of values) of a field file; dims only when a matching 'nx ny nz' header is present."""
    try:
        with open(path, "rb") as f:
            toks = f.read().split()
    except OSError:
        return None, 0
    return field_header_tokens(toks)


def field_header_tokens(toks):
    if len(toks) > 3:
        try:
            h = [float(t) for t in toks[:3]]
            if all(x > 0 and x == int(x) for x in h) and int(h[0] * h[1] * h[2]) == len(toks) - 3:
                return [int(x) for x in h], len(toks) - 3
        except ValueError:
            pass
    return None, len(toks)


def deck_field_files(lines):
    """{keyword: file name} for the property keywords that reference a file."""
    out = {}
    for kw in FIELD_KWS:
        v = kw_value(lines, kw, 1)
        if v == "INCLUDE":
            v = kw_value(lines, kw, 2)
        if v and not is_number(v) and v.lower() != "nan":
            out[kw] = os.path.basename(v)
    return out


def case_field_dims(d, files):
    dims = {}
    for f in files:
        if f.lower().endswith((".txt", ".dat")) and f != "SimulatorSettings.txt":
            p = os.path.join(d, f)
            if os.path.isfile(p + ".original"):     # cropped in a run: report the file a new run starts from
                p += ".original"
            if os.path.getsize(p) < 50e6:
                dm, n = field_header(p)
                if dm or n > 8:
                    dims[f] = {"dims": dm, "n": n}
    return dims


def crop_property_files(rd, lines):
    """Crop property files in run folder `rd` that are larger than the Cartesian grid. Returns a list of notes."""
    if (kw_value(lines, "GRID_DISCRETIZATION") or "CartesianGrid") != "CartesianGrid":
        return []
    try:
        grid = [int(float(kw_value(lines, "SPECGRID", k))) for k in (1, 2, 3)]
    except (TypeError, ValueError):
        return []
    refs = deck_field_files(lines)
    headers = {f: field_header(os.path.join(rd, f)) for f in set(refs.values()) if os.path.isfile(os.path.join(rd, f))}
    known = [h[0] for h in headers.values() if h[0]]
    notes = []
    for f, (dims, n) in headers.items():
        has_header = dims is not None
        if not has_header:                       # headerless (facies): borrow the dims of a header file of the same size
            dims = next((dm for dm in known if dm[0] * dm[1] * dm[2] == n), None)
        if not dims or dims == grid or any(g > d for g, d in zip(grid, dims)):
            continue
        p = os.path.join(rd, f)
        with open(p, "rb") as fh:
            toks = fh.read().split()
        vals = toks[3:] if has_header else toks
        nx, ny, nz = dims
        keep = [vals[i + nx * (j + ny * k)] for k in range(grid[2]) for j in range(grid[1]) for i in range(grid[0])]
        os.replace(p, p + ".original")
        with open(p, "wb") as fh:
            if has_header:
                fh.write(("%d\n%d\n%d\n" % tuple(grid)).encode())
            fh.write(b"\n".join(keep) + b"\n")
        notes.append({"file": f, "from": dims, "to": grid})
    return notes


# --------------------------------------------------------------------------- legacy VTK
class VTK:
    """Minimal reader for the legacy VTK files DARSim writes (ASCII or BINARY)."""

    def __init__(self, path):
        with open(path, "rb") as f:
            self.buf = f.read()
        self.pos = 0
        self.meta = {"dataset": None, "arrays": []}
        self.arrays = {}
        self.geom = {}
        self._parse()

    def _line(self):
        b = self.buf
        while True:
            if self.pos >= len(b):
                return None
            e = b.find(b"\n", self.pos)
            if e < 0:
                e = len(b)
            s = b[self.pos:e].decode("latin-1").strip()
            self.pos = e + 1
            if s:
                return s

    def _read(self, n, dtype):
        """Read n numbers of a VTK type ('float','double','int',...)."""
        if self.binary:
            code, size = {"float": ("f", 4), "double": ("d", 8), "int": ("i", 4), "long": ("q", 8),
                          "unsigned_char": ("B", 1), "vtktypeint64": ("q", 8)}[dtype.lower()]
            a = array.array(code)
            a.frombytes(self.buf[self.pos:self.pos + n * size])
            if len(a) != n:
                raise ValueError("truncated VTK file (still being written?)")
            if sys.byteorder == "little" and size > 1:
                a.byteswap()
            self.pos += n * size
            return a
        out = []
        while len(out) < n:
            ln = self._line()
            if ln is None:
                raise ValueError("truncated VTK file")
            out += ln.split()
        conv = int if dtype.lower() in ("int", "long", "unsigned_char", "vtktypeint64") else float
        return array.array("d" if conv is float else "i", map(conv, out[:n]))

    def _parse(self):
        self._line()  # '# vtk DataFile'
        self.meta["title"] = self._line()
        self.binary = self._line().upper().startswith("BINARY")
        n_cells = None
        while True:
            ln = self._line()
            if ln is None:
                break
            t = ln.split()
            kw = t[0].upper()
            if kw == "DATASET":
                self.meta["dataset"] = t[1].upper()
            elif kw == "DIMENSIONS":
                self.meta["dims"] = [int(x) for x in t[1:4]]
            elif kw in ("X_COORDINATES", "Y_COORDINATES", "Z_COORDINATES"):
                self.geom[kw[0].lower()] = list(self._read(int(t[1]), t[2]))
            elif kw == "POINTS":
                self.geom["points"] = self._read(3 * int(t[1]), t[2])
                self.meta["npoints"] = int(t[1])
            elif kw == "CELLS":
                self.geom["cells"] = self._read(int(t[2]), "int")
                self.meta["ncellsGeom"] = int(t[1])
            elif kw == "CELL_TYPES":
                self.geom["types"] = self._read(int(t[1]), "int")
            elif kw in ("LINES", "POLYGONS", "VERTICES"):
                self.geom[kw.lower()] = self._read(int(t[2]), "int")
            elif kw == "CELL_DATA":
                n_cells = int(t[1])
                self.meta["ncells"] = n_cells
            elif kw == "POINT_DATA":
                break  # DARSim does not write point data
            elif kw in ("SCALARS", "VECTORS"):
                name, dtype = t[1], t[2]
                ncomp = 3 if kw == "VECTORS" else (int(t[3]) if len(t) > 3 else 1)
                if kw == "SCALARS":
                    save = self.pos
                    nxt = self._line()
                    if not (nxt and nxt.upper().startswith("LOOKUP_TABLE")):
                        self.pos = save
                a = self._read(n_cells * ncomp, dtype)
                base, i = name, 2
                while name in self.arrays:
                    name = "%s_%d" % (base, i)
                    i += 1
                self.arrays[name] = a
                self.meta["arrays"].append({"name": name, "ncomp": ncomp})
            elif kw == "FIELD":
                break

    def array_f32(self, name):
        return array.array("f", self.arrays[name]).tobytes()

    def structured_axes(self):
        """x, y, z coordinate lists of a STRUCTURED_GRID whose points form an axis-aligned box grid (as DARSim's ADM
        coarse levels do), else None."""
        if self.meta.get("dataset") != "STRUCTURED_GRID" or "points" not in self.geom or not self.meta.get("dims"):
            return None
        p, (nx, ny, nz) = self.geom["points"], self.meta["dims"]
        if len(p) != 3 * nx * ny * nz:
            return None
        P = lambda i, j, k, c: p[3 * (i + nx * (j + ny * k)) + c]
        x = [P(i, 0, 0, 0) for i in range(nx)]
        y = [P(0, j, 0, 1) for j in range(ny)]
        z = [P(0, 0, k, 2) for k in range(nz)]
        tol = 1e-9 * max(1.0, max(abs(v) for v in p))
        for k in range(nz):
            for j in range(ny):
                for i in range(nx):
                    q = 3 * (i + nx * (j + ny * k))
                    if abs(p[q] - x[i]) > tol or abs(p[q + 1] - y[j]) > tol or abs(p[q + 2] - z[k]) > tol:
                        return None
        return x, y, z

    def structured_cells(self):
        """Hexahedra (VTK type 12) of a STRUCTURED_GRID, for grids that are not axis-aligned boxes."""
        nx, ny, nz = self.meta["dims"]
        cx, cy, cz = max(1, nx - 1), max(1, ny - 1), max(1, nz - 1)
        pid = lambda i, j, k: min(i, nx - 1) + nx * (min(j, ny - 1) + ny * min(k, nz - 1))
        cells, types = array.array("i"), array.array("i")
        for k in range(cz):
            for j in range(cy):
                for i in range(cx):
                    ids = [pid(i, j, k), pid(i + 1, j, k), pid(i + 1, j + 1, k), pid(i, j + 1, k),
                           pid(i, j, k + 1), pid(i + 1, j, k + 1), pid(i + 1, j + 1, k + 1), pid(i, j + 1, k + 1)]
                    cells.append(8)
                    cells.extend(ids)
                    types.append(12)
        return cells, types

    def info(self):
        m = dict(self.meta)
        g = self.geom
        for k in ("x", "y", "z"):
            if k in g:
                m[k] = g[k]
        if m["dataset"] == "STRUCTURED_GRID":
            ax = self.structured_axes()
            if ax:   # drawn like a rectilinear grid
                m["x"], m["y"], m["z"] = [list(v) for v in ax]
        if m["dataset"] == "POLYDATA" and "points" in g:
            m["points"] = list(g["points"])
            m["lines"] = list(g.get("lines", []))
        return m

    def geometry_bytes(self):
        """points (f32) + cell connectivity (i32) + cell types (i32) for structured/unstructured grids."""
        pts = array.array("f", self.geom.get("points", []))
        cells = array.array("i", self.geom.get("cells", []))
        types = array.array("i", self.geom.get("types", []))
        if self.meta.get("dataset") == "STRUCTURED_GRID" and not len(cells) and self.meta.get("dims"):
            cells, types = self.structured_cells()
        hdr = json.dumps({"npoints": len(pts) // 3, "ncellsInts": len(cells), "ntypes": len(types),
                          "dims": self.meta.get("dims"), "dataset": self.meta.get("dataset")}).encode()
        return struct.pack("<I", len(hdr)) + hdr + b"\0" * ((4 - (len(hdr) % 4)) % 4) + \
            pts.tobytes() + cells.tobytes() + types.tobytes()


_VTK_CACHE = {}
_VTK_LOCK = threading.Lock()


def get_vtk(path):
    st = os.stat(path)
    k = (path, st.st_mtime, st.st_size)
    with _VTK_LOCK:
        if k in _VTK_CACHE:
            return _VTK_CACHE[k]
    v = VTK(path)
    with _VTK_LOCK:
        if len(_VTK_CACHE) > 6:
            _VTK_CACHE.pop(next(iter(_VTK_CACHE)))
        _VTK_CACHE[k] = v
    return v


# --------------------------------------------------------------------------- fractures
_NUM = r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?"


def parse_fracture_file(path):
    """Return the 4 corner points of every fracture plate in a DARSim Fracture_Output file."""
    fracs = []
    with open(path, errors="replace", encoding="utf-8") as f:
        for ln in f:
            if ln.startswith("PROPERTIES"):
                pts = re.findall(r"\[(%s);(%s);(%s)\]" % (_NUM, _NUM, _NUM), ln.replace(" ", ""))
                if len(pts) >= 4:
                    t = ln.split()
                    fracs.append({"id": int(t[1]) if t[1].isdigit() else len(fracs),
                                  "corners": [[float(a), float(b), float(c)] for a, b, c in pts[:4]]})
    return fracs


# --------------------------------------------------------------------------- benchmark comparison
def compare_with_benchmark(rundir, bench):
    """Compare every VTK file of the benchmark with the run, using the tolerances of
    IntegrationTests/RunIntegrationTests.m (abs 1e-10, rel 1e-8)."""
    atol, rtol = 1e-10, 1e-8
    bdir = os.path.join(bench, "VTK")
    rdir = os.path.join(rundir, "Output", "VTK")
    res = {"compared": 0, "missing": [], "mismatch": [], "worst": 0.0, "tolerance": "abs 1e-10, rel 1e-8"}
    if not os.path.isdir(bdir):
        res["error"] = "benchmark has no VTK folder"
        return res
    for f in sorted(os.listdir(bdir)):
        if not f.endswith(".vtk"):
            continue
        rp = os.path.join(rdir, f)
        if not os.path.isfile(rp):
            res["missing"].append(f)
            continue
        try:
            b, r = VTK(os.path.join(bdir, f)), VTK(rp)
        except Exception as e:
            res["mismatch"].append({"file": f, "error": str(e)})
            continue
        res["compared"] += 1
        for name, a in b.arrays.items():
            c = r.arrays.get(name)
            if c is None or len(c) != len(a):
                res["mismatch"].append({"file": f, "array": name, "error": "missing or wrong size"})
                continue
            bad, worst = 0, 0.0
            for x, y in zip(a, c):
                dlt = abs(x - y)
                if dlt > atol + rtol * abs(x) or (x != x) != (y != y):
                    bad += 1
                    worst = max(worst, dlt / (abs(x) or 1.0))
            if bad:
                res["mismatch"].append({"file": f, "array": name, "cells": bad, "worstRel": worst})
                res["worst"] = max(res["worst"], worst)
    res["pass"] = res["compared"] > 0 and not res["missing"] and not res["mismatch"]
    res["mismatch"] = res["mismatch"][:50]
    return res


# --------------------------------------------------------------------------- runs
RUNS = {}  # id -> {"proc": Popen, ...}
RUNS_LOCK = threading.Lock()


def run_meta_path(rid):
    return runs_dir(rid, "run_meta.json")


def read_meta(rid):
    try:
        with open(run_meta_path(rid), encoding="utf-8") as f:
            return json.load(f)
    except Exception:
        return {}


def write_meta(rid, meta):
    with open(run_meta_path(rid), "w", encoding="utf-8") as f:
        json.dump(meta, f, indent=2)


def safe_name(s):
    s = re.sub(r"[^A-Za-z0-9_.-]+", "_", (s or "run").strip())
    return s.strip("._")[:60] or "run"


def mq(s):
    return s.replace("'", "''")


def matlab_prologue():
    """Put DARSim's src on the path (without .git) and, if the Parallel Computing Toolbox is
    missing, the gcp() stand-in. DARSim must be started from its src folder."""
    return ("p=strsplit(genpath(pwd),pathsep); p=p(~contains(p,[filesep '.git'])); addpath(strjoin(p,pathsep)); "
            "if isempty(ver('parallel')), addpath('%s','-end'); "
            "disp('DARSim Studio: Parallel Computing Toolbox not installed - using the serial gcp() stand-in.'); end; "
            % mq(COMPAT_DIR))


def copy_case_files(bd, rd, input_name):
    """Copy the data files of case folder bd into rd (not the deck, settings, run logs, PDFs or cached pre-processing)."""
    skip = {"run_meta.json", "matlab.log", input_name, "SimulatorSettings.txt", "fracture_process.mat", "STOP"}
    copied = []
    for f in os.listdir(bd):
        p = os.path.join(bd, f)
        if os.path.isfile(p) and f not in skip and not f.endswith((".pdf", ".original")):
            # a file Studio cropped in an earlier run: start again from the uncropped original
            shutil.copy2(p + ".original" if os.path.isfile(p + ".original") else p, os.path.join(rd, f))
            copied.append(f)
    return copied


def write_case_files(rd, input_name, body):
    """Write deck, settings and edited text files (extraFiles) into rd, and copy in the files linked from the
    permeability library or another case (linkedFiles: name -> {root, path}). Returns the linked names."""
    linked = []
    for name, ref in (body.get("linkedFiles") or {}).items():
        if ref.get("root") not in ("perms", "examples", "tests", "runs", "cases"):
            raise ValueError("cannot link a file from %r" % ref.get("root"))
        p = resolve(ref["root"], ref["path"])
        if not os.path.isfile(p):
            raise RuntimeError("linked file %s not found" % ref["path"])
        dst = os.path.join(rd, os.path.basename(name))
        if ref.get("crop"):
            cut_field(p, dst, ref["crop"]["offset"], ref["crop"]["size"])
        elif os.path.realpath(p) != os.path.realpath(dst):
            shutil.copy2(p, dst)
        linked.append(os.path.basename(name))
    with open(os.path.join(rd, input_name), "w", encoding="utf-8") as f:
        f.write(body["input"])
    with open(os.path.join(rd, "SimulatorSettings.txt"), "w", encoding="utf-8") as f:
        f.write(body["settings"])
    for name, text in (body.get("extraFiles") or {}).items():
        with open(os.path.join(rd, os.path.basename(name)), "w", encoding="utf-8") as f:
            f.write(text)
    return linked


def cut_field(src, dst, offset, size):
    """Write the box of `size` cells starting at 0-based cell `offset` of field file src (with 'nx ny nz' header) to dst."""
    with open(src, "rb") as f:
        toks = f.read().split()
    dims, n = field_header_tokens(toks)
    if not dims:
        raise ValueError("%s has no 'nx ny nz' header, so it cannot be cut" % os.path.basename(src))
    o, s = [int(v) for v in offset], [int(v) for v in size]
    if any(a < 0 or b < 1 or a + b > d for a, b, d in zip(o, s, dims)):
        raise ValueError("the cut %s from %s does not fit in the %s field" % ("x".join(map(str, s)), o, "x".join(map(str, dims))))
    vals, nx, ny = toks[3:], dims[0], dims[1]
    keep = [vals[(o[0] + i) + nx * ((o[1] + j) + ny * (o[2] + k))] for k in range(s[2]) for j in range(s[1]) for i in range(s[0])]
    with open(dst, "wb") as f:
        f.write(("%d\n%d\n%d\n" % tuple(s)).encode())
        f.write(b"\n".join(keep) + b"\n")


def create_case(body):
    """New case <workspace>/Cases/<name>: the data files of the base case, then the deck and files of the body."""
    name = safe_name(body.get("name"))
    d = cases_dir(name)
    if os.path.exists(d):
        raise RuntimeError("a case named %s already exists" % name)
    input_name = os.path.basename(body.get("inputName") or "Sim.txt")
    os.makedirs(d)
    try:
        base = body.get("base") or {}
        if base.get("root") and base.get("dir") is not None:
            copy_case_files(resolve(base["root"], base["dir"]), d, input_name)
        write_case_files(d, input_name, body)
    except Exception:
        shutil.rmtree(d, ignore_errors=True)
        raise
    return case_payload("cases", name, input_name)


def save_case(body):
    d = resolve("cases", body["dir"])
    if not os.path.isdir(d) or os.path.realpath(d) == os.path.realpath(cases_dir()):
        raise RuntimeError("only your own cases (Cases/<name>) can be saved")
    input_name = os.path.basename(body.get("inputName") or "Sim.txt")
    write_case_files(d, input_name, body)
    return case_payload("cases", body["dir"], input_name)


def export_case(body):
    """A zip of the case as edited in the browser, ready to run with DARSim(folder, deck): the data files of the base case,
    the deck, SimulatorSettings.txt, edited text files and linked library fields (cropped to the grid as a run does).
    Returns (zip name, bytes)."""
    name = safe_name(body.get("name"))
    input_name = os.path.basename(body.get("inputName") or "Sim.txt")
    td = tempfile.mkdtemp(prefix="darsim_export_")
    try:
        base = body.get("base") or {}
        if base.get("root") and base.get("dir") is not None:
            copy_case_files(resolve(base["root"], base["dir"]), td, input_name)
        write_case_files(td, input_name, body)
        if body.get("cropFields", True):
            crop_property_files(td, deck_lines(body["input"]))
        buf = io.BytesIO()
        with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
            for fn in sorted(os.listdir(td)):
                p = os.path.join(td, fn)
                if os.path.isfile(p) and not fn.endswith(".original"):
                    z.write(p, name + "/" + fn)
        return name + ".zip", buf.getvalue()
    finally:
        shutil.rmtree(td, ignore_errors=True)


def start_run(body):
    mat = matlab_path()
    if not mat:
        raise RuntimeError("No MATLAB installation found. Set its path in the MATLAB menu.")
    src = repo_dir("src")
    if not os.path.isfile(os.path.join(src, "DARSim.m")):
        raise RuntimeError("DARSim is not available yet - press 'Update from GitHub' first.")
    input_name = os.path.basename(body.get("inputName") or "Sim.txt")
    if not input_name.lower().endswith(".txt"):
        input_name += ".txt"
    rid = "%s_%s" % (safe_name(body.get("runName")), datetime.now().strftime("%Y%m%d-%H%M%S"))
    k = 1
    while os.path.exists(runs_dir(rid if k == 1 else "%s-%d" % (rid, k))):   # same title started in the same second
        k += 1
    rid = rid if k == 1 else "%s-%d" % (rid, k)
    rd = runs_dir(rid)
    os.makedirs(rd)
    base = body.get("base") or {}
    copied = []
    bench = None
    if base.get("root") and base.get("dir") is not None:
        bd = resolve(base["root"], base["dir"])
        copied += copy_case_files(bd, rd, input_name)
        if base["root"] == "tests" and os.path.isdir(os.path.join(bd, "Output_benchmark")):
            bench = os.path.join(bd, "Output_benchmark")
        elif base["root"] == "runs" and read_meta(base["dir"]).get("benchmark"):
            bench = read_meta(base["dir"]).get("benchmark")
    copied += write_case_files(rd, input_name, body)

    # Fracture pre-processing (as in IntegrationTests/RunIntegrationTests.m): Cartesian and
    # corner-point grids need DARSimFracGen to write Fracture_Output.txt before DARSim runs;
    # unstructured grids read the fracture input themselves.
    lines = deck_lines(body["input"])
    grid = kw_value(lines, "GRID_DISCRETIZATION") or "CartesianGrid"
    fractured = (kw_value(lines, "FRACTURED") or "OFF").upper() == "ON"
    frac_in = body.get("fracInput")
    if frac_in:
        frac_in = os.path.basename(frac_in)
    pre = ""
    cropped = crop_property_files(rd, lines) if body.get("cropFields", True) else []
    for c in cropped:
        pre += "disp('DARSim Studio: %s cropped from %s to %s cells (the original is kept as %s.original)'); " % (
            mq(c["file"]), "x".join(map(str, c["from"])), "x".join(map(str, c["to"])), mq(c["file"]))
    if fractured and grid in ("CartesianGrid", "CornerPointGrid") and frac_in:
        if not os.path.isfile(os.path.join(rd, frac_in)):
            raise RuntimeError("fracture input file %s not found" % frac_in)
        pre = ("disp('DARSim Studio: generating the fracture connectivity with DARSimFracGen ...'); "
               "cd('%s'); DARSimFracGen('%s','%s'); cd('%s'); "
               % (mq(fracgen_dir()), mq(rd), mq(frac_in), mq(src)))
    ncores = int(body.get("cores") or 1)
    call = "DARSim('%s','%s'%s);" % (mq(rd), mq(input_name), (", %d" % ncores) if ncores > 1 else "")
    # Studio's end_of_sim_evaluator goes ahead of DARSim's: it ends the run at TIMESTEPS or when <run>/STOP appears,
    # so DARSim writes the final state and the well rates as for a normal end.
    # DARSim.m's startup_darsim moves DARSim's folders back to the front of the path, so darsim_studio_run.m (the same
    # steps as DARSim.m) puts STOP_DIR ahead again after it.
    stopper = ""
    if all(os.path.isfile(os.path.join(STOP_DIR, f)) for f in ("end_of_sim_evaluator.m", "darsim_studio_run.m")):
        stopper = "addpath('%s'); setenv('DARSIM_STUDIO_STOP','%s'); " % (mq(STOP_DIR), mq(os.path.join(rd, "STOP")))
        call = "darsim_studio_run('%s','%s'%s);" % (mq(rd), mq(input_name), (", %d" % ncores) if ncores > 1 else "")
    cmd = matlab_prologue() + stopper + pre + call
    return launch(rid, rd, mat, cmd, src,
                  {"kind": "simulation", "gracefulStop": bool(stopper), "inputName": input_name, "title": body.get("title") or "",
                   "base": base, "copied": copied, "benchmark": bench, "fracGen": "DARSimFracGen" in pre, "cores": ncores, "cropped": cropped},
                  lambda rc, txt: rc == 0 and "Simulation successfully finished" in txt)


def launch(rid, rd, mat, cmd, cwd, extra, success):
    log = open(os.path.join(rd, "matlab.log"), "w", buffering=1, encoding="utf-8")
    log.write(">> %s -batch \"%s\"\n   (cwd: %s)\n\n" % (mat, cmd, cwd))
    log.flush()
    proc = subprocess.Popen([mat, "-batch", cmd], cwd=cwd, stdout=log, stderr=subprocess.STDOUT,
                            stdin=subprocess.DEVNULL, start_new_session=True)
    meta = {"id": rid, "status": "running", "start": datetime.now().isoformat(timespec="seconds"),
            "matlab": mat, "pid": proc.pid, "darsimCommit": repo_info().get("commit")}
    meta.update(extra)
    write_meta(rid, meta)
    with RUNS_LOCK:
        RUNS[rid] = {"proc": proc, "log": log}

    def waiter():
        rc = proc.wait()
        log.close()
        m = read_meta(rid)
        if m.get("status") in ("running", "stopping"):
            txt = ""
            try:
                txt = read_text(os.path.join(rd, "matlab.log"))
            except Exception:
                pass
            ok = success(rc, txt)
            m["status"] = ("stopped" if m["status"] == "stopping" else "finished") if ok else "failed"
            if ok and "DARSim Studio: the maximum number of time steps" in txt:
                m["endedAt"] = "TIMESTEPS"
        m["returncode"] = rc
        m["end"] = datetime.now().isoformat(timespec="seconds")
        if m["status"] == "finished" and m.get("benchmark") and os.path.isdir(m["benchmark"]):
            try:
                m["comparison"] = compare_with_benchmark(rd, m["benchmark"])
            except Exception as e:
                m["comparison"] = {"error": str(e)}
        write_meta(rid, m)
        with RUNS_LOCK:
            RUNS.pop(rid, None)
    threading.Thread(target=waiter, daemon=True).start()
    return meta


def stop_run(rid, force=False):
    """Stop a run. A simulation started with Studio's end_of_sim_evaluator is asked to end after the current
    time step (it then writes the final report step and the well rates); force, or a second Stop, kills MATLAB."""
    with RUNS_LOCK:
        r = RUNS.get(rid)
    if not r:
        return False
    m = read_meta(rid)
    if not force and m.get("gracefulStop") and m.get("status") == "running":
        with open(runs_dir(rid, "STOP"), "w") as fh:
            fh.write("stop requested by DARSim Studio\n")
        m["status"] = "stopping"
        write_meta(rid, m)
        return "graceful"
    m["status"] = "stopped"
    write_meta(rid, m)
    try:
        if os.name == "nt":   # matlab.exe starts MATLAB.exe as a child: end the whole process tree
            subprocess.run(["taskkill", "/T", "/F", "/PID", str(r["proc"].pid)], capture_output=True)
        else:
            os.killpg(os.getpgid(r["proc"].pid), signal.SIGTERM)
    except Exception:
        r["proc"].terminate()
    return True


def list_runs():
    d = runs_dir()
    if not os.path.isdir(d):
        return []
    out = []
    for rid in os.listdir(d):
        if os.path.isfile(os.path.join(d, rid, "run_meta.json")):
            m = read_meta(rid)
            if m.get("status") == "running" and rid not in RUNS:
                m["status"] = "interrupted"  # server restarted while it ran
            out.append(m)
    out.sort(key=lambda m: m.get("start", ""), reverse=True)
    return out


def run_outputs(rid):
    vd = runs_dir(rid, "Output", "VTK")
    res = {"reservoir": [], "levels": {}, "bf": [], "fractures": {}, "wells": [], "other": [], "curves": []}
    running = rid in RUNS
    if os.path.isdir(vd):
        for f in sorted(os.listdir(vd)):
            if not f.endswith(".vtk"):
                continue
            # while the run goes on, a report file changed in the last 1.5 s may still be being written: list it next time
            if running:
                try:
                    if time.time() - os.path.getmtime(os.path.join(vd, f)) < 1.5:
                        continue
                except OSError:
                    continue
            mb = re.match(r".*_(Reservoir|Fracture\d+)_BF_Level(\d+)\.vtk$", f)
            if mb:  # multiscale basis functions (PLOT_BASIS_FUNCTIONS)
                res["bf"].append({"file": f, "part": mb.group(1), "level": int(mb.group(2))})
                continue
            m = re.match(r".*_Reservoir(\d{4})\.vtk$", f)
            mf = re.match(r".*_Fracture(\d{3})_(\d{4})\.vtk$", f)
            ml = re.match(r".*_Reservoir(\d+)Level(\d{4})\.vtk$", f)
            if m:
                res["reservoir"].append({"file": f, "step": int(m.group(1))})
            elif mf:
                res["fractures"].setdefault(int(mf.group(1)), []).append({"file": f, "step": int(mf.group(2))})
            elif ml:
                res["levels"].setdefault(int(ml.group(1)), []).append({"file": f, "step": int(ml.group(2))})
            elif re.search(r"\d+(Inj|Prod)\.vtk$", f):
                res["wells"].append(f)
            else:
                res["other"].append(f)
    od = runs_dir(rid, "Output")
    if os.path.isdir(od):
        res["curves"] = sorted(f for f in os.listdir(od) if re.match(r"(Inj|Prod)_(Phase|Comp)\d+\.txt$", f))
        res["stats"] = [f for f in ("SolverStats.txt", "Timers.txt") if os.path.isfile(os.path.join(od, f))]
    res["running"] = running
    return res


# --------------------------------------------------------------------------- HTTP
class Handler(BaseHTTPRequestHandler):
    server_version = "DARSimStudio/2.0"

    def log_message(self, fmt, *args):
        if "/api/run/log" in self.path or "/api/status" in self.path:
            return
        sys.stderr.write("%s - %s\n" % (self.log_date_time_string(), fmt % args))

    def _send(self, code, body, ctype="application/json", extra=None):
        if isinstance(body, (dict, list)):
            body = json.dumps(body).encode()
        elif isinstance(body, str):
            body = body.encode()
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        for k, v in (extra or {}).items():
            self.send_header(k, v)
        self.end_headers()
        self.wfile.write(body)

    def _json_body(self):
        n = int(self.headers.get("Content-Length") or 0)
        return json.loads(self.rfile.read(n) or b"{}")

    CTYPES = {".html": "text/html; charset=utf-8", ".js": "text/javascript", ".css": "text/css",
              ".png": "image/png", ".gif": "image/gif", ".svg": "image/svg+xml", ".json": "application/json",
              ".pdf": "application/pdf", ".txt": "text/plain; charset=utf-8", ".md": "text/plain; charset=utf-8"}

    def _file(self, p):
        if not os.path.isfile(p):
            return self._send(404, {"error": "not found"})
        with open(p, "rb") as f:
            self._send(200, f.read(), self.CTYPES.get(os.path.splitext(p)[1].lower(), "application/octet-stream"))

    def _static(self, rel):
        p = os.path.realpath(os.path.join(HERE, rel))
        if not p.startswith(HERE + os.sep):
            return self._send(404, {"error": "not found"})
        return self._file(p)

    def do_GET(self):
        u = urlparse(self.path)
        q = {k: v[0] for k, v in parse_qs(u.query).items()}
        try:
            if u.path in ("/", "/index.html"):
                return self._static(HTML_FILE)
            if u.path.startswith("/vendor/") or u.path in ("/DARSimLogo2.png", "/favicon.png", "/Documentation/DARSim_Studio_Guide.pdf"):
                return self._static("DARSimLogo2.png" if u.path == "/favicon.png" else u.path.lstrip("/"))
            if u.path == "/api/status":
                mat = matlab_path()
                return self._send(200, {
                    "codeVersion": CODE_VERSION, "pid": os.getpid(),
                    "workspace": CFG["workspace"], "repoDir": repo_dir(), "repo": repo_info(),
                    "repoUrl": CFG["repo"]["url"], "update": UPDATE,
                    "matlab": {"path": mat, "setting": CFG.get("matlab"), "candidates": matlab_candidates(),
                               "toolboxes": toolbox_info(mat)},
                    "fracgen": os.path.isfile(os.path.join(fracgen_dir(), "DARSimFracGen.m")),
                    "running": list(RUNS.keys())})
            if u.path == "/api/cases":
                return self._send(200, list_all_cases())
            if u.path == "/api/case":
                return self._send(200, case_payload(q["root"], q.get("dir", ""), q.get("input")))
            if u.path == "/api/permlib":
                return self._send(200, perm_library())
            if u.path == "/api/field":
                meta, data = load_field(resolve(q["root"], q["path"]))
                return self._send(200, data, "application/octet-stream", {"X-Meta": json.dumps(meta)})
            if u.path == "/api/fractures":
                return self._send(200, parse_fracture_file(resolve(q["root"], q["path"])))
            if u.path == "/api/text":
                return self._send(200, read_text(resolve(q["root"], q["path"])), "text/plain; charset=utf-8")
            if u.path == "/api/doc":  # description PDFs / docs of the repository, shown in the browser
                return self._file(resolve("repo", q["path"]))
            if u.path == "/api/runs":
                return self._send(200, list_runs())
            if u.path == "/api/run/log":
                rid = q["id"]
                off = int(q.get("offset", 0))
                p = runs_dir(rid, "matlab.log")
                txt, size = "", 0
                if os.path.isfile(p):
                    with open(p, "rb") as f:
                        f.seek(off)
                        raw = f.read()
                    size = off + len(raw)
                    txt = raw.decode("utf-8", "replace")
                return self._send(200, {"text": txt, "offset": size, "meta": read_meta(rid), "running": rid in RUNS})
            if u.path == "/api/run/outputs":
                return self._send(200, run_outputs(q["id"]))
            if u.path == "/api/vtk/info":
                return self._send(200, get_vtk(resolve("runs", q["path"])).info())
            if u.path == "/api/vtk/array":
                return self._send(200, get_vtk(resolve("runs", q["path"])).array_f32(q["name"]), "application/octet-stream")
            if u.path == "/api/vtk/geometry":
                return self._send(200, get_vtk(resolve("runs", q["path"])).geometry_bytes(), "application/octet-stream")
            return self._send(404, {"error": "unknown endpoint"})
        except Exception as e:
            traceback.print_exc()
            return self._send(500, {"error": str(e)})

    def do_POST(self):
        u = urlparse(self.path)
        try:
            body = self._json_body()
            if u.path == "/api/update":
                if UPDATE["running"]:
                    return self._send(200, {"started": False, "message": "already running"})
                threading.Thread(target=update_repo, daemon=True).start()
                return self._send(200, {"started": True})
            if u.path == "/api/run":
                return self._send(200, start_run(body))
            if u.path == "/api/run/stop":
                return self._send(200, {"stopped": stop_run(body["id"], bool(body.get("force")))})
            if u.path == "/api/run/compare":  # (re)compare a finished run with its benchmark
                rid = body["id"]
                m = read_meta(rid)
                if not m.get("benchmark"):
                    raise RuntimeError("this run has no benchmark (only integration tests have one)")
                m["comparison"] = compare_with_benchmark(runs_dir(rid), m["benchmark"])
                write_meta(rid, m)
                return self._send(200, m["comparison"])
            if u.path == "/api/run/delete":
                rid = body["id"]
                if rid in RUNS:
                    raise RuntimeError("stop the run before deleting it")
                shutil.rmtree(resolve("runs", rid))
                return self._send(200, {"deleted": rid})
            if u.path == "/api/case/create":
                return self._send(200, create_case(body))
            if u.path == "/api/case/save":
                return self._send(200, save_case(body))
            if u.path == "/api/case/export":   # zip of the case as edited, for use outside Studio
                zname, data = export_case(body)
                return self._send(200, data, "application/zip", {"Content-Disposition": 'attachment; filename="%s"' % zname})
            if u.path == "/api/case/delete":
                d = resolve("cases", body["dir"])
                if os.path.realpath(d) == os.path.realpath(cases_dir()):
                    raise RuntimeError("no case given")
                shutil.rmtree(d)
                return self._send(200, {"deleted": body["dir"]})
            if u.path == "/api/shutdown":   # used by a newer start of DARSim Studio (take_over_port)
                if RUNS:
                    raise RuntimeError("a simulation is running")
                self._send(200, {"stopping": True})
                threading.Thread(target=SERVER["srv"].shutdown, daemon=True).start()
                return
            if u.path == "/api/matlab":
                CFG["matlab"] = body.get("path") or "auto"
                save_config({**load_config(), "matlab": CFG["matlab"]})
                return self._send(200, {"path": matlab_path()})
            if u.path == "/api/open":
                p = resolve(body["root"], body.get("path", ""))
                opener = "open" if sys.platform == "darwin" else ("explorer" if os.name == "nt" else "xdg-open")
                subprocess.Popen([opener, p])
                return self._send(200, {"ok": True})
            return self._send(404, {"error": "unknown endpoint"})
        except Exception as e:
            traceback.print_exc()
            return self._send(500, {"error": str(e)})


SERVER = {"srv": None}


def _listening_pid(port):
    """PID of the process listening on 127.0.0.1:port (None if it cannot be found)."""
    try:
        if os.name == "nt":
            out = subprocess.run(["netstat", "-ano", "-p", "TCP"], capture_output=True, text=True, timeout=10).stdout
            for line in out.splitlines():
                f = line.split()
                if len(f) >= 5 and f[1].endswith(":%d" % port) and f[3].upper() == "LISTENING":
                    return int(f[4])
        else:
            out = subprocess.run(["lsof", "-tiTCP:%d" % port, "-sTCP:LISTEN"], capture_output=True, text=True, timeout=10).stdout.split()
            return int(out[0]) if out else None
    except Exception:
        return None


def take_over_port(port):
    """The port is busy. If an older DARSim Studio holds it and runs no simulation, stop it so this (newer) code can
    start. Returns True when the port should now be free, False when the running server should be kept."""
    base = "http://127.0.0.1:%d" % port
    try:
        st = json.loads(http_get(base + "/api/status", timeout=5).read())
    except Exception:
        print("Port %d is used by another program. Start with --port 8777 (or another free port)." % port)
        return False
    if "repoDir" not in st:
        print("Port %d is used by another program. Start with --port 8777 (or another free port)." % port)
        return False
    if st.get("codeVersion") == CODE_VERSION:
        print("DARSim Studio is already running at %s/" % base)
        return False
    if st.get("running"):
        print("An older DARSim Studio is running at %s/ with a simulation in progress (%s)." % (base, ", ".join(st["running"])))
        print("Start DARSim Studio again when the simulation has finished, to switch to the new version.")
        return False
    print("An older DARSim Studio is running at %s/ - replacing it with this version ..." % base)
    try:   # servers that know /api/shutdown stop themselves
        req = urllib.request.Request(base + "/api/shutdown", data=b"{}", headers={"Content-Type": "application/json"})
        urllib.request.urlopen(req, timeout=5).read()
    except Exception:
        pid = st.get("pid") or _listening_pid(port)
        if not pid:
            print("Could not stop it: close its window (or press Ctrl+C in it) and start again.")
            return False
        try:
            if os.name == "nt":
                subprocess.run(["taskkill", "/PID", str(pid), "/F"], capture_output=True, timeout=10)
            else:
                os.kill(pid, signal.SIGTERM)
        except Exception as e:
            print("Could not stop process %s (%s): close its window and start again." % (pid, e))
            return False
    return True


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--port", type=int, default=CFG.get("port", 8766))
    ap.add_argument("--no-browser", action="store_true")
    ap.add_argument("--no-update", action="store_true", help="do not pull from GitHub on start-up")
    a = ap.parse_args()
    os.makedirs(runs_dir(), exist_ok=True)
    if (CFG.get("auto_update_on_start", True) and not a.no_update) or not repo_installed():
        threading.Thread(target=update_repo, daemon=True).start()
    url = "http://127.0.0.1:%d/" % a.port
    srv = None
    try:
        srv = ThreadingHTTPServer(("127.0.0.1", a.port), Handler)
    except OSError:
        if take_over_port(a.port):
            for _ in range(50):          # wait up to 10 s for the old server to let go of the port
                time.sleep(0.2)
                try:
                    srv = ThreadingHTTPServer(("127.0.0.1", a.port), Handler)
                    break
                except OSError:
                    pass
        if srv is None:
            if not a.no_browser:
                webbrowser.open(url)
            return
    SERVER["srv"] = srv
    print("DARSim Studio running at %s" % url)
    print("Workspace: %s" % CFG["workspace"])
    print("DARSim:    %s" % CFG["repo"]["url"])
    print("MATLAB:    %s" % (matlab_path() or "NOT FOUND"))
    print("Press Ctrl+C to stop.")
    if not a.no_browser:
        threading.Timer(0.8, lambda: webbrowser.open(url)).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        print("\nShutting down.")


if __name__ == "__main__":
    main()
