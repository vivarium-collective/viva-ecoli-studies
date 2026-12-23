#!/usr/bin/env python
"""Centralized run-provenance recorder for viva-ecoli-studies.

A study run is only reproducible if the facts needed to re-create it are captured
and version-controlled. This module is the single chokepoint every run path should
go through to record those facts into the study's git-tracked ledger
(``workspace/studies/<slug>/runs/history.jsonl``):

- **studies-repo commit** + whether tracked files were dirty (and if untracked
  files were present) — the exact study definition that produced the run;
- **engine-repo commit** (viva_ecoli_core build) — the exact model code;
- **GitHub user** — who ran it;
- **run config** (``params``) — condition, seed, generations, arm, cache_dir, …;
- **environment fingerprint** (``env_id``) — python + key package versions, so an
  environment change is detectable;
- **cache fingerprint** — identifies the ParCa/sim_data cache the run read, so a
  cache swap is detectable;
- timing, status, step count, error, and the output store path.

Provenance is captured ONCE per batch (``capture_provenance``) — before any run
writes to the tracked ledger — so every run in a batch shares a clean-at-start
commit identity. ``require_clean`` turns that into an enforced guarantee for
runs that must pin a real commit.

Stdlib-only and side-effect-free on import, so it is safe to unit-test and to
import from any runner. The engine is never imported here.
"""
from __future__ import annotations

import functools
import hashlib
import importlib
import json
import platform
import subprocess
import sys
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path

# Packages whose versions define "the environment" for an ecoli-core run. Missing
# ones are simply skipped — the fingerprint records what is installed.
KEY_PACKAGES = (
    "viva_ecoli_core", "process_bigraph", "bigraph_schema",
    "numpy", "scipy", "duckdb", "polars", "pyarrow",
)


class DirtyTreeError(RuntimeError):
    """Raised by ``require_clean`` when the studies tree has uncommitted changes."""


def now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _git(repo: Path, *args: str) -> subprocess.CompletedProcess:
    return subprocess.run(["git", "-C", str(repo), *args],
                          capture_output=True, text=True, timeout=5)


def git_identity(repo: Path) -> tuple[str | None, bool, bool]:
    """``(short_sha, tracked_dirty, untracked_present)`` for ``repo``.

    ``tracked_dirty`` is the provenance-meaningful flag — uncommitted changes to
    *tracked* files mean the recorded commit does not fully describe the code that
    ran. Untracked files (scratch scripts, outputs) are reported separately and do
    not, by themselves, spoil the commit's description of the run.
    """
    try:
        sha = _git(repo, "rev-parse", "--short", "HEAD")
        if sha.returncode != 0:
            return None, False, False
        tracked_dirty = _git(repo, "diff", "--quiet", "HEAD").returncode != 0
        untracked = bool(_git(repo, "ls-files", "--others", "--exclude-standard").stdout.strip())
        return sha.stdout.strip() or None, tracked_dirty, untracked
    except (OSError, subprocess.SubprocessError):
        return None, False, False


@functools.lru_cache(maxsize=1)
def _gh_login() -> str | None:
    try:
        r = subprocess.run(["gh", "api", "user", "--jq", ".login"],
                           capture_output=True, text=True, timeout=10)
        return (r.stdout.strip() or None) if r.returncode == 0 else None
    except (OSError, subprocess.SubprocessError):
        return None


def _engine_from_direct_url(raw: str) -> dict | None:
    """Parse a pip ``direct_url.json``. For a package installed from git this is the
    authoritative commit — preferred over any ``.git`` found by walking up from the
    install location (which, for a venv nested inside another repo, is that OTHER
    repo). Returns ``{git_sha, git_sha_full, repo, source}`` for a git install, or
    ``None`` (not git-installed — caller may walk an editable path or the module)."""
    try:
        d = json.loads(raw)
    except (ValueError, TypeError):
        return None
    commit = (d.get("vcs_info") or {}).get("commit_id")
    if commit:
        url = str(d.get("url", "")).rstrip("/")
        repo = url.rsplit("/", 1)[-1][:-4] if url.endswith(".git") else url.rsplit("/", 1)[-1]
        return {"git_sha": commit[:7], "git_sha_full": commit, "repo": repo or None,
                "source": "git-install"}
    return None


def _editable_path_from_direct_url(raw: str) -> str | None:
    try:
        d = json.loads(raw)
    except (ValueError, TypeError):
        return None
    if (d.get("dir_info") or {}).get("editable") and str(d.get("url", "")).startswith("file://"):
        return str(d["url"])[len("file://"):]
    return None


@functools.lru_cache(maxsize=4)
def engine_identity(engine_pkg: str) -> dict:
    """Engine package + the exact commit that produced the run. Priority:
    (1) a git install's recorded commit (direct_url.json vcs_info) — authoritative;
    (2) an editable install's source checkout, walked for its own .git;
    (3) a .git found by walking up from the module, but only if the package actually
        lives at that repo's root (guards against a venv nested in another repo)."""
    info: dict = {"package": engine_pkg}
    try:
        import importlib.metadata as im
        try:
            info["version"] = im.version(engine_pkg.replace("_", "-"))
        except Exception:  # noqa: BLE001
            pass
        raw = None
        try:
            raw = im.distribution(engine_pkg.replace("_", "-")).read_text("direct_url.json")
        except Exception:  # noqa: BLE001
            raw = None

        if raw:
            git_install = _engine_from_direct_url(raw)
            if git_install:
                info.update(git_install)
                return info
            edit_path = _editable_path_from_direct_url(raw)
            if edit_path and (Path(edit_path) / ".git").exists():
                sha, dirty, _ = git_identity(Path(edit_path))
                info.update({"git_sha": sha, "git_dirty": dirty,
                             "repo": Path(edit_path).name, "source": "editable"})
                return info

        # Fallback: walk up from the module, but only accept a repo the package
        # actually lives in at top level (not an unrelated enclosing repo).
        mod = importlib.import_module(engine_pkg)
        pkg_dir = Path(mod.__file__).resolve().parent  # .../site-packages/<pkg> or src/<pkg>
        for cand in [pkg_dir.parent, *pkg_dir.parents]:
            if (cand / ".git").exists():
                lives_here = (cand / engine_pkg).is_dir() or (cand / "src" / engine_pkg).is_dir()
                if lives_here:
                    sha, dirty, _ = git_identity(cand)
                    info.update({"git_sha": sha, "git_dirty": dirty,
                                 "repo": cand.name, "source": "source-tree"})
                break
    except Exception:  # noqa: BLE001
        pass
    return info


def env_fingerprint() -> dict:
    """Deterministic environment fingerprint: python version + key package versions,
    hashed into a short ``env_id``. A changed interpreter or dependency changes the
    id, so a run recorded against a different environment is detectable."""
    import importlib.metadata as im
    pkgs: dict[str, str] = {}
    for name in KEY_PACKAGES:
        try:
            pkgs[name] = im.version(name.replace("_", "-"))
        except Exception:  # noqa: BLE001 — not installed; skip
            continue
    py = platform.python_version()
    basis = json.dumps({"python": py, "packages": pkgs}, sort_keys=True)
    env_id = hashlib.sha256(basis.encode()).hexdigest()[:12]
    return {"env_id": env_id, "python": py, "platform": platform.platform(),
            "packages": pkgs}


def cache_fingerprint(cache_dir: str | Path) -> dict | None:
    """Identify the sim_data/ParCa cache a run read, from the sorted (relpath, size)
    of its files. Deterministic and cheap (no full-file hashing of large pickles);
    a swapped or regenerated cache changes the fingerprint. ``None`` if absent."""
    p = Path(cache_dir)
    if not p.exists():
        return None
    items = [(str(f.relative_to(p)), f.stat().st_size)
             for f in sorted(p.rglob("*")) if f.is_file()]
    fp = hashlib.sha256(json.dumps(items, sort_keys=True).encode()).hexdigest()[:16]
    return {"fingerprint": fp, "n_files": len(items), "root": str(p)}


@dataclass
class Provenance:
    """Batch-level provenance captured once, before any run writes the ledger."""
    studies_sha: str | None
    studies_dirty: bool
    studies_untracked: bool
    github_user: str | None
    engine: dict
    env: dict
    captured_at: str = field(default_factory=now_iso)


def capture_provenance(repo_root: Path, engine_pkg: str = "viva_ecoli_core") -> Provenance:
    sha, dirty, untracked = git_identity(repo_root)
    return Provenance(studies_sha=sha, studies_dirty=dirty, studies_untracked=untracked,
                      github_user=_gh_login(), engine=engine_identity(engine_pkg),
                      env=env_fingerprint())


def require_clean(prov: Provenance) -> None:
    """Raise ``DirtyTreeError`` if tracked studies files are dirty. Untracked files
    are allowed (reported in each record) — only uncommitted tracked changes break
    the commit's description of what ran."""
    if prov.studies_dirty:
        raise DirtyTreeError(
            "studies tree has uncommitted changes to tracked files; commit or stash "
            "them so the recorded commit (%s) fully describes this run." % prov.studies_sha)


def build_record(prov: Provenance, *, study: str, run_id: str, composite: str,
                 params: dict, cache_fp: dict | None, started_at: str,
                 completed_at: str, wall_seconds: float, status: str,
                 steps: int | None, error: str | None, store: str) -> dict:
    """Assemble one fully-provenanced run record."""
    return {
        "run_id": run_id, "study": study, "composite": composite, "params": params,
        "started_at": started_at, "completed_at": completed_at,
        "wall_seconds": round(wall_seconds, 1), "status": status,
        "steps": steps, "error": error,
        "git_sha": prov.studies_sha, "git_dirty": prov.studies_dirty,
        "git_untracked": prov.studies_untracked, "github_user": prov.github_user,
        "engine": prov.engine, "env": prov.env, "cache": cache_fp,
        "provenance_captured_at": prov.captured_at, "store": store,
    }


def append_run_history(study_dir: Path, record: dict) -> None:
    """Append ``record`` to ``study_dir/runs/history.jsonl``, idempotent per
    ``run_id``; best-effort (never raises, never blocks a run)."""
    try:
        hist = Path(study_dir) / "runs" / "history.jsonl"
        run_id = record.get("run_id")
        hist.parent.mkdir(parents=True, exist_ok=True)
        if run_id and hist.exists():
            for line in hist.read_text(encoding="utf-8").splitlines():
                try:
                    if json.loads(line).get("run_id") == run_id:
                        return
                except ValueError:
                    continue
        with hist.open("a", encoding="utf-8") as f:
            f.write(json.dumps(record, default=str) + "\n")
    except OSError:
        pass
