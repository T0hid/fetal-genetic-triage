"""Short-lived storage for VCF analyses started from the web page.

Each analysis has a private folder named by a random id, and that id is the only way to reach it.
Uploaded files are deleted as soon as the run ends, and the result is deleted after a fixed time.
State is kept on disk, so every server process sees the same analyses.
"""
from __future__ import annotations

import json
import logging
import os
import re
import secrets
import shutil
import tempfile
import threading
import time
from collections.abc import Callable
from contextlib import suppress
from pathlib import Path
from typing import Any

from ..case.manifest import CaseInputError
from .locks import lock, unlock

log = logging.getLogger(__name__)

KEEP_SECONDS = 2 * 60 * 60
MAX_OPEN = 20
ACTIVE = ("queued", "running")
RETRIES = 40   # Windows refuses to replace or open a file for the moment that another thread has it open


def _patiently(action: Callable[[], Any]) -> Any:
    for _ in range(RETRIES):
        with suppress(PermissionError):
            return action()
        time.sleep(0.05)
    return action()


class JobStore:
    def __init__(self, root: str = ""):
        user = os.getuid() if hasattr(os, "getuid") else None  # Windows has none, and its temp folder is per user
        self.root = Path(root) if root else Path(tempfile.gettempdir()) / f"fgt-vcf-{'jobs' if user is None else user}"
        self.root.mkdir(parents=True, exist_ok=True, mode=0o700)
        if user is not None and self.root.stat().st_uid != user:
            raise RuntimeError("The VCF work folder belongs to another user")
        self.root.chmod(0o700)
        self.purge()

    def create(self) -> str:
        self.purge()
        if sum(1 for p in self.root.iterdir() if p.is_dir()) >= MAX_OPEN:
            raise CaseInputError("Too many analyses are open on this server. Try again later")
        job_id = secrets.token_urlsafe(24)
        (self.root / job_id).mkdir(mode=0o700)
        (self.root / job_id / "files").mkdir(mode=0o700)
        self._write(job_id, {"state": "open"})
        self._purge_later()
        return job_id

    def folder(self, job_id: str) -> Path | None:
        if not re.fullmatch(r"[A-Za-z0-9_-]{32}", job_id):
            return None
        path = self.root / job_id
        return path if (path / "state.json").is_file() else None

    def read(self, job_id: str) -> dict[str, Any]:
        status = self._status(job_id)
        if status["state"] in ACTIVE and not self._is_held(job_id):
            status = self._status(job_id)
            if status["state"] in ACTIVE:
                return {"state": "failed", "error": "The server restarted during the analysis. Please start again."}
        return status

    def start(self, job_id: str, work: Callable[[Path], None]) -> None:
        """Run `work` on the job folder in the background. One analysis runs at a time on the server."""
        held = open(self.root / job_id / "job.lock", "a")
        try:
            lock(held)
        except BlockingIOError as exc:
            held.close()
            raise CaseInputError("This analysis has already started") from exc
        if self._state(job_id) != "open":
            unlock(held)
            held.close()
            raise CaseInputError("This analysis has already started")
        self._write(job_id, {"state": "queued"})
        threading.Thread(target=self._run, args=(job_id, work, held), daemon=True).start()

    def delete(self, job_id: str) -> None:
        if self._is_held(job_id):
            raise CaseInputError("The analysis is running and cannot be deleted yet")
        shutil.rmtree(self.root / job_id, ignore_errors=True)

    def purge(self) -> None:
        for path in self.root.iterdir():
            with suppress(FileNotFoundError):
                if path.is_dir() and time.time() - path.stat().st_mtime > KEEP_SECONDS and not self._is_held(path.name):
                    shutil.rmtree(path, ignore_errors=True)

    def _run(self, job_id: str, work: Callable[[Path], None], held) -> None:
        folder = self.root / job_id
        with held:
            try:
                with open(self.root / "run.lock", "a") as turn:
                    lock(turn, wait=True)
                    try:
                        self._write(job_id, {"state": "running"})
                        work(folder)
                    finally:
                        unlock(turn)
                outcome = {"state": "done"}
            except CaseInputError as exc:
                outcome = {"state": "failed", "error": str(exc)}
            except Exception as exc:
                log.error("VCF analysis stopped: %s", type(exc).__name__)
                outcome = {"state": "failed", "error": "The analysis stopped because of a server error."}
            shutil.rmtree(folder / "files", ignore_errors=True)
            self._write(job_id, outcome)
            unlock(held)
        self._purge_later()

    def _purge_later(self) -> None:
        timer = threading.Timer(KEEP_SECONDS + 60, self.purge)
        timer.daemon = True
        timer.start()

    def _status(self, job_id: str) -> dict[str, Any]:
        path = self.root / job_id / "state.json"
        return json.loads(_patiently(lambda: path.read_text(encoding="utf-8")))

    def _state(self, job_id: str) -> str:
        return self._status(job_id)["state"]

    def _write(self, job_id: str, status: dict[str, Any]) -> None:
        target = self.root / job_id / "state.json"
        part = target.with_suffix(".part")
        part.write_text(json.dumps(status), encoding="utf-8")
        _patiently(lambda: part.replace(target))

    def _is_held(self, job_id: str) -> bool:
        try:
            with open(self.root / job_id / "job.lock", "r+") as fh:
                lock(fh)
                unlock(fh)
                return False
        except FileNotFoundError:
            return False
        except BlockingIOError:
            return True
