"""An exclusive lock on an open file, on Linux, macOS and Windows.

Python has a different module for this on Windows (msvcrt) than elsewhere (fcntl). Both locks belong to one open
file, so two threads that open the same file compete for it as two processes would.
"""
from __future__ import annotations

import errno
import time
from typing import IO

try:
    import fcntl
except ImportError:  # Windows
    fcntl = None  # type: ignore[assignment]
    import msvcrt

POLL_SECONDS = 0.2


def lock(fh: IO, wait: bool = False) -> None:
    """Take the lock. With wait=False, raise BlockingIOError when another open file holds it."""
    if fcntl is not None:
        fcntl.flock(fh, fcntl.LOCK_EX if wait else fcntl.LOCK_EX | fcntl.LOCK_NB)
        return
    while True:
        try:
            fh.seek(0)
            msvcrt.locking(fh.fileno(), msvcrt.LK_NBLCK, 1)
            return
        except OSError as exc:
            if exc.errno not in (errno.EACCES, errno.EAGAIN, errno.EDEADLK):
                raise
            if not wait:
                raise BlockingIOError(exc.errno, "The file is locked") from exc
            time.sleep(POLL_SECONDS)


def unlock(fh: IO) -> None:
    """Closing the file would release it too, but Windows may take a moment over that."""
    if fcntl is not None:
        fcntl.flock(fh, fcntl.LOCK_UN)
        return
    fh.seek(0)
    msvcrt.locking(fh.fileno(), msvcrt.LK_UNLCK, 1)
