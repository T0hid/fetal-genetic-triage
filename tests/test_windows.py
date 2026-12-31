"""The web app must start and queue an analysis on Windows, which has no fcntl, no os.getuid and no pysam.

Windows is imitated here: those three are taken away and msvcrt is replaced by a stand-in that refuses a second lock
the way the real one does. It is not a test on Windows itself.
"""
import subprocess
import sys

IMITATE = '''
import asyncio, errno, os, subprocess, sys, types  # the standard library looks for the real modules first
import fcntl as real
sys.modules["fcntl"] = None
sys.modules["pysam"] = None
del os.getuid
fake = types.ModuleType("msvcrt")
fake.LK_NBLCK, fake.LK_UNLCK = 2, 0
def locking(fd, mode, nbytes):
    try:
        real.flock(fd, real.LOCK_UN if mode == fake.LK_UNLCK else real.LOCK_EX | real.LOCK_NB)
    except BlockingIOError:
        raise OSError(errno.EACCES, "Permission denied")
fake.locking = locking
sys.modules["msvcrt"] = fake
'''


def _run(code: str, *flags: str) -> str:
    done = subprocess.run([sys.executable, *flags, "-c", IMITATE + code], capture_output=True, text=True, check=False)
    assert done.returncode == 0, done.stderr[-2000:]
    return done.stdout


def test_the_web_app_starts_without_the_linux_modules():
    out = _run('''
from fastapi.testclient import TestClient
import fgt.web.app as web
with TestClient(web.app) as client:
    r = client.post("/api/triage", json={"report": "Scan at 20 weeks. Ventricular septal defect."})
    print(r.status_code, r.json()["test_pathway"]["answer"]["word"])
''')
    assert out.split()[0] == "200"


def test_the_job_queue_works_with_the_windows_lock(tmp_path):
    out = _run(f'''
import threading, time
from fgt.case.manifest import CaseInputError
from fgt.web.vcf_jobs import JobStore
store = JobStore({str(tmp_path)!r})
first, second = store.create(), store.create()
go, order = threading.Event(), []
def slow(folder):
    order.append("first in"); go.wait(10); order.append("first out")
store.start(first, slow)
while store.read(first)["state"] != "running": time.sleep(0.02)
try:
    store.start(first, slow); print("started twice")
except CaseInputError: print("refused")
store.start(second, lambda folder: order.append("second"))
time.sleep(0.5)
print(store.read(second)["state"])
go.set()
for job in (first, second):
    while store.read(job)["state"] != "done": time.sleep(0.02)
print(",".join(order))
store.delete(first)
print(store.folder(first))
''')
    assert out.split("\n")[:4] == ["refused", "queued", "first in,first out,second", "None"]


def test_no_file_is_read_or_written_in_the_local_encoding():
    """Windows does not use UTF-8 by default, so a name such as Bruck with an umlaut would break."""
    _run('''
from fgt.pipeline import Triage
Triage().run("Scan at 20 weeks. Omphalocele and short femur.")
''', "-X", "warn_default_encoding", "-W", "error::EncodingWarning:fgt")
