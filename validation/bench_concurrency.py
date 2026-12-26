"""Requirement 19: Measure cold-start time, warm latency (p50/p95), concurrent throughput, and memory per worker.

Uses synthetic fixtures ONLY (no patient data). Outputs `audit/concurrency_benchmark.json`.
"""
from __future__ import annotations

import concurrent.futures
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from fastapi.testclient import TestClient  # noqa: E402
from fgt.web.app import app  # noqa: E402


def _rss_mb() -> float | None:
    try:
        import ctypes
        from ctypes import wintypes

        class PROCESS_MEMORY_COUNTERS(ctypes.Structure):
            _fields_ = [
                ("cb", wintypes.DWORD),
                ("PageFaultCount", wintypes.DWORD),
                ("PeakWorkingSetSize", ctypes.c_size_t),
                ("WorkingSetSize", ctypes.c_size_t),
                ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                ("PagefileUsage", ctypes.c_size_t),
                ("PeakPagefileUsage", ctypes.c_size_t),
            ]

        pmc = PROCESS_MEMORY_COUNTERS()
        pmc.cb = ctypes.sizeof(pmc)
        k32 = ctypes.windll.kernel32
        k32.GetCurrentProcess.restype = wintypes.HANDLE
        psapi = ctypes.windll.psapi
        psapi.GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.POINTER(PROCESS_MEMORY_COUNTERS), wintypes.DWORD]
        psapi.GetProcessMemoryInfo.restype = wintypes.BOOL
        h = k32.GetCurrentProcess()
        if psapi.GetProcessMemoryInfo(h, ctypes.byref(pmc), pmc.cb):
            return round(pmc.WorkingSetSize / (1024 * 1024), 1)
    except Exception:
        pass
    return None


def main() -> int:
    os.environ["FGT_SOURCES"] = "ORPHA"
    os.environ["FGT_PREWARM_MULTIMODAL"] = "1"
    rss_before = _rss_mb()
    t0 = time.perf_counter()

    with TestClient(app) as client:
        cold_start_s = round(time.perf_counter() - t0, 3)
        rss_after_prewarm = _rss_mb()
        rz = client.get("/readyz")
        assert rz.status_code == 200 and rz.json()["ready"] is True

        # Warm sequential latencies (20 requests to /api/v1/pp4 and /api/v1/fetal-rank-v2)
        pp4_ms, rank_ms = [], []
        payload_pp4 = {
            "gene": "FGFR3",
            "present": ["HP:0000256", "HP:0002983", "HP:0000926"],
            "ga_weeks": 20.0,
            "acmg_codes": "PM2_Supporting, PP3_Moderate",
            "inheritance": "AD",
        }
        payload_rank = {
            "present": ["HP:0000256", "HP:0002983", "HP:0000926"],
            "candidate_genes": ["FGFR3", "COL2A1", "L1CAM", "PKHD1", "KMT2D"],
            "ga_weeks": 20.0,
            "use_fetal_prior": True,
        }
        for _ in range(15):
            s = time.perf_counter()
            r = client.post("/api/v1/pp4", json=payload_pp4)
            assert r.status_code == 200
            pp4_ms.append((time.perf_counter() - s) * 1000.0)

            s = time.perf_counter()
            r2 = client.post("/api/v1/fetal-rank-v2", json=payload_rank)
            assert r2.status_code == 200
            rank_ms.append((time.perf_counter() - s) * 1000.0)

        # Concurrent mixed-mode stress test (4 threads x 24 mixed calls)
        def worker(idx: int):
            use_p = (idx % 2 == 0)
            s = time.perf_counter()
            r = client.post("/api/v1/fetal-rank", json={
                "present": ["HP:0000256", "HP:0002983", "HP:0000926"],
                "candidate_genes": ["FGFR3", "COL2A1", "L1CAM"],
                "use_fetal_prior": use_p,
                "ga_weeks": 20.0,
            })
            assert r.status_code == 200
            prior = r.json()["candidates"][0]["log10_prior_fetal"]
            assert (prior == 0.0) if (not use_p) else (prior > 0.0)
            return (time.perf_counter() - s) * 1000.0

        tc0 = time.perf_counter()
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
            conc_ms = list(ex.map(worker, range(24)))
        conc_wall_s = time.perf_counter() - tc0

    report = {
        "cold_start_prewarm_seconds": cold_start_s,
        "rss_before_mb": rss_before,
        "rss_after_prewarm_mb": rss_after_prewarm,
        "warm_pp4_latency_ms": {
            "p50": round(float(np.percentile(pp4_ms, 50)), 2),
            "p95": round(float(np.percentile(pp4_ms, 95)), 2),
            "max": round(float(np.max(pp4_ms)), 2),
        },
        "warm_rank_v2_latency_ms": {
            "p50": round(float(np.percentile(rank_ms, 50)), 2),
            "p95": round(float(np.percentile(rank_ms, 95)), 2),
            "max": round(float(np.max(rank_ms)), 2),
        },
        "concurrent_mixed_24req_4threads": {
            "parity_verified": True,
            "wall_seconds": round(conc_wall_s, 3),
            "throughput_req_per_sec": round(24.0 / max(conc_wall_s, 1e-6), 2),
            "p50_ms": round(float(np.percentile(conc_ms, 50)), 2),
            "p95_ms": round(float(np.percentile(conc_ms, 95)), 2),
        },
        "remote_quota_scope": "per_worker_process (in-memory daily counter; multi-worker deployments multiply limit by worker count unless fronted by a shared store)",
    }
    dest = ROOT / "audit" / "concurrency_benchmark.json"
    dest.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
