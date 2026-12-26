"""Settings from environment variables. Nothing is read from files and no key is stored.

FGT_SOURCES          disease annotation sources, default "ORPHA" (OMIM-free standalone).
                     Enabling OMIM requires BOTH FGT_SOURCES=ORPHA,OMIM AND FGT_ALLOW_OMIM=1.
FGT_ALLOW_OMIM       must be "1" to authorize loading OMIM-keyed HPO rows (requires appropriate licence).
FGT_JURISDICTION     pathway module: "neutral" (default), "au_msac1793", "uk_nhs_r21", "us_smfm_acmg".
FGT_LLM_URL          OpenAI-compatible base URL, e.g. http://localhost:11434/v1. Unset = rules only.
FGT_LLM_MODELS       comma-separated model names. Two models = validated hybrid (both must agree).
FGT_LLM_API_KEY      API key, only if the endpoint needs one. Read by LLMClient, never logged or returned.
FGT_ALLOW_REMOTE_LLM must be "1" to use an LLM URL that is not on this machine or a private network,
                     because report text would then leave the machine.
FGT_REMOTE_DAILY_LIMIT  most reports a day sent to a remote LLM by each server process, default 100.
FGT_MAX_REPORT_CHARS default 20000.
FGT_PHENOTYPE_SHIFT  "off" shows the published group yield alone, without the phenotype score.
FGT_VCF_UPLOAD       "1" turns on VCF analysis in the web app. It also needs the FGT_VEP_* and reference settings.
FGT_VCF_ACCESS_CODE  code a visitor must enter before uploading. Empty lets anyone who can open the page upload.
FGT_VCF_MAX_MB       largest VCF upload in MB, default 95.
FGT_VCF_WORK_DIR     private folder for uploads and results while they exist, default a folder in the system temp folder.
FGT_DATA             data folder (HPO and Orphanet files), default <repo>/data.
"""
from __future__ import annotations

import ipaddress
import os
from dataclasses import dataclass, field
from urllib.parse import urlparse


def _is_local_host(host: str) -> bool:
    if not host:
        return False
    if host in ("localhost", "host.docker.internal", "ollama") or host.endswith(".local") or host.endswith(".internal"):
        return True
    try:
        ip = ipaddress.ip_address(host)
    except ValueError:
        return "." not in host  # single-label names resolve inside a private network (e.g. a compose service)
    return ip.is_loopback or ip.is_private or ip.is_link_local


@dataclass(frozen=True)
class Settings:
    sources: tuple[str, ...] = ("ORPHA",)
    allow_omim: bool = False
    jurisdiction: str = "neutral"
    llm_url: str = ""
    llm_models: tuple[str, ...] = field(default_factory=tuple)
    allow_remote_llm: bool = False
    max_report_chars: int = 20000
    phenotype_shift: bool = True
    remote_daily_limit: int = 100
    prewarm_multimodal: bool = True
    vcf_upload: bool = False
    vcf_access_code: str = field(default="", repr=False)
    vcf_max_mb: int = 95
    vcf_work_dir: str = ""

    @property
    def llm_host(self) -> str:
        return (urlparse(self.llm_url).hostname or "") if self.llm_url else ""

    @property
    def llm_enabled(self) -> bool:
        return bool(self.llm_url and self.llm_models)

    @property
    def llm_remote(self) -> bool:
        return self.llm_enabled and not _is_local_host(self.llm_host)

    @property
    def extractor_label(self) -> str:
        if not self.llm_enabled:
            return "Rules only"
        if len(self.llm_models) > 1:
            return f"Rules + {len(self.llm_models)} LLMs (agreement vote)"
        return "Rules + 1 LLM"

    def check(self) -> None:
        norm_sources = tuple(s.strip().upper() for s in self.sources if s.strip())
        if "OMIM" in norm_sources and not self.allow_omim:
            raise RuntimeError(
                "OMIM source requested in FGT_SOURCES without explicit authorization. "
                "The default mode is OMIM-free ('ORPHA'). Set FGT_ALLOW_OMIM=1 only if you hold "
                "authorized OMIM rights for your deployment."
            )
        if self.llm_remote and not self.allow_remote_llm:
            raise RuntimeError(
                f"FGT_LLM_URL points to {self.llm_host}, which is not on this machine or a private network. "
                "Report text would leave the machine. Set FGT_ALLOW_REMOTE_LLM=1 to allow it: the web page then sends a report "
                "only when the user ticks AI reading for it.")

    @classmethod
    def from_env(cls) -> "Settings":
        env = os.environ.get
        raw_sources = tuple(s.strip().upper() for s in env("FGT_SOURCES", "ORPHA").split(",") if s.strip())
        return cls(
            sources=raw_sources or ("ORPHA",),
            allow_omim=env("FGT_ALLOW_OMIM", "").strip() == "1",
            jurisdiction=env("FGT_JURISDICTION", "neutral").strip().lower() or "neutral",
            llm_url=env("FGT_LLM_URL", "").strip(),
            llm_models=tuple(m.strip() for m in env("FGT_LLM_MODELS", "").split(",") if m.strip()),
            allow_remote_llm=env("FGT_ALLOW_REMOTE_LLM", "") == "1",
            max_report_chars=int(env("FGT_MAX_REPORT_CHARS", "20000")),
            remote_daily_limit=int(env("FGT_REMOTE_DAILY_LIMIT", "100")),
            phenotype_shift=env("FGT_PHENOTYPE_SHIFT", "on").strip().lower() != "off",
            prewarm_multimodal=env("FGT_PREWARM_MULTIMODAL", "1").strip() != "0",
            vcf_upload=env("FGT_VCF_UPLOAD", "").strip() == "1",
            vcf_access_code=env("FGT_VCF_ACCESS_CODE", "").strip(),
            vcf_max_mb=int(env("FGT_VCF_MAX_MB", "95")),
            vcf_work_dir=env("FGT_VCF_WORK_DIR", "").strip(),
        )
