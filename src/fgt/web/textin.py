"""Extract plain text from an uploaded report file, on this machine only.

Supported: .txt (UTF-8, falls back to Windows-1252), .pdf with a text layer (pypdf),
.docx (read directly from the Office Open XML package, no extra dependency).
Scanned PDFs have no text layer; OCR is not done here.
"""
from __future__ import annotations

import io
import re
import zipfile
from xml.etree import ElementTree as ET

MAX_BYTES = 10 * 1024 * 1024
MAX_PDF_PAGES = 60
W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"


class ExtractError(ValueError):
    pass


def _tidy(text: str) -> str:
    text = text.replace("\r\n", "\n").replace("\r", "\n").replace(" ", " ")
    text = re.sub(r"[ \t]+\n", "\n", text)
    text = re.sub(r"\n{3,}", "\n\n", text)
    return text.strip()


def _txt(data: bytes) -> str:
    for enc in ("utf-8-sig", "cp1252"):
        try:
            return data.decode(enc)
        except UnicodeDecodeError:
            continue
    return data.decode("utf-8", errors="replace")


def _pdf(data: bytes) -> str:
    try:
        from pypdf import PdfReader
    except ImportError as e:  # pragma: no cover
        raise ExtractError("PDF support needs the 'pypdf' package (pip install -e \".[web]\")") from e
    try:
        reader = PdfReader(io.BytesIO(data))
        if reader.is_encrypted:
            try:
                reader.decrypt("")
            except Exception as e:
                raise ExtractError("This PDF is password protected.") from e
        pages = reader.pages[:MAX_PDF_PAGES]
        text = "\n\n".join((p.extract_text() or "") for p in pages)
    except ExtractError:
        raise
    except Exception as e:
        raise ExtractError("Could not read this PDF.") from e
    if not text.strip():
        raise ExtractError("No text found in this PDF. It may be a scanned image; OCR is not supported. "
                           "Paste the report text instead.")
    return text


def _docx(data: bytes) -> str:
    try:
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            info = z.getinfo("word/document.xml")
            if info.file_size > 50 * 1024 * 1024:
                raise ExtractError("This Word file is too large.")
            root = ET.fromstring(z.read(info))
    except ExtractError:
        raise
    except (KeyError, zipfile.BadZipFile, ET.ParseError) as e:
        raise ExtractError("Could not read this Word file. Save it as .docx, .pdf or .txt.") from e
    paras = []
    for p in root.iter(f"{W}p"):
        parts = []
        for el in p.iter():
            if el.tag == f"{W}t" and el.text:
                parts.append(el.text)
            elif el.tag == f"{W}tab":
                parts.append("\t")
            elif el.tag in (f"{W}br", f"{W}cr"):
                parts.append("\n")
        paras.append("".join(parts))
    return "\n".join(paras)


def extract_text(filename: str, data: bytes) -> str:
    if len(data) > MAX_BYTES:
        raise ExtractError("File is larger than 10 MB.")
    if not data:
        raise ExtractError("The file is empty.")
    name = (filename or "").lower()
    if name.endswith(".pdf") or data[:5] == b"%PDF-":
        text = _pdf(data)
    elif name.endswith(".docx") or (data[:2] == b"PK" and not name.endswith(".txt")):
        text = _docx(data)
    elif name.endswith((".txt", ".text", ".md", ".rtf")) or not name:
        text = _txt(data)
        if name.endswith(".rtf"):
            raise ExtractError("RTF is not supported. Save the report as .docx, .pdf or .txt.")
    elif name.endswith(".doc"):
        raise ExtractError("Old Word .doc files are not supported. Save the report as .docx or .pdf.")
    else:
        raise ExtractError("Unsupported file type. Use .pdf, .docx or .txt.")
    text = _tidy(text)
    if not text:
        raise ExtractError("No text found in this file.")
    return text
