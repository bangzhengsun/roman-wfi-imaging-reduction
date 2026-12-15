"""Public Roman WFI detector products, with resumable HTTP transfers."""
from pathlib import Path
from config import BASE as DEST, save, read, WORKERS
from concurrent.futures import ThreadPoolExecutor
import datetime, hashlib, json, os, re, threading, time
import requests


def inventory(names):
    path = DEST / "manifest.json"
    if path.exists():
        files = read(path)["files"]
    else:
        files = []
        for i in range(0, len(names), 300):
            response = requests.post(
                "https://mast.stsci.edu/search/roman_wfi/api/v0.1/post_list_products",
                json={"dataset_ids": names[i : i + 300]},
                timeout=180,
            )
            response.raise_for_status()
            files.extend(
                p for p in response.json()["products"] if p["file_suffix"] == "_uncal"
            )
    by_id = {p["dataset"]: p for p in files}
    if len(files) != len(names) or set(by_id) != set(names):
        raise ValueError("Expected one uncal per input ID")
    for name, p in by_id.items():
        assert (
            p["filename"] == name + "_uncal.asdf"
            and p["filters"] == name.split("_")[-1].upper()
        )
        assert p["access"] == "PUBLIC" and p["size"] > 0
        assert p["jdaviz_uri"] == "mast:ROMAN/product/" + p["filename"]
    if not path.exists():
        save(path, dict(files=files, total_bytes=sum(p["size"] for p in files)))
    return files


def fetch(files):
    (DEST / "uncal").mkdir(exist_ok=True)
    (DEST / "receipts").mkdir(exist_ok=True)
    with ThreadPoolExecutor(WORKERS) as pool:
        for i, result in enumerate(pool.map(download, files), 1):
            print(i, len(files), result, flush=True)


thread_local = threading.local()


def session():
    if not hasattr(thread_local, "session"):
        thread_local.session = requests.Session()
    return thread_local.session


def download(p):
    name = p["filename"]
    assert Path(name).name == name and name.endswith("_uncal.asdf")
    total = int(p["size"])
    dest = DEST / "uncal" / name
    partial = dest.with_suffix(dest.suffix + ".part")
    receipt = DEST / "receipts" / (name + ".json")
    if dest.exists():
        assert dest.stat().st_size == total, f"Existing file size mismatch: {dest}"
        if receipt.exists():
            rec = json.loads(receipt.read_text())
            with dest.open("rb") as stream:
                if hashlib.file_digest(stream, "sha256").hexdigest() != rec["sha256"]:
                    raise ValueError(f"Checksum mismatch: {name}")
            return {"filename": name, "status": "verified", "bytes": total}
    else:
        for attempt in range(6):
            try:
                offset = partial.stat().st_size if partial.exists() else 0
                if offset > total:
                    raise RuntimeError(f"Partial file too large: {partial}")
                if offset == total:
                    break
                headers = {"Range": f"bytes={offset}-"} if offset else {}
                with session().get(
                    "https://mast.stsci.edu/api/v0.1/Download/file",
                    params={"uri": p["jdaviz_uri"]},
                    headers=headers,
                    stream=True,
                    timeout=(30, 120),
                ) as r:
                    r.raise_for_status()
                    if r.status_code == 206:
                        match = re.fullmatch(
                            r"bytes (\d+)-(\d+)/(\d+)",
                            r.headers.get("Content-Range", ""),
                        )
                        assert (
                            match and int(match[1]) == offset and int(match[3]) == total
                        ), "Unexpected Content-Range"
                    else:
                        assert r.status_code == 200
                        offset = 0
                    if r.headers.get("Content-Length"):
                        assert (
                            int(r.headers["Content-Length"]) == total - offset
                        ), "Server/manifest length mismatch"
                    with partial.open("ab" if offset else "wb") as f:
                        for chunk in r.iter_content(chunk_size=4 * 1024 * 1024):
                            f.write(chunk)
                        f.flush()
                        os.fsync(f.fileno())
                assert partial.stat().st_size == total, "Incomplete download"
                break
            except Exception:
                if attempt == 5:
                    raise
                time.sleep(min(60, 5 * 2**attempt))
        with partial.open("rb") as f:
            assert f.read(5) == b"#ASDF", "Not an ASDF payload"
        partial.rename(dest)
    digest = hashlib.sha256()
    with dest.open("rb") as f:
        assert f.read(5) == b"#ASDF"
        f.seek(0)
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    record = {
        "filename": name,
        "size": total,
        "mtime_ns": dest.stat().st_mtime_ns,
        "sha256": digest.hexdigest(),
        "uri": p["jdaviz_uri"],
        "utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    }
    tmp = receipt.with_suffix(".tmp")
    tmp.write_text(json.dumps(record, indent=2))
    tmp.replace(receipt)
    return {"filename": name, "status": "downloaded", "bytes": total}
