#!/usr/bin/env python3
"""Download eggnog-mapper databases.

v3.0: refactored to fetch a `manifest.json` from the server first and
verify each artifact's sha256 against it before unpacking. Use
`--no-verify` to fall back to legacy unverified behaviour against
mirrors that don't carry a manifest (warns loudly).

The recursive HMMER-mode download path (-H / --hmmer) still uses
wget for its directory recursion; the per-clade hmm bundles are not
in the manifest scheme.

novel_fams (-F) was removed in v3.0 (the search mode is gone).
"""

import argparse
import gzip
import hashlib
import json
import os
import subprocess
import sys
import tarfile
import tempfile
import time
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

from eggnogmapper.common import (
    DATA_PATH,
    existing_dir,
    get_data_path,
    get_data_release,
    get_eggnog_mmseqs_dbpath,
    get_eggnogdb_file,
    get_ncbitaxadb_file,
    get_pfam_dbpath,
    pexists,
    set_data_path,
)
from eggnogmapper.backends import DEFAULT_BACKEND, resolve_backend
from eggnogmapper.search.search_modes import (
    SEARCH_MODE_DIAMOND,
    get_eggnog_dmnd_db,
)
from eggnogmapper.utils import ask, colorify
from eggnogmapper.version import __VERSION__

if sys.version_info < (3, 9):
    sys.exit("Python < 3.9 is not supported")


# ---------------------------------------------------------------------------
# Manifest + checksum download primitives
# ---------------------------------------------------------------------------

USER_AGENT = f"eggnog-mapper/{__VERSION__} (download_eggnog_data.py)"
CHUNK = 1024 * 1024  # 1 MB stream chunks


# The data server answers 429 while all its download slots are in use.
BUSY_STATUS = (429, 503)
BUSY_WAIT_FIRST = 30  # seconds before the first retry; doubles each time
BUSY_WAIT_LONGEST = 300
BUSY_WAIT_TOTAL = 6 * 3600


class DownloadError(Exception):
    pass


def _open_when_free(req):
    """Open a request, waiting for a free slot while the server is busy.

    Args:
        req: The ``Request`` to open.

    Returns:
        The open HTTP response.

    Raises:
        HTTPError: On any other HTTP error, or when the server is still busy
            after ``BUSY_WAIT_TOTAL`` seconds.
    """
    wait = BUSY_WAIT_FIRST
    waited = 0
    while True:
        try:
            return urlopen(req)
        except HTTPError as exc:
            if exc.code not in BUSY_STATUS or waited >= BUSY_WAIT_TOTAL:
                raise
            exc.close()
        print(colorify(f"  the server is busy; trying again in {wait} s "
                       "(Ctrl-C to stop)", "yellow"), flush=True)
        time.sleep(wait)
        waited += wait
        wait = min(wait * 2, BUSY_WAIT_LONGEST)


def _http_get(url, dest_path=None):
    """GET a URL. Returns bytes if dest_path is None, else streams to disk
    and returns the sha256 hex digest of the downloaded bytes."""
    req = Request(url, headers={"User-Agent": USER_AGENT})
    try:
        with _open_when_free(req) as r:
            if dest_path is None:
                return r.read()
            h = hashlib.sha256()
            with open(dest_path, "wb") as f:
                while True:
                    buf = r.read(CHUNK)
                    if not buf:
                        break
                    h.update(buf)
                    f.write(buf)
            return h.hexdigest()
    except HTTPError as e:
        raise DownloadError(f"{url} -> HTTP {e.code} {e.reason}") from e
    except URLError as e:
        raise DownloadError(f"{url} -> {e.reason}") from e


def fetch_manifest(base_url):
    """GET base_url/manifest.json. Returns parsed dict or None on 404."""
    try:
        raw = _http_get(f"{base_url.rstrip('/')}/manifest.json")
        return json.loads(raw)
    except DownloadError as e:
        if "HTTP 404" in str(e):
            return None
        raise


def _parse_version(v: str):
    """Tolerant version parser that accepts PEP-440 pre-release tags.

    Uses ``packaging.version.Version`` when available (it is an indirect
    dep via pip/setuptools).  Falls back to a legacy tuple-split that
    strips any ``-{alpha,beta,rc}N`` suffix before parsing, so callers
    comparing versions across release and pre-release strings work
    correctly even without the ``packaging`` package.

    Args:
        v: Version string — e.g. ``"3.0.1"``, ``"3.0.0-beta7"``,
           ``"4.0"``, ``"nonsense"`` (will raise ``ValueError``).

    Returns:
        A ``packaging.version.Version`` object when ``packaging`` is
        available, otherwise a ``tuple[int, ...]`` of the core
        (pre-release-stripped) numeric segments.

    Raises:
        ValueError: When the version string is unparseable in fallback
            mode (e.g. non-numeric segment after stripping).
        InvalidVersion: When ``packaging`` is available and the string
            is not a valid PEP-440 version.
    """
    try:
        from packaging.version import Version

        return Version(v)
    except ImportError:
        # packaging is pulled in transitively via pip/setuptools; if the
        # installer somehow lacks it, fall back to the legacy tuple parser
        # with pre-release stripping.
        core = v.split("-", 1)[0]
        return tuple(int(x) for x in core.split("."))


def check_compat(manifest):
    """Refuse to install if mapper is older than manifest's minimum."""
    mn = manifest.get("min_mapper_version")
    if not mn:
        return
    try:
        cur = _parse_version(__VERSION__)
        need = _parse_version(mn)
    except Exception as exc:
        print(
            colorify(
                f"WARNING: could not parse version for compatibility check "
                f"(cur={__VERSION__!r}, need={mn!r}): {exc}; skipping.",
                "yellow",
            )
        )
        return
    if cur < need:
        sys.exit(
            f"This DB (manifest min_mapper_version={mn}) is too new for "
            f"eggnog-mapper {__VERSION__}. Upgrade emapper first."
        )


def download_artifact(base_url, name, dest_dir, manifest, verify=True):
    """Stream-download one artifact, verifying sha256 against manifest.

    Returns the absolute path of the downloaded file.
    """
    url = f"{base_url.rstrip('/')}/{name}"
    dest = Path(dest_dir) / name
    print(colorify(f"  downloading {url}", "cyan"))
    got_sha = _http_get(url, dest_path=dest)

    if verify and manifest is not None:
        meta = (manifest.get("artifacts") or {}).get(name)
        if meta is None:
            raise DownloadError(f"manifest has no entry for {name!r}")
        want_sha = meta["sha256"]
        if got_sha != want_sha:
            dest.unlink(missing_ok=True)
            raise DownloadError(
                f"{name}: sha256 mismatch — expected {want_sha}, got {got_sha}; "
                "refusing to install. Re-run to retry."
            )
        size = meta.get("size")
        if size and dest.stat().st_size != size:
            raise DownloadError(
                f"{name}: size mismatch — expected {size}, got {dest.stat().st_size}"
            )
        print(colorify(f"  verified sha256 {got_sha[:12]}…", "green"))
    elif not verify:
        print(colorify(f"  WARNING: --no-verify set, sha256 not checked", "yellow"))

    return dest


def untar_gz(path, dest_dir):
    """Extract a .tar.gz into dest_dir; remove the archive."""
    with tarfile.open(path, "r:gz") as tf:
        tf.extractall(dest_dir)
    path.unlink()
    print(colorify(f"  extracted contents of {path.name} to {dest_dir}", "green"))


# ---------------------------------------------------------------------------
# Manifest-aware downloads (small, individually-named artifacts)
# ---------------------------------------------------------------------------

# The data server (data.cgmlab.org/eggnog-mapper/emapper-<MAJOR.MINOR>/data/) serves
# every artifact UNCOMPRESSED, so downloads stream straight into the data dir —
# no gunzip/untar step. Multi-file databases (mmseqs, pfam) remain tarballs.

def download_annotations(base_url, data_path, manifest, verify, force):
    download_artifact(base_url, "eggnog.db", data_path, manifest, verify)
    # The prebuilt taxid cache is shipped next to the DB; grab it so first-run
    # doesn't have to rebuild it (~1 min scan). Optional: skip if absent.
    try:
        download_artifact(base_url, "eggnog.db.taxids.bin", data_path, manifest, verify)
    except DownloadError as exc:
        print(colorify(f"  (optional) eggnog.db.taxids.bin not available ({exc}); "
                       "it will be rebuilt on first run.", "yellow"))
    # The prebuilt lazy-cascade field-presence mask is shipped next to the DB
    # under a fixed name (no fingerprint), so it is recognised after download;
    # grabbing it avoids the one-time ~full-prots scan on first annotation.
    try:
        download_artifact(base_url, "eggnog.db.fieldpresence.bin", data_path, manifest, verify)
    except DownloadError as exc:
        print(colorify(f"  (optional) eggnog.db.fieldpresence.bin not available ({exc}); "
                       "it will be rebuilt on first run.", "yellow"))


# Fallback source when the data server does not ship the OBO. GO namespaces
# (MF/BP/CC) are stable across releases, so the current OBO Foundry release is a
# safe namespace map.
GO_OBO_FALLBACK_URL = "http://purl.obolibrary.org/obo/go/go-basic.obo"


def download_go_obo(base_url, data_path, manifest, verify, force):
    """Fetch the GO namespace OBO (uncompressed) used for the MF/BP/CC GO
    cascade. Without it, annotation silently falls back to legacy combined-GO.
    Falls back to the current OBO Foundry release if the server lacks it.
    Written to ``<data_path>/go-basic.obo`` where the annotator looks first.
    """
    dest = os.path.join(data_path, "go-basic.obo")
    try:
        download_artifact(base_url, "go-basic.obo", data_path, manifest, verify)
        return
    except DownloadError as exc:
        print(colorify(
            f"  go-basic.obo not on the data server ({exc}); "
            f"falling back to {GO_OBO_FALLBACK_URL}", "yellow"))
    _http_get(GO_OBO_FALLBACK_URL, dest_path=dest)
    print(colorify(f"  downloaded {dest}", "green"))


def download_taxa(base_url, data_path, manifest, verify, force):
    # Served as two plain files (no tarball).
    download_artifact(base_url, "eggnog.taxa.db", data_path, manifest, verify)
    download_artifact(base_url, "eggnog.taxa.db.traverse.pkl", data_path, manifest, verify)


def download_diamond_db(base_url, data_path, manifest, verify, force):
    download_artifact(base_url, "eggnog_proteins.dmnd", data_path, manifest, verify)


def download_mmseqs_db(base_url, data_path, manifest, verify, force):
    p = download_artifact(base_url, "mmseqs.tar.gz", data_path, manifest, verify)
    untar_gz(p, data_path)


def download_pfam_db(base_url, data_path, manifest, verify, force):
    p = download_artifact(base_url, "pfam.tar.gz", data_path, manifest, verify)
    untar_gz(p, data_path)


def _is_cache_up_to_date(
    local_path: Path,
    url: str,
    chunk_timeout: int = 30,
) -> bool:
    """Check whether the local file is byte-identical in size to the remote.

    Uses HTTP HEAD and ``Content-Length`` as a cheap identity signal.
    Falls back to a ``GET Range: bytes=0-0`` if the server rejects HEAD
    or omits ``Content-Length`` (e.g. CDNs that use chunked encoding).

    Args:
        local_path: Path to the local file.  Must exist; call site checks.
        url: Remote URL for the same artefact.
        chunk_timeout: Socket timeout in seconds for the probe request.

    Returns:
        ``True`` if the local file exists AND its size equals the remote
        ``Content-Length``.  ``False`` on any network error or if the
        server cannot supply a reliable content length — callers must
        then proceed with the download.
    """
    if not local_path.exists():
        return False
    local_size: int = local_path.stat().st_size

    # --- attempt 1: HEAD + Content-Length ---
    try:
        req = Request(url, method="HEAD", headers={"User-Agent": USER_AGENT})
        with urlopen(req, timeout=chunk_timeout) as r:
            cl: str | None = r.headers.get("Content-Length")
            if cl is not None:
                try:
                    return int(cl) == local_size
                except ValueError:
                    pass  # malformed header → fall through to Range
    except (HTTPError, URLError):
        pass  # 404, 405, timeout, … → fall through to Range probe

    # --- attempt 2: GET Range: bytes=0-0 → Content-Range: bytes 0-0/<total> ---
    try:
        req = Request(
            url,
            headers={"User-Agent": USER_AGENT, "Range": "bytes=0-0"},
        )
        with urlopen(req, timeout=chunk_timeout) as r:
            cr: str | None = r.headers.get("Content-Range")
            if cr:
                try:
                    # Format: bytes 0-0/<total>
                    total = int(cr.split("/")[-1])
                    return total == local_size
                except (ValueError, IndexError):
                    pass
    except (HTTPError, URLError):
        pass

    # Cannot determine remote size reliably → caller must re-download.
    return False


def _download_atomic(url: str, dest: Path, chunk: int = 1 << 20) -> None:
    """Stream ``url`` to ``dest`` atomically.

    Writes to a sibling ``.part`` file and renames on success.  On any
    exception — including ``KeyboardInterrupt``, ``URLError`` mid-stream,
    ``HTTPError``, or disk-full — the ``.part`` file is removed before the
    exception propagates.

    **Truncation detection**: when the server advertises a ``Content-Length``
    response header, the final ``.part`` size is compared against it after
    the read loop completes.  A mismatch (server closed the connection early
    without Python's http.client raising ``IncompleteRead``) raises
    ``DownloadError`` before ``os.replace`` is called, so the broken file is
    never promoted to the destination.  When ``Content-Length`` is absent
    (chunked transfer or server omits the header) the check is skipped and a
    warning is printed — the length check is best-effort in that case.

    No signal-handler installation.  Python's default
    ``SIGINT → KeyboardInterrupt`` behaviour plus the ``finally`` block is
    sufficient and avoids races with threads or asyncio.

    Args:
        url: Remote URL to stream.
        dest: Final destination path.
        chunk: Read/write chunk size in bytes.

    Raises:
        DownloadError: On HTTP errors (wrapping ``HTTPError``), network
            errors (wrapping ``URLError``), or when the server declares a
            ``Content-Length`` and the downloaded byte count does not match.
            Any other exception (e.g. ``IOError`` for disk-full) propagates
            as-is.
    """
    tmp: Path = dest.with_name(dest.name + ".part")
    req = Request(url, headers={"User-Agent": USER_AGENT})
    success = False
    try:
        with _open_when_free(req) as r:
            # Capture Content-Length before the read loop so we can verify
            # the downloaded size afterwards.
            cl_header: str | None = r.headers.get("Content-Length")
            expected_size: int | None = None
            if cl_header is not None:
                try:
                    expected_size = int(cl_header)
                except ValueError:
                    print(
                        colorify(
                            f"WARNING: malformed Content-Length header {cl_header!r} "
                            f"for {url}; truncation check disabled.",
                            "yellow",
                        )
                    )
            else:
                print(
                    colorify(
                        f"WARNING: server did not send Content-Length for {url}; "
                        "truncation detection disabled (best-effort only).",
                        "yellow",
                    )
                )
            with open(tmp, "wb") as f:
                while True:
                    buf: bytes = r.read(chunk)
                    if not buf:
                        break
                    f.write(buf)

        # Verify size BEFORE promoting the .part to the final destination.
        # If the server closed the connection early, Python's http.client
        # may have silently returned b"" without raising IncompleteRead.
        if expected_size is not None:
            actual_size: int = tmp.stat().st_size
            if actual_size != expected_size:
                raise DownloadError(
                    f"truncated download: expected {expected_size} bytes, "
                    f"got {actual_size} for {url}"
                )

        os.replace(tmp, dest)
        success = True
    except HTTPError as exc:
        raise DownloadError(f"{url} -> HTTP {exc.code} {exc.reason}") from exc
    except URLError as exc:
        raise DownloadError(f"{url} -> {exc.reason}") from exc
    finally:
        if not success:
            try:
                tmp.unlink(missing_ok=True)
            except Exception:
                pass


def download_annotcache(base_url, data_path, manifest, verify, force):
    """Download eggnog.db.annotcache (optional sidecar).

    Performs an inexpensive up-to-date check via HTTP HEAD + Content-Length
    before downloading; skips the download when the local file already matches
    the remote size (unless ``force=True``).

    The artefact is optional: a 404 on both the plain and ``.gz`` URL logs a
    yellow warning to stderr and returns cleanly (exit 0).  Any non-404
    network error is re-raised so the caller exits non-zero.

    The ``.annotcache`` may be served gzip-compressed as
    ``eggnog.db.annotcache.gz`` on some mirrors.  The uncompressed name is
    tried first; if that 404s the ``.gz`` variant is downloaded and
    decompressed atomically (temp file + ``os.replace``) into the final
    destination.

    DB identity is determined by an inexpensive self-fingerprint of
    ``eggnog.db`` computed at runtime (EMCACHE_IDv2); no ``eggnog.db.sha256``
    sidecar file is required.  The ``manifest`` and ``verify`` parameters are
    accepted for signature consistency but are not used for the annotcache
    download — the internal fingerprint provides runtime identity verification.

    Args:
        base_url: Base URL for the data server.
        data_path: Directory to write files into.
        manifest: Parsed manifest dict or ``None`` (not used for annotcache).
        verify: Whether to verify sha256 checksums (not used for annotcache).
        force: When ``True``, skip the up-to-date check and always download.
    """
    cache_dest = Path(data_path) / "eggnog.db.annotcache"
    plain_url = f"{base_url.rstrip('/')}/eggnog.db.annotcache"
    gz_url = f"{base_url.rstrip('/')}/eggnog.db.annotcache.gz"

    # Up-to-date check: skip the download if the local file already matches
    # the remote Content-Length (unless --force was given).
    if not force and _is_cache_up_to_date(cache_dest, plain_url):
        print(colorify("  already up-to-date: eggnog.db.annotcache", "yellow"))
        return

    # Attempt 1: download the plain (uncompressed) artefact atomically.
    try:
        print(colorify(f"  downloading {plain_url}", "cyan"))
        _download_atomic(plain_url, cache_dest)
        print(colorify("  eggnog.db.annotcache downloaded.", "green"))
        return
    except DownloadError as exc_plain:
        if "HTTP 404" not in str(exc_plain):
            # Non-404 (timeout, 500, SSL, truncation): .part already removed
            # by _download_atomic; re-raise so the caller exits non-zero.
            raise

    # Only the .gz can be on the server, and its size says nothing about the
    # local file. Local files are written atomically, so one that exists is complete.
    if not force and cache_dest.exists():
        print(colorify("  already present: eggnog.db.annotcache (use -f to download it again)", "yellow"))
        return

    # Attempt 2: 404 on the plain name → try the .gz fallback.
    gz_dest = Path(data_path) / "eggnog.db.annotcache.gz"
    try:
        print(colorify(f"  downloading {gz_url}", "cyan"))
        _download_atomic(gz_url, gz_dest)
    except DownloadError as exc_gz:
        if "HTTP 404" not in str(exc_gz):
            raise
        # Both URLs returned 404 — the artefact is not available on this
        # release mirror.  Log a warning and return cleanly (exit 0).
        print(
            colorify(
                "  WARNING: (optional) eggnog.db.annotcache not available "
                "(tried uncompressed and .gz); "
                "emapper will use the engine path (no speed-up).",
                "yellow",
            ),
            file=sys.stderr,
        )
        return

    # Decompress the .gz into the final destination atomically.
    tmp_fd, tmp_path = tempfile.mkstemp(dir=str(data_path), suffix=".annotcache.tmp")
    try:
        with gzip.open(str(gz_dest), "rb") as gz_f, os.fdopen(tmp_fd, "wb") as out_f:
            while True:
                buf = gz_f.read(1 << 20)
                if not buf:
                    break
                out_f.write(buf)
        os.replace(tmp_path, str(cache_dest))
        print(colorify("  decompressed eggnog.db.annotcache.gz → eggnog.db.annotcache", "green"))
    except Exception:
        try:
            os.unlink(tmp_path)
        except OSError:
            pass
        raise
    finally:
        # Remove the .gz regardless of decompression outcome — a re-run
        # with -f will re-fetch it from scratch.
        try:
            gz_dest.unlink()
        except OSError:
            pass


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

class CustomFormatter(argparse.ArgumentDefaultsHelpFormatter,
                      argparse.RawDescriptionHelpFormatter):
    pass


def main():
    parser = argparse.ArgumentParser(formatter_class=CustomFormatter,
                                     description=__doc__)

    parser.add_argument("-D", action="store_true", dest="skip_diamond",
                        help="Do not install the diamond database")
    parser.add_argument("-P", action="store_true", dest="pfam",
                        help="Install the Pfam database (de novo / realign)")
    parser.add_argument("-M", action="store_true", dest="mmseqs",
                        help="Install the MMseqs2 database (-m mmseqs)")

    parser.add_argument("-y", action="store_true", dest="allyes",
                        help='Assume "yes" to all questions')
    parser.add_argument("-f", action="store_true", dest="force",
                        help="Force download even if files exist")
    parser.add_argument("-s", action="store_true", dest="simulate",
                        help="Simulate; nothing downloaded")
    parser.add_argument("-q", action="store_true", dest="quiet",
                        help="Quiet mode")

    parser.add_argument("--data_dir", metavar="", type=existing_dir,
                        help="Directory to use for DATA_PATH.")

    # Data release pins the server subdirectory: emapper-<MAJOR.MINOR>/data/.
    # It is keyed by MAJOR.MINOR (not the full version): every patch release in a
    # series (e.g. all 3.0.x) reuses the same DBs; a MINOR bump (3.0 -> 3.1) means
    # the databases changed and must be re-downloaded.
    parser.add_argument("--release", type=str, default=get_data_release(),
                        help=("eggNOG-mapper data release (MAJOR.MINOR, e.g. '3.0') to "
                              "download. Pins the server subdirectory "
                              "data.cgmlab.org/eggnog-mapper/emapper-<MAJOR.MINOR>/data/. "
                              "Defaults to this emapper's MAJOR.MINOR; all 3.0.x builds "
                              "share the 3.0 data."))
    parser.add_argument("--no-verify", action="store_true", dest="no_verify",
                        help=("Skip checksum verification when the server ships a "
                              "manifest.json. Currently a no-op when no manifest is present."))

    parser.add_argument("--skip-annotcache", action="store_true",
                        dest="skip_annotcache",
                        help=("Skip downloading the precomputed annotation cache "
                              "(<data_dir>/eggnog.db.annotcache). "
                              "emapper falls back to full engine computation when the "
                              "cache file is absent."))

    args = parser.parse_args()

    set_data_path(resolve_backend(DEFAULT_BACKEND))
    if "EGGNOG_DATA_DIR" in os.environ:
        set_data_path(os.environ["EGGNOG_DATA_DIR"])
    if args.data_dir:
        set_data_path(args.data_dir)
    data_path = get_data_path()

    base_url = f"https://data.cgmlab.org/eggnog-mapper/emapper-{args.release}/data"
    print(colorify(f"Release: {args.release}  base URL: {base_url}", "lblue"))

    # Optional integrity check: verify checksums only if the server ships a
    # manifest.json. The data server currently serves plain files without one,
    # so downloads proceed unverified (with a warning) rather than aborting.
    manifest = None
    verify = not args.no_verify
    if verify:
        try:
            manifest = fetch_manifest(base_url)
        except DownloadError as e:
            print(colorify(f"WARNING: could not fetch manifest.json ({e}); "
                           "downloads will NOT be checksum-verified.", "yellow"))
        if manifest is not None:
            check_compat(manifest)
            print(colorify(
                f"manifest OK: schema={manifest.get('schema_version')} "
                f"build_date={manifest.get('build_date')} "
                f"min_mapper={manifest.get('min_mapper_version')}",
                "green"))
        else:
            print(colorify("No manifest.json on the server; downloads will NOT be "
                           "checksum-verified.", "yellow"))
    else:
        print(colorify("WARNING: --no-verify; downloads will NOT be checksum-verified",
                       "yellow"))

    if args.simulate:
        print(colorify("simulate mode: would download artifacts under", "cyan"),
              data_path)
        return

    # ---- Annotation DB ----
    if args.force or not pexists(get_eggnogdb_file()):
        if args.allyes or ask("Download main annotation database?") == "y":
            print(colorify(f"Downloading eggnog.db at {data_path}…", "green"))
            download_annotations(base_url, data_path, manifest, verify, args.force)
        else:
            print("Skipping")
    elif not args.quiet:
        print(colorify("Skipping eggnog.db (already present). Use -f to force.", "lblue"))

    # ---- Annotation cache (optional; on-by-default; skip with --skip-annotcache) ----
    # NOTE: unlike the other artefacts, the annotcache gate does NOT short-circuit on
    # pexists().  download_annotcache() runs its own up-to-date check (HEAD +
    # Content-Length) so an already-current local file is skipped with one RTT
    # instead of a full re-download.  Passing -f forces a re-download even when the
    # file appears current.
    if not args.skip_annotcache:
        if args.allyes or ask("Download annotation cache?") == "y":
            print(colorify(f"Checking eggnog.db.annotcache at {data_path}…", "green"))
            download_annotcache(base_url, data_path, manifest, verify, args.force)
        else:
            print(colorify("Skipping annotation cache — emapper will use the engine "
                           "path (no speed-up).", "yellow"))

    # ---- GO namespace OBO (needed for the MF/BP/CC GO cascade) ----
    obo_dest = os.path.join(data_path, "go-basic.obo")
    if args.force or not pexists(obo_dest):
        if args.allyes or ask("Download GO namespace OBO (go-basic.obo, ~35 MB)?") == "y":
            print(colorify(f"Downloading go-basic.obo at {data_path}…", "green"))
            download_go_obo(base_url, data_path, manifest, verify, args.force)
        else:
            print(colorify("Skipping go-basic.obo — GO output will use the legacy "
                           "combined cascade (no MF/BP/CC split).", "yellow"))
    elif not args.quiet:
        print(colorify("Skipping go-basic.obo (already present). Use -f to force.", "lblue"))

    # ---- NCBI taxa ----
    if args.force or not pexists(get_ncbitaxadb_file()):
        if args.allyes or ask("Download taxa database?") == "y":
            print(colorify(f"Downloading eggnog.taxa.db at {data_path}…", "green"))
            download_taxa(base_url, data_path, manifest, verify, args.force)
        else:
            print("Skipping")
    elif not args.quiet:
        print(colorify("Skipping eggnog.taxa.db (already present). Use -f to force.",
                       "lblue"))

    # ---- Diamond DB ----
    if not args.skip_diamond and (args.force or not pexists(
            get_eggnog_dmnd_db(None, SEARCH_MODE_DIAMOND, data_path))):
        if args.allyes or ask("Download diamond database (~22 GB)?") == "y":
            print(colorify(f"Downloading eggnog_proteins.dmnd at {data_path}…", "green"))
            download_diamond_db(base_url, data_path, manifest, verify, args.force)
        else:
            print("Skipping")
    elif not args.quiet:
        print(colorify("Skipping diamond DB (already present or -D). Use -f to force.",
                       "lblue"))

    # ---- PFAM (optional; may not be published for a given release) ----
    if args.pfam and (args.force or not pexists(get_pfam_dbpath())):
        if args.allyes or ask("Download Pfam database?") == "y":
            print(colorify(f"Downloading Pfam at {data_path}…", "green"))
            try:
                download_pfam_db(base_url, data_path, manifest, verify, args.force)
            except DownloadError as exc:
                print(colorify(f"  Pfam not available for release {args.release} "
                               f"({exc}); skipping.", "yellow"))
        else:
            print("Skipping")
    elif not args.quiet:
        print(colorify("Skipping Pfam DB (already present). Use -P -f to force.", "lblue"))

    # ---- MMseqs (optional; may not be published for a given release) ----
    if args.mmseqs and (args.force or not pexists(get_eggnog_mmseqs_dbpath())):
        if args.allyes or ask("Download MMseqs2 database?") == "y":
            print(colorify(f"Downloading MMseqs2 at {data_path}…", "green"))
            try:
                download_mmseqs_db(base_url, data_path, manifest, verify, args.force)
            except DownloadError as exc:
                print(colorify(f"  MMseqs2 not available for release {args.release} "
                               f"({exc}); skipping.", "yellow"))
        else:
            print("Skipping")
    elif not args.quiet:
        print(colorify("Skipping MMseqs2 DB (already present). Use -M -f to force.", "lblue"))

    print(colorify("Finished.", "green"))


if __name__ == "__main__":
    main()
