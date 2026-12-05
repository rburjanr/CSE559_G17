"""Cached, release-consistent InterPro HTTP retrieval and occurrence normalization."""

import hashlib
import http.client
import json
import socket
import ssl
import time
from datetime import datetime, timezone
from email.utils import parsedate_to_datetime
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import urljoin, urlparse
from urllib.request import Request, urlopen

from domains.build_cohort import ACCESSION, write_json

BASE = "https://www.ebi.ac.uk/interpro/api/"
SCHEMA = 1
ANNOTATION_FIELDS = [ACCESSION, "Gene symbol", "annotation_source", "domain_accession",
                     "domain_name", "entry_type", "start", "end", "fragments", "occurrence",
                     "pfam_accession", "pfam_name", "interpro_accession", "interpro_name",
                     "interpro_member_pfam", "model", "score", "representative",
                     "protein_length", "sequence_match", "retrieved_at", "interpro_version",
                     "interpro_minor_version"]


class AnnotationError(Exception):
    """A request/schema failure, never evidence that a protein has no domains."""


class UnresolvedError(AnnotationError):
    """An accession or sequence cannot safely be matched to the roster."""


class CacheMiss(AnnotationError):
    pass


class ReleaseMismatch(AnnotationError):
    """Stop the run when the live API and cache can no longer form one snapshot."""


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def release(envelope):
    headers = {key.lower(): value for key, value in envelope["headers"].items()}
    return {"interpro_version": headers.get("interpro-version"),
            "interpro_minor_version": headers.get("interpro-version-minor")}


def tls_context(ca_file=None):
    # Some python.org macOS installs lack their own CA bundle. Use the system's
    # installed bundle in that case; never disable certificate verification.
    defaults = ssl.get_default_verify_paths()
    if ca_file is None and defaults.cafile is None and Path("/etc/ssl/cert.pem").is_file():
        ca_file = "/etc/ssl/cert.pem"
    return ssl.create_default_context(cafile=ca_file)


class Client:
    def __init__(self, cache_dir, delay=1.0, timeout=30.0, retries=3, offline=False,
                 refresh=False, ca_file=None):
        self.cache_dir = Path(cache_dir)
        self.delay, self.timeout, self.retries = delay, timeout, retries
        self.offline, self.refresh = offline, refresh
        self.context = tls_context(ca_file)
        self.last_request = None
        self.network_requests = 0
        self.cache_hits = 0
        self.lock_path = self.cache_dir / "release.json"
        self.pinned_release = None
        if self.lock_path.exists():
            self.pinned_release = json.loads(self.lock_path.read_text(encoding="utf-8"))

    def check_release(self, envelope):
        current = release(envelope)
        if not current["interpro_version"]:
            raise AnnotationError("Missing InterPro-Version response header; cannot establish release")
        if self.pinned_release is not None and self.pinned_release != current:
            raise ReleaseMismatch(f"Mixed API releases: cache pinned to {self.pinned_release}, received {current}. "
                                  "Use a separate cache directory for a different release.")
        if self.pinned_release is None:
            self.pinned_release = current
            write_json(self.lock_path, current)

    def request(self, url):
        parsed = urlparse(url)
        if parsed.scheme != "https" or parsed.netloc != "www.ebi.ac.uk" or not parsed.path.startswith("/interpro/api/"):
            raise AnnotationError(f"Unexpected API URL: {url}")
        for attempt in range(self.retries + 1):
            if self.last_request is not None:
                time.sleep(max(0, self.delay - (time.monotonic() - self.last_request)))
            self.last_request = time.monotonic()
            self.network_requests += 1
            retry_after = None
            try:
                request = Request(url, headers={"Accept": "application/json",
                                               "User-Agent": "CSE559-G17-domains/1.0"})
                with urlopen(request, timeout=self.timeout, context=self.context) as response:
                    status, headers = response.status, dict(response.headers.items())
                    body = response.read()
                if status not in (200, 204):
                    raise AnnotationError(f"Unexpected HTTP {status}: {url}")
                try:
                    payload = json.loads(body) if status == 200 else None
                except (json.JSONDecodeError, UnicodeDecodeError) as exc:
                    raise AnnotationError(f"Invalid JSON from {url}: {exc}") from exc
                if status == 200 and not isinstance(payload, dict):
                    raise AnnotationError(f"Expected JSON object from {url}")
                return {"schema_version": SCHEMA, "url": url, "retrieved_at": utc_now(),
                        "http_status": status, "headers": headers, "payload": payload}
            except HTTPError as exc:
                code = exc.code
                retry_after = exc.headers.get("Retry-After") if exc.headers else None
                exc.close()
                if code in (404, 410):
                    raise UnresolvedError(f"HTTP {code}: accession/endpoint unresolved: {url}") from exc
                if code not in (408, 425, 429) and not 500 <= code < 600:
                    raise AnnotationError(f"HTTP {code}: {url}") from exc
                error = f"HTTP {code}: {url}"
            except (URLError, TimeoutError, socket.timeout, http.client.HTTPException, OSError) as exc:
                error = f"{type(exc).__name__}: {exc} ({url})"
            if attempt == self.retries:
                raise AnnotationError(f"Request failed after {attempt + 1} attempts: {error}")
            wait = min(30.0, 2.0 ** (attempt + 1))
            if retry_after:
                try:
                    wait = max(wait, float(retry_after))
                except ValueError:
                    try:
                        wait = max(wait, (parsedate_to_datetime(retry_after) - datetime.now(timezone.utc)).total_seconds())
                    except (TypeError, ValueError, OverflowError):
                        pass
            time.sleep(wait)

    def get(self, url, relative_path):
        path = self.cache_dir / relative_path
        if path.exists() and not self.refresh:
            try:
                envelope = json.loads(path.read_text(encoding="utf-8"))
            except (ValueError, OSError) as exc:
                raise AnnotationError(f"Unreadable cache {path}: {exc}; use --refresh") from exc
            if (envelope.get("schema_version") != SCHEMA or envelope.get("url") != url
                    or envelope.get("http_status") not in (200, 204)
                    or not isinstance(envelope.get("headers"), dict)
                    or not isinstance(envelope.get("retrieved_at"), str)):
                raise AnnotationError(f"Invalid cache envelope {path}; use --refresh")
            self.check_release(envelope)
            self.cache_hits += 1
            return envelope
        if self.offline:
            raise CacheMiss(f"Not cached: {url}")
        envelope = self.request(url)
        self.check_release(envelope)
        write_json(path, envelope)
        return envelope


def fetch_protein(client, row):
    accession = row[ACCESSION]
    protein = client.get(BASE + f"protein/uniprot/{accession}/", f"{accession}/protein.json")
    payload = protein.get("payload") or {}
    metadata = payload.get("metadata")
    if protein["http_status"] != 200 or not isinstance(metadata, dict):
        raise UnresolvedError(f"{accession}: no protein metadata")
    if str(metadata.get("accession", "")).upper() != accession:
        raise UnresolvedError(f"{accession}: API returned a different accession")
    sequence = metadata.get("sequence")
    if not isinstance(sequence, str) or not sequence:
        raise UnresolvedError(f"{accession}: API protein sequence unavailable")
    if (metadata.get("length") != len(sequence)
            or len(sequence) != int(row["Sequence length (aa)"])
            or hashlib.sha256(sequence.encode("ascii")).hexdigest() != row["Sequence SHA256"]):
        raise UnresolvedError(f"{accession}: API sequence differs from roster; coordinates not transferred")
    entries, envelopes, visited = [], [protein], set()
    url = BASE + f"entry/all/protein/uniprot/{accession}/?page_size=200"
    expected_count = None
    for page in range(1, 101):
        if url in visited or f"/protein/uniprot/{accession}/".lower() not in url.lower():
            raise AnnotationError(f"Invalid/repeated pagination URL: {url}")
        visited.add(url)
        envelope = client.get(url, f"{accession}/entries_{page:04d}.json")
        envelopes.append(envelope)
        if envelope["http_status"] == 204:
            if page != 1:
                raise AnnotationError(f"{accession}: unexpected empty pagination page")
            break  # Protein existence and exact sequence were already verified.
        data = envelope.get("payload")
        if (not isinstance(data, dict) or not isinstance(data.get("results"), list)
                or type(data.get("count")) is not int or "next" not in data):
            raise AnnotationError(f"{accession}: invalid entry-list response schema")
        if expected_count is None:
            expected_count = data["count"]
        if data["count"] != expected_count:
            raise AnnotationError(f"{accession}: entry count changed during pagination")
        entries.extend(data["results"])
        if data["next"] is None:
            break
        if not isinstance(data["next"], str) or not data["next"]:
            raise AnnotationError(f"{accession}: invalid next-page link")
        url = urljoin(url, data["next"])
    else:
        raise AnnotationError(f"{accession}: exceeded 100 annotation pages")
    if expected_count is not None and len(entries) != expected_count:
        raise AnnotationError(f"{accession}: incomplete annotations ({len(entries)}/{expected_count})")
    return entries, envelopes


def entry_name(metadata):
    name = metadata.get("name", "")
    if isinstance(name, dict):
        name = name.get("name") or name.get("short") or ""
    if not isinstance(name, str):
        raise AnnotationError("Invalid entry name")
    return name


def normalize(row, entries, envelopes, entry_types=("domain",)):
    """One row per source entry/location; retain discontinuous fragments as JSON."""
    accession = row[ACCESSION]
    metadata_by_id, seen = {}, set()
    for entry in entries:
        if not isinstance(entry, dict) or not isinstance(entry.get("metadata"), dict):
            raise AnnotationError(f"{accession}: missing entry metadata")
        metadata = entry["metadata"]
        if not all(isinstance(metadata.get(k), str) and metadata[k]
                   for k in ("accession", "source_database", "type")):
            raise AnnotationError(f"{accession}: missing entry identifier/source/type")
        key = (metadata["source_database"], metadata["accession"])
        if key in seen:
            raise AnnotationError(f"{accession}: duplicate entry across annotation pages: {key}")
        seen.add(key)
        metadata_by_id[metadata["accession"].upper()] = metadata
    result = []
    for entry in entries:
        metadata = entry["metadata"]
        source, kind = metadata["source_database"].lower(), metadata["type"].lower()
        if source not in ("pfam", "interpro") or kind not in entry_types:
            continue
        identifier, name = metadata["accession"].upper(), entry_name(metadata)
        if not name:
            raise AnnotationError(f"{accession}: missing name for {identifier}")
        interpro = identifier if source == "interpro" else metadata.get("integrated") or ""
        interpro = interpro.upper()
        interpro_metadata = metadata_by_id.get(interpro, {})
        proteins = entry.get("proteins")
        if not isinstance(proteins, list) or not proteins:
            raise AnnotationError(f"{accession}: missing proteins for {identifier}")
        matching = [p for p in proteins if str(p.get("accession", "")).upper() == accession]
        if len(matching) != 1:
            raise AnnotationError(f"{accession}: expected one protein match for {identifier}")
        protein = matching[0]
        length = int(row["Sequence length (aa)"])
        if protein.get("protein_length") != length:
            raise UnresolvedError(f"{accession}: entry coordinates use a different protein length")
        locations = protein.get("entry_protein_locations")
        if not isinstance(locations, list) or not locations:
            raise AnnotationError(f"{accession}: missing locations for {identifier}")
        for occurrence, location in enumerate(locations, 1):
            fragments = location.get("fragments")
            if not isinstance(fragments, list) or not fragments:
                raise AnnotationError(f"{accession}: empty fragments for {identifier}")
            for fragment in fragments:
                start, end = fragment.get("start"), fragment.get("end")
                if type(start) is not int or type(end) is not int or not 1 <= start <= end <= length:
                    raise AnnotationError(f"{accession}: invalid coordinates for {identifier}")
            result.append({ACCESSION: accession, "Gene symbol": row["Gene symbol"],
                           "annotation_source": source, "domain_accession": identifier,
                           "domain_name": name, "entry_type": kind,
                           "start": min(f["start"] for f in fragments),
                           "end": max(f["end"] for f in fragments),
                           "fragments": json.dumps(fragments, sort_keys=True, separators=(",", ":")),
                           "occurrence": occurrence,
                           "pfam_accession": identifier if source == "pfam" else "",
                           "pfam_name": name if source == "pfam" else "",
                           "interpro_accession": interpro,
                           "interpro_name": entry_name(interpro_metadata),
                           "interpro_member_pfam": json.dumps(
                               (interpro_metadata.get("member_databases") or {}).get("pfam", {}),
                               sort_keys=True, separators=(",", ":")),
                           "model": location.get("model") or "",
                           "score": location.get("score") if location.get("score") is not None else "",
                           "representative": location.get("representative", ""),
                           "protein_length": length, "sequence_match": True,
                           "retrieved_at": max(e["retrieved_at"] for e in envelopes),
                           **release(envelopes[0])})
    return sorted(result, key=lambda r: (0 if r["annotation_source"] == "pfam" else 1,
                                        r["start"], r["end"], r["domain_accession"], r["occurrence"]))
