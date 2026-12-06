"""Shared HTTP session with retries and polite rate limiting."""
import time

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

_session = None
_last_call: dict[str, float] = {}


def session() -> requests.Session:
    global _session
    if _session is None:
        s = requests.Session()
        retry = Retry(
            total=5,
            backoff_factor=1.5,
            status_forcelist=(429, 500, 502, 503, 504),
            allowed_methods=("GET", "POST"),
        )
        s.mount("https://", HTTPAdapter(max_retries=retry))
        s.headers["User-Agent"] = "skintrials/1.0 (research data pipeline)"
        _session = s
    return _session


def get(url: str, params: dict, min_interval: float = 0.0, timeout: int = 60) -> requests.Response:
    """GET with a minimum gap between calls to the same host (NCBI allows 3/s without a key)."""
    host = url.split("/")[2]
    wait = _last_call.get(host, 0) + min_interval - time.monotonic()
    if wait > 0:
        time.sleep(wait)
    resp = session().get(url, params=params, timeout=timeout)
    _last_call[host] = time.monotonic()
    resp.raise_for_status()
    return resp


def post(url: str, payload: dict, headers: dict | None = None, min_interval: float = 0.0,
         timeout: int = 60) -> requests.Response:
    """JSON POST with the same per-host spacing (used by the EU CTIS search API)."""
    host = url.split("/")[2]
    wait = _last_call.get(host, 0) + min_interval - time.monotonic()
    if wait > 0:
        time.sleep(wait)
    resp = session().post(url, json=payload, headers=headers or {}, timeout=timeout)
    _last_call[host] = time.monotonic()
    resp.raise_for_status()
    return resp
