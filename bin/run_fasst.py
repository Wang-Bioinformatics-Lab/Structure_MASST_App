import re
import pandas as pd
import argparse
import os
import json
import time
import requests
from collections import deque
from tqdm import tqdm
import sys


HERE = os.path.dirname(__file__)  
PKG_PATH = os.path.abspath(os.path.join(HERE, '..', 'external', 'GNPSDataPackage'))

if PKG_PATH not in sys.path:
    sys.path.insert(0, PKG_PATH)


from gnpsdata import fasst

from bin.fasst_rate import submit_with_rate_limit
from bin.scores import check_score


# FASST reports these while a task is still in flight; only a payload carrying
# "results" is terminal. Kept as an allowlist of non-terminal states so a new
# intermediate status shows up as a timeout rather than as a silent empty result.
FASST_NONTERMINAL_STATUS = {"PENDING", "RUNNING", "QUEUED", "STARTED", "PROGRESS"}
FASST_API_SERVER_URL = os.environ.get("FASST_API_SERVER_URL", "https://fasst2.gnps2.org")
FASST_POLL_INTERVAL = 2      # seconds between polls
FASST_POLL_TIMEOUT = 900     # seconds to wait for one query before giving up



def query_fasst_usi(status, usi, analog=False, precursor_mz_tol=0.05,
                    matching_peaks=6, modimass=None, elimination=False, addition=False, log_output=None,
                    host=None, errors=None):
    """Collect one FASST query. A failed query returns an empty frame, like one
    without matches; pass a list as `errors` to tell the two apart (the error
    message is appended to it)."""

    #print(f"Querying FASST for USI {usi} with status {status} and parameters: analog={analog}, precursor_mz_tol={precursor_mz_tol}, matching_peaks={matching_peaks}, modimass={modimass}, elimination={elimination}, addition={addition}")
    try:
        print(f"Submitting FASST query for USI {usi} with status {status}")
        
        # Poll until the task reaches a terminal state.
        # gnpsdata.fasst.get_results() only re-polls while the API reports "PENDING",
        # but the FASST API reports "RUNNING" for an in-flight task, which falls
        # straight through and comes back here as a bare {"status", "message"} payload
        # with no "results" key. Treat anything that is not a result as "keep polling".
        response = None
        notfound_retries = 0
        deadline = time.time() + FASST_POLL_TIMEOUT
        while True:
            response = fasst.get_results(status, host=host or FASST_API_SERVER_URL, blocking=True)  # same host as the submit
            resp_status = response.get("status") if isinstance(response, dict) else None

            # task id not registered yet, right after submission
            if resp_status == "NOT_FOUND" and response.get("error") == "Invalid Task ID":
                notfound_retries += 1
                if notfound_retries <= 10:  # ~10s grace window
                    time.sleep(1)
                    continue

            if "results" not in response and resp_status in FASST_NONTERMINAL_STATUS:
                if time.time() >= deadline:
                    raise RuntimeError(
                        f"Timed out after {FASST_POLL_TIMEOUT}s waiting for FASST task "
                        f"{status.get('task_id')} (last status {resp_status})"
                    )
                time.sleep(FASST_POLL_INTERVAL)
                continue

            if 'error' in response:
                if log_output:
                    with open(os.path.join(log_output, re.sub(r"[^A-Za-z0-9._-]", "_", str(usi))[:150] + "_error.log"), "w") as f:  # usi is user input: no path parts
                        json.dump(response, f)

                raise RuntimeError(response['error'])
            break

        print(f"Response keys: {response.keys()}")

        # minimal safety: if no results, bail out (don’t crash)
        if "results" not in response:
            print(f"FASST returned no results payload: {response}")
            # return empty dataframe / None / raise — whatever your function expects
            raise RuntimeError(response.get("error", "No results in response"))

        return filter_hits(response["results"], usi, analog=analog, precursor_mz_tol=precursor_mz_tol,
                           matching_peaks=matching_peaks, modimass=modimass,
                           elimination=elimination, addition=addition)
    except Exception as e:
        print(f"Failed at retrieving {status} with usi {usi}")
        print(f"Error: {e}")
        if errors is not None:
            errors.append(str(e))
        return pd.DataFrame()


def filter_hits(response_list, usi, analog=False, precursor_mz_tol=0.05,
                matching_peaks=6, modimass=None, elimination=False, addition=False):
    """The hits of one FASST search (its result rows) that StructureMASST keeps,
    labelled with the query (`query_spectrum_id`)."""
    try:
        modimass_val = float(modimass)
    except (TypeError, ValueError):
        modimass_val = None

    if len(response_list) > 0:
        df = pd.DataFrame(response_list)

        # If column "Charge" present make sure it is integeter and absolute value <= 1
        if 'Charge' in df.columns:
            df['Charge'] = pd.to_numeric(df['Charge'], errors='coerce').fillna(0).astype(int)
            df = df[df['Charge'].abs() <= 1]

        if analog == False:
            df = df[df['Delta Mass'].abs() <= precursor_mz_tol]
            print(f"Delta Mass filter applied: {precursor_mz_tol}")

        elif analog == True:
            #if in the USI column the first value ends on ".0" remove the last two characters from each entry
            if len(df) and df["USI"].iloc[0].endswith(".0"):
                df["USI"] = df["USI"].str[:-2]

            df['Delta Mass'] = df['Delta Mass'].astype(float)
            df['Delta Mass'] = df['Delta Mass'] * -1
            df['Unit Delta Mass'] = df['Delta Mass'].round(0).astype(int)
            df = df[(df['Delta Mass'].abs() >= 0.5) | (df['Delta Mass'].abs() <= precursor_mz_tol)]
            df.loc[df['Delta Mass'].abs() <= precursor_mz_tol, 'Modified'] = 'no'
            df.loc[df['Delta Mass'] > precursor_mz_tol, 'Modified'] = 'addition'
            df.loc[df['Delta Mass'] < -precursor_mz_tol, 'Modified'] = 'elimination'

            # if delta mass is below 1 set it to 0
            df.loc[df['Delta Mass'].abs() < 1, 'Delta Mass'] = 0.0

            if modimass_val is not None:
                df = df[
                    (df['Delta Mass'].abs() <= precursor_mz_tol) |
                    ((df['Delta Mass'].abs() - modimass_val).abs() <= precursor_mz_tol)
                ]

            if elimination and not addition:
                df = df[(df['Delta Mass'].abs() <= precursor_mz_tol) | (df['Delta Mass'] < 0)]

            if addition and not elimination:
                df = df[(df['Delta Mass'].abs() <= precursor_mz_tol) | (df['Delta Mass'] > 0)]

        df = df[df['Matching Peaks'] >= matching_peaks]
        df['query_spectrum_id'] = usi
        return df
    else:
        return pd.DataFrame()


# ---------------------------------------------------------------------------
# FASST v2 API: scores other than cosine
#
# The production-compatible API above (POST /search) scores by cosine only and
# ignores a `score` parameter. FASST's v2 API (POST /api/v2/search) also scores
# by spectral entropy or reverse cosine; its result rows are the compat rows with
# the score column named after the score. For cosine both APIs return the same
# hits. Clients that are not FASST collaborators may only run a few v2 searches
# at once (GET /api/v2/limits), so search_v2 keeps that many running and
# submits the next one when one finishes.
# ---------------------------------------------------------------------------

V2_HEADERS = {"User-Agent": "StructureMASST (+https://github.com/Wang-Bioinformatics-Lab/Structure_MASST_App)"}
V2_PUBLIC_IN_FLIGHT = {False: 8, True: 2}   # exact / analog searches at once, if the limits cannot be read
V2_UNCAPPED_IN_FLIGHT = 50                  # collaborators have no cap: as many as the compat path submits
V2_POLL_INTERVAL = 1.0                      # FASST asks for at most one status poll per second
V2_RESUBMITS = 2                            # an evicted or forgotten result is searched again this often


class FasstRejected(RuntimeError):
    """FASST refused the search parameters themselves, so every spectrum would fail alike."""


class _Expired(Exception):
    pass


def _error_text(r):
    try:
        d = r.json()
    except ValueError:
        return f"HTTP {r.status_code}: {r.text[:200]}"
    if isinstance(d, dict):
        return str(d.get("detail") or d.get("error") or d)
    return str(d)


def v2_in_flight_cap(host, analog):
    """How many v2 searches of this kind FASST lets this client run at once."""
    try:
        r = requests.get(f"{host}/api/v2/limits", headers=V2_HEADERS, timeout=15)
        r.raise_for_status()
        search = r.json()["you"]["features"]["search"]
        cap = search.get("analog_in_flight" if analog else "exact_in_flight")
        return V2_UNCAPPED_IN_FLIGHT if cap is None else max(1, int(cap))
    except Exception as e:
        print(f"[fasst v2] could not read the limits ({e}); assuming the public ones")
        return V2_PUBLIC_IN_FLIGHT[bool(analog)]


def _v2_submit(host, body):
    r = requests.post(f"{host}/api/v2/search", json=body, headers=V2_HEADERS, timeout=60)
    if r.status_code in (429, 503):
        r.raise_for_status()  # submit_with_rate_limit waits (Retry-After) and tries again
    if r.status_code == 422:
        try:
            code = r.json().get("code")
        except (ValueError, AttributeError):
            code = None
        if code == "param_limit":
            raise FasstRejected(f"FASST refused the search parameters: {_error_text(r)}")
    if r.status_code >= 400:
        raise RuntimeError(_error_text(r))
    return r.json()


def _v2_status(host, job):
    r = requests.get(f"{host}{job['status_url']}", headers=V2_HEADERS, timeout=30)
    if r.status_code == 429:
        return {"status": "WAIT"}
    try:
        return r.json()
    except ValueError:
        return {"status": "UNKNOWN", "error": f"HTTP {r.status_code}"}


def _v2_rows(host, job):
    """Every hit of a finished search (JSON lines carry all of them, JSON at most 100,000)."""
    rows, end = [], None
    with requests.get(f"{host}{job['result_url']}", params={"format": "jsonl"},
                      headers=V2_HEADERS, timeout=300, stream=True) as r:
        if r.status_code == 410:
            raise _Expired()
        if r.status_code >= 400:
            raise RuntimeError(_error_text(r))
        for line in r.iter_lines():
            if not line:
                continue
            record = json.loads(line)
            if isinstance(record, dict) and set(record) == {"end"}:
                end = record["end"]
            else:
                rows.append(record)
    if end is None:
        raise RuntimeError("the FASST result ended early")
    if not end.get("complete", True):
        print(f"[fasst v2] FASST returned {end.get('results')} of {end.get('total_results')} hits "
              f"({end.get('truncated_reason')})")
    return rows


def search_v2(queries, database, score="cosine", reverse="index", analog=False,
              precursor_mz_tol=0.05, fragment_mz_tol=0.05, min_score=0.7, matching_peaks=6,
              modimass=None, elimination=False, addition=False, lower_delta=170, upper_delta=170,
              host=None, failures=None, poll_interval=V2_POLL_INTERVAL, timeout=FASST_POLL_TIMEOUT):
    """Search FASST's v2 API for each query, scored by `score` (cosine, entropy or
    reverse_cosine; `reverse` picks the side whose unmatched peaks reverse cosine
    ignores: "index" for the raw data spectrum, "query" for the query).

    queries: (query id, {"usi": ...} or {"spectrum": {"precursor_mz", "peaks"}}) pairs.
    Returns the filtered hit tables (filter_hits) of the queries with hits. Queries
    FASST could not search are appended to `failures` as {"spectrum", "error"};
    parameters FASST refuses for every search raise FasstRejected.
    """
    host = host or FASST_API_SERVER_URL
    check_score(score, reverse)
    body = {
        "library": database, "analog": bool(analog), "score": score,
        "pm_tolerance": precursor_mz_tol, "fragment_tolerance": fragment_mz_tol,
        "cosine_threshold": min_score,          # the minimum of the chosen score
        "min_matched_peaks": int(matching_peaks),
        "lower_delta": lower_delta, "upper_delta": upper_delta, "async": True,
    }
    if score == "reverse_cosine":
        body["reverse"] = reverse
    keep = dict(analog=analog, precursor_mz_tol=precursor_mz_tol, matching_peaks=matching_peaks,
                modimass=modimass, elimination=elimination, addition=addition)

    def fail(qid, message):
        print(f"[fasst v2] {qid}: {message}")
        if failures is not None:
            failures.append({"spectrum": qid, "error": message})

    cap = v2_in_flight_cap(host, analog)
    print(f"[fasst v2] {len(queries)} search(es) scored by {score}, at most {cap} at once")
    waiting = deque(dict(queries).items())    # one search per query id
    resubmits = {}
    downloads = {}                            # query id -> result downloads that broke off
    running = {}                              # query id -> (query, job, submitted at)
    tables = []
    while waiting or running:
        while waiting and len(running) < cap:
            qid, query = waiting.popleft()
            try:
                job = submit_with_rate_limit(_v2_submit, host, dict(body, **query))
            except FasstRejected:
                raise
            except Exception as e:
                fail(qid, str(e))
                continue
            print("submitted", query.get("usi") or qid)
            running[qid] = (query, job, time.time())

        time.sleep(poll_interval)
        for qid, (query, job, since) in list(running.items()):
            try:
                st = job if "results" in job else _v2_status(host, job)
            except requests.RequestException as e:      # a network hiccup: ask again next round
                st = {"status": "UNKNOWN", "error": str(e)}
            status = st.get("status")
            if "results" in st or status == "COMPLETED":
                try:
                    rows = st["results"] if "results" in st else _v2_rows(host, job)
                except _Expired:
                    status = "EXPIRED"
                except requests.RequestException as e:  # the download broke off: fetch it again
                    downloads[qid] = downloads.get(qid, 0) + 1
                    if downloads[qid] < 3:
                        continue
                    del running[qid]
                    fail(qid, str(e))
                    continue
                except Exception as e:
                    del running[qid]
                    fail(qid, str(e))
                    continue
                else:
                    del running[qid]
                    df = filter_hits(rows, qid, **keep)
                    print(f"Returned {len(df)} rows for SID {qid}")
                    if not df.empty:
                        tables.append(df)
                    continue
            if status in ("EXPIRED", "NOT_FOUND"):      # dropped before it was read: search again
                del running[qid]
                resubmits[qid] = resubmits.get(qid, 0) + 1
                if resubmits[qid] <= V2_RESUBMITS:
                    waiting.appendleft((qid, query))
                else:
                    fail(qid, f"FASST dropped the result before it could be read ({status})")
            elif status in ("FAILED", "CANCELLED"):
                del running[qid]
                fail(qid, st.get("error") or status)
            elif time.time() - since > timeout:
                del running[qid]
                fail(qid, f"timed out after {timeout}s (last status {status})")
    return tables


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Query FASST USI')
    parser.add_argument('input', help='Input file path')
    parser.add_argument('--database', help='Database to query', default='metabolomicspanrepo_index_latest')
    parser.add_argument('--analog', help='Analog search', default=False, type=bool)
    parser.add_argument('--precursor_mz_tol', help='Precursor m/z tolerance', default=0.05, type=float)
    parser.add_argument('--fragment_mz_tol', help='Fragment m/z tolerance', default=0.05, type=float)
    parser.add_argument('--min_cos', help='Minimum cosine score', default=0.7, type=float)
    parser.add_argument('--cache', help='Use cache', default="Yes")
    parser.add_argument('--test', help='test', default=False, type=bool)
    args = parser.parse_args()


