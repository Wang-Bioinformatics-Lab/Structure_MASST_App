"""FASST scores other than cosine (bin/run_fasst.search_v2), against a small fake FASST v2 server."""
import json
import threading
import uuid
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import urlparse

import pandas as pd
import pytest

import bin.run_fasst as rf
import bin.workflow_stepwise as ws
from bin.scores import as_cosine, check_score, score_column


class FakeFasst:
    """POST /api/v2/search, GET /api/v2/jobs/{id}[/result], GET /api/v2/limits."""

    def __init__(self, cap=2, fail=(), expire_once=(), polls=2):
        self.cap, self.fail, self.expire_once, self.polls = cap, set(fail), set(expire_once), polls
        self.lock = threading.Lock()
        self.bodies, self.jobs = [], {}
        self.open = 0          # submitted and not yet read or failed
        self.most_open = 0

    def rows(self, body):
        col = {"cosine": "Cosine", "entropy": "Entropy", "reverse_cosine": "Reverse Cosine"}[body["score"]]
        q = body.get("usi") or json.dumps(body.get("spectrum"))
        return [
            {"USI": f"mzspec:MSV1:peak/{abs(hash(q)) % 97}.mzML:scan:1", "Delta Mass": 0.0, "Charge": 1, col: 0.91, "Matching Peaks": 8},
            {"USI": "mzspec:MSV1:peak/far.mzML:scan:2", "Delta Mass": 0.4, "Charge": 1, col: 0.95, "Matching Peaks": 9},  # outside pm tolerance
            {"USI": "mzspec:MSV1:peak/few.mzML:scan:3", "Delta Mass": 0.0, "Charge": 1, col: 0.99, "Matching Peaks": 2},  # too few peaks
        ]

    def handler(fake):
        class H(BaseHTTPRequestHandler):
            def log_message(self, *a):
                pass

            def send(self, code, payload, ctype="application/json"):
                data = payload if isinstance(payload, bytes) else json.dumps(payload).encode()
                self.send_response(code)
                self.send_header("Content-Type", ctype)
                self.send_header("Content-Length", str(len(data)))
                self.end_headers()
                self.wfile.write(data)

            def do_POST(self):
                body = json.loads(self.rfile.read(int(self.headers["Content-Length"])))
                with fake.lock:
                    fake.bodies.append(body)
                    if body["pm_tolerance"] > 0.5:
                        return self.send(422, {"detail": "pm_tolerance above 0.5 Da", "code": "param_limit"})
                    if fake.open >= fake.cap:
                        return self.send(429, {"code": "busy"})
                    jid = str(uuid.uuid4())
                    q = body.get("usi") or "peaks"
                    fake.jobs[jid] = {"body": body, "polls": 0, "query": q}
                    fake.open += 1
                    fake.most_open = max(fake.most_open, fake.open)
                self.send(202, {"id": jid, "status": "PENDING", "status_url": f"/api/v2/jobs/{jid}",
                                "result_url": f"/api/v2/jobs/{jid}/result"})

            def do_GET(self):
                path = urlparse(self.path).path
                if path == "/api/v2/limits":
                    return self.send(200, {"you": {"features": {"search": {"exact_in_flight": fake.cap, "analog_in_flight": 1}}}})
                parts = path.strip("/").split("/")
                job = fake.jobs.get(parts[3])
                if job is None:
                    return self.send(404, {"status": "NOT_FOUND"})
                with fake.lock:
                    if parts[-1] == "result":
                        if job["query"] in fake.expire_once:
                            fake.expire_once.discard(job["query"])
                            fake.open -= 1
                            return self.send(410, {"status": "EXPIRED"})
                        fake.open -= 1
                        lines = [json.dumps(r) for r in fake.rows(job["body"])]
                        lines.append(json.dumps({"end": {"complete": True, "results": len(lines)}}))
                        return self.send(200, ("\n".join(lines) + "\n").encode(), "application/x-ndjson")
                    job["polls"] += 1
                    if job["polls"] < fake.polls:
                        return self.send(200, {"status": "RUNNING"})
                    if job["query"] in fake.fail:
                        fake.open -= 1
                        return self.send(200, {"status": "FAILED", "error": "resolving USI: 404"})
                    return self.send(200, {"status": "COMPLETED"})
        return H


@pytest.fixture
def fasst():
    servers = []

    def start(**kw):
        fake = FakeFasst(**kw)
        srv = ThreadingHTTPServer(("127.0.0.1", 0), fake.handler())
        threading.Thread(target=srv.serve_forever, daemon=True).start()
        servers.append(srv)
        fake.host = f"http://127.0.0.1:{srv.server_address[1]}"
        return fake

    yield start
    for s in servers:
        s.shutdown()


def search(fake, queries, **kw):
    failures = []
    tables = rf.search_v2(queries, "metabolomicspanrepo_index", host=fake.host, failures=failures,
                          poll_interval=0.01, precursor_mz_tol=0.02, matching_peaks=5, **kw)
    return tables, failures


def usis(n):
    return [(f"CCMSLIB{i:011d}", {"usi": f"mzspec:GNPS:GNPS-LIBRARY:accession:CCMSLIB{i:011d}"}) for i in range(n)]


def test_entropy_searches_stay_within_the_cap_and_keep_their_score(fasst):
    fake = fasst(cap=2)
    tables, failures = search(fake, usis(5), score="entropy", min_score=0.6)
    assert failures == []
    assert fake.most_open <= 2
    assert len(tables) == 5
    hits = pd.concat(tables)
    assert "Entropy" in hits.columns and "Cosine" not in hits.columns
    assert hits["Matching Peaks"].min() >= 5 and hits["Delta Mass"].abs().max() <= 0.02  # filter_hits applied
    assert sorted(hits["query_spectrum_id"]) == [q for q, _ in usis(5)]
    body = fake.bodies[0]
    assert (body["score"], body["cosine_threshold"], body["min_matched_peaks"], body["async"]) == ("entropy", 0.6, 5, True)
    assert body["analog"] is False and "reverse" not in body


def test_reverse_cosine_side_and_peak_queries(fasst):
    fake = fasst()
    spectrum = {"spectrum": {"precursor_mz": 500.2, "peaks": [[100.0, 1.0], [200.0, 2.0]]}}
    tables, failures = search(fake, [("MSBNK-X-1", spectrum)], score="reverse_cosine", reverse="query")
    assert failures == [] and "Reverse Cosine" in tables[0].columns
    body = fake.bodies[0]
    assert (body["score"], body["reverse"]) == ("reverse_cosine", "query")
    assert body["spectrum"] == spectrum["spectrum"] and "usi" not in body


def test_failed_searches_are_reported_and_evicted_results_searched_again(fasst):
    queries = usis(3)
    fake = fasst(fail={queries[0][1]["usi"]}, expire_once={queries[1][1]["usi"]})
    tables, failures = search(fake, queries, score="entropy")
    assert failures == [{"spectrum": queries[0][0], "error": "resolving USI: 404"}]
    assert sorted(t["query_spectrum_id"].iloc[0] for t in tables) == [queries[1][0], queries[2][0]]
    assert sum(b.get("usi") == queries[1][1]["usi"] for b in fake.bodies) == 2  # searched again once


def test_parameters_fasst_refuses_stop_the_search(fasst):
    fake = fasst()
    with pytest.raises(rf.FasstRejected, match="pm_tolerance"):
        rf.search_v2(usis(2), "metabolomicspanrepo_index", host=fake.host, score="entropy",
                     precursor_mz_tol=1.0, poll_interval=0.01)


def test_cosine_keeps_the_compat_api(monkeypatch):
    called = []
    monkeypatch.setattr(ws, "_compat_search", lambda queries, *a: called.append("compat") or [])
    monkeypatch.setattr(ws, "search_v2", lambda queries, *a, **kw: called.append(kw["score"]) or [])
    args = (usis(1), "db", False, 0.02, 0.02, 0.7, 5, None, False, False, None, None)
    ws._search_fasst(*args)
    ws._search_fasst(*args, score="entropy")
    ws._search_fasst(*args, score="reverse_cosine", reverse="index")
    assert called == ["compat", "entropy", "reverse_cosine"]
    with pytest.raises(ValueError):
        ws._search_fasst(*args, score="dot")


def test_best_match_per_file_by_the_chosen_score():
    hits = pd.DataFrame({
        "USI": ["mzspec:MSV1:a.mzML:scan:1", "mzspec:MSV1:a.mzML:scan:2"],
        "Entropy": [0.71, 0.93], "Matching Peaks": [12, 6], "query_spectrum_id": ["q", "q"],
    })
    redu = pd.DataFrame({"USI": ["mzspec:MSV1:a.mzML"], "Country": ["Peru"]})
    out = ws.add_redu(hits, redu)
    assert out["scan_id"].tolist() == [2] and out["Entropy"].tolist() == [0.93]


def test_score_helpers():
    df = pd.DataFrame({"USI": ["u"], "Reverse Cosine": [0.8]})
    assert score_column(df) == "Reverse Cosine"
    assert list(as_cosine(df).columns) == ["USI", "Cosine"]
    plain = pd.DataFrame({"USI": ["u"], "Cosine": [0.8]})
    assert as_cosine(plain) is plain and score_column(pd.DataFrame({"USI": []})) is None
    check_score("entropy")
    for bad in (("dot", "index"), ("reverse_cosine", "both")):
        with pytest.raises(ValueError):
            check_score(*bad)
