"""A stand-in for GNPS2's AI service (ai.gnps2.org), to try the AI box without a
GNPS2 account: start the server with GNPS2_AI_BASE=http://127.0.0.1:8791.

It answers the endpoints the shared client (apps.gnps2.org/static/gnps2ai/gnps2ai.js)
uses: /login (tester / pw), /logout, /me, /models and /chat, the reply streamed as
NDJSON (chunk ... done), with credentialed CORS for the pages' origins (--origins).
/chat answers with the next reply queued by POST /_script {"replies": [...]}; with
none queued and --human DIR, it writes each request to DIR/req_<n>.json and waits
for DIR/reply_<n>.txt, for a model played by hand. GET /_log lists the /chat
requests; POST /_reset {"signed_in": bool} empties the queue and the log.

    python tests/gnps2ai_standin.py --origins http://localhost:5077 --human /tmp/ai
"""
import argparse
import json
import os
import threading
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

ap = argparse.ArgumentParser(description="A stand-in for GNPS2's AI service.")
ap.add_argument("--port", type=int, default=8791)
ap.add_argument("--origins", default="http://127.0.0.1:5077,http://localhost:5077",
                help="the pages' origins, comma-separated")
ap.add_argument("--human", default=None, help="a directory: requests without a queued reply wait for one written there")
args = ap.parse_args()
ORIGINS = set(args.origins.split(","))
state = {"signed_in": False, "replies": [], "log": [], "n": 0}
lock = threading.Lock()


class Handler(BaseHTTPRequestHandler):
    protocol_version = "HTTP/1.1"

    def log_message(self, *a):
        pass

    def cors(self):
        origin = self.headers.get("Origin")
        if origin in ORIGINS:
            self.send_header("Access-Control-Allow-Origin", origin)
            self.send_header("Access-Control-Allow-Credentials", "true")
            self.send_header("Access-Control-Allow-Headers", "Content-Type")
            self.send_header("Access-Control-Allow-Methods", "GET, POST")
            self.send_header("Vary", "Origin")

    def json(self, code, obj):
        body = json.dumps(obj).encode()
        self.send_response(code)
        self.cors()
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def body(self):
        n = int(self.headers.get("Content-Length") or 0)
        return json.loads(self.rfile.read(n) or b"{}") if n else {}

    def do_OPTIONS(self):
        self.send_response(204)
        self.cors()
        self.send_header("Content-Length", "0")
        self.end_headers()

    def do_GET(self):
        if self.path == "/me":
            if not state["signed_in"]:
                return self.json(401, {"detail": "not signed in"})
            return self.json(200, {"user": "tester", "source": "stand-in", "tokens_remaining_this_hour": 990000,
                                   "hourly_quota": 1000000, "lifetime_used": 0})
        if self.path == "/models":
            if not state["signed_in"]:
                return self.json(401, {"detail": "not signed in"})
            return self.json(200, {"default_tier": "high", "tiers_enabled": True, "prompt_kinds": ["none"], "tiers": [
                {"tier": "high", "model": "standin-high", "label": "Stand-in (high)", "quota_multiplier": 1},
                {"tier": "low", "model": "ucr-standin", "label": "UCR stand-in", "quota_multiplier": 1}]})
        if self.path == "/_log":
            return self.json(200, state["log"])
        self.json(404, {"detail": "not found"})

    def do_POST(self):
        b = self.body()
        if self.path == "/login":
            if b.get("username") == "tester" and b.get("password") == "pw":
                state["signed_in"] = True
                return self.json(200, {"ok": True})
            return self.json(401, {"detail": "Wrong GNPS2 username or password."})
        if self.path == "/logout":
            state["signed_in"] = False
            return self.json(200, {"ok": True})
        if self.path == "/_script":
            with lock:
                state["replies"].extend(b.get("replies", []))
            return self.json(200, {"queued": len(state["replies"])})
        if self.path == "/_reset":
            with lock:
                state.update(signed_in=bool(b.get("signed_in")), replies=[], log=[])
            return self.json(200, {"ok": True})
        if self.path != "/chat":
            return self.json(404, {"detail": "not found"})
        if not state["signed_in"]:
            return self.json(401, {"detail": "Sign in with GNPS2 to use AI features."})
        with lock:
            state["log"].append(b)
            state["n"] += 1
            n = state["n"]
            reply = state["replies"].pop(0) if state["replies"] else None
        if reply is None and args.human:
            with open(os.path.join(args.human, f"req_{n}.json"), "w") as f:
                json.dump(b, f, indent=1)
            path = os.path.join(args.human, f"reply_{n}.txt")
            for _ in range(3600):
                if os.path.exists(path):
                    time.sleep(0.2)  # the reply written whole
                    with open(path) as f:
                        reply = f.read()
                    break
                time.sleep(0.5)
        if reply is None:
            reply = "(the stand-in has no reply queued)"
        self.send_response(200)
        self.cors()
        self.send_header("Content-Type", "application/x-ndjson")
        self.send_header("Transfer-Encoding", "chunked")
        self.end_headers()

        def event(obj):
            data = (json.dumps(obj) + "\n").encode()
            self.wfile.write(f"{len(data):x}\r\n".encode() + data + b"\r\n")
            self.wfile.flush()

        for i in range(0, len(reply), 40):
            event({"type": "chunk", "delta": reply[i:i + 40]})
            time.sleep(0.01)
        prompt = sum(len(m.get("content", "")) for m in b.get("messages", [])) // 4
        low = b.get("model_tier") == "low"
        event({"type": "done", "model": "ucr-standin" if low else "standin-high", "tier": b.get("model_tier") or "high",
               "usage": {"prompt_tokens": prompt, "completion_tokens": len(reply) // 4, "total_tokens": prompt + len(reply) // 4},
               "tokens_remaining_this_hour": 980000, "hourly_quota": 1000000})
        self.wfile.write(b"0\r\n\r\n")
        self.wfile.flush()


ThreadingHTTPServer(("127.0.0.1", args.port), Handler).serve_forever()
