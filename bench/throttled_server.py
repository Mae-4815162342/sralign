#!/usr/bin/env python3
"""Static HTTP server with Range support and a *global* bandwidth cap.

Used by the benchmark to emulate a remote SRA/ENA endpoint: every pipeline downloads
its input (FASTQ.gz for ENA-style streaming, .sra for SRA-style tools) through the
same capped link, so network time is accounted for fairly.

    throttled_server.py --dir data --port 8765 --mbps 20
"""
import argparse
import os
import re
import threading
import time
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer


class Bucket:
    def __init__(self, rate):
        self.rate = rate
        self.lock = threading.Lock()
        self.t = time.monotonic()
        self.tokens = 0.0

    def take(self, n):
        if self.rate <= 0:
            return
        while True:
            with self.lock:
                now = time.monotonic()
                self.tokens = min(self.rate * 0.25, self.tokens + (now - self.t) * self.rate)
                self.t = now
                if self.tokens >= n:
                    self.tokens -= n
                    return
                wait = (n - self.tokens) / self.rate
            time.sleep(min(wait, 0.05))


BUCKET = Bucket(0)


class Handler(SimpleHTTPRequestHandler):
    protocol_version = "HTTP/1.1"

    def log_message(self, *a):
        pass

    def do_GET(self):
        path = self.translate_path(self.path)
        if not os.path.isfile(path):
            self.send_error(404)
            return
        size = os.path.getsize(path)
        start, end = 0, size - 1
        rng = self.headers.get("Range")
        if rng:
            m = re.match(r"bytes=(\d+)-(\d*)", rng)
            if m:
                start = int(m.group(1))
                if m.group(2):
                    end = int(m.group(2))
            self.send_response(206)
            self.send_header("Content-Range", f"bytes {start}-{end}/{size}")
        else:
            self.send_response(200)
        self.send_header("Content-Type", "application/octet-stream")
        self.send_header("Content-Length", str(end - start + 1))
        self.send_header("Accept-Ranges", "bytes")
        self.end_headers()
        with open(path, "rb") as fh:
            fh.seek(start)
            left = end - start + 1
            while left > 0:
                chunk = fh.read(min(65536, left))
                if not chunk:
                    break
                BUCKET.take(len(chunk))
                try:
                    self.wfile.write(chunk)
                except (BrokenPipeError, ConnectionResetError):
                    return
                left -= len(chunk)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--dir", required=True)
    p.add_argument("--port", type=int, default=8765)
    p.add_argument("--mbps", type=float, default=20.0, help="global cap in MB/s (0 = unlimited)")
    a = p.parse_args()
    BUCKET.rate = a.mbps * 1e6
    os.chdir(a.dir)
    ThreadingHTTPServer(("127.0.0.1", a.port), Handler).serve_forever()


if __name__ == "__main__":
    main()
