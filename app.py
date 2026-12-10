"""
Total HED-all — HLA Evolutionary Divergence calculator.

Run with:  python app.py
then open the address it prints in a web browser.
"""

import secrets
import socket
import sys

from flask import Flask
from waitress import create_server

from hed import hed_bp

HOST = "127.0.0.1"  # reachable from this computer only
PORT = 5050

app = Flask(__name__)
app.config["SECRET_KEY"] = secrets.token_hex(32)
app.config["MAX_CONTENT_LENGTH"] = 16 * 1024 * 1024  # 16 MB max upload
app.register_blueprint(hed_bp)


def port_in_use():
    # Checked explicitly because Windows lets two programs share a port.
    with socket.socket() as s:
        s.settimeout(1)
        return s.connect_ex((HOST, PORT)) == 0


def main():
    if port_in_use():
        sys.exit(
            f"Port {PORT} is already in use. Total HED-all may already be running "
            f"at http://{HOST}:{PORT} - if it is not, change PORT in app.py."
        )
    try:
        server = create_server(app, host=HOST, port=PORT, threads=8)
    except OSError as e:
        sys.exit(f"Could not start on port {PORT}: {e}. Try changing PORT in app.py.")
    print(f"Total HED-all is running at http://{HOST}:{PORT}", flush=True)
    print("Press Ctrl+C to stop.", flush=True)
    server.run()


if __name__ == "__main__":
    main()
