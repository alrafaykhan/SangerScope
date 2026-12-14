"""Stop SangerScope when its last browser tab has been closed.

Started with `sangerscope app --exit-when-closed` (what the desktop shortcuts
do), the program watches the browser tabs connected to it. Once a tab has
connected, and later no tab has been connected for GRACE seconds, the program
ends by itself. The pause means that refreshing the page, or a short loss of
the connection, does not stop it. If no browser connects within FIRST_WAIT
seconds of the start, it also ends, so that no invisible program is left
running. (The watcher starts with the first page shown, so the starting program checks for that: see
`first_page_guard`.)
"""

from __future__ import annotations

import os
import threading
import time

GRACE = int(os.environ.get("SANGERSCOPE_CLOSE_GRACE", "60"))
FIRST_WAIT = int(os.environ.get("SANGERSCOPE_FIRST_WAIT", "600"))
ENV = "SANGERSCOPE_EXIT_WHEN_CLOSED"

_started = False
_lock = threading.Lock()


def _open_tabs() -> int | None:
    """Number of browser tabs connected to this program, or None when it cannot be told."""
    try:
        from streamlit.runtime import Runtime

        return Runtime.instance()._session_mgr.num_active_sessions()
    except Exception:
        return None


def _watch(grace: int, first_wait: int, poll: float) -> None:
    started = time.time()
    seen = False
    empty_since = None
    while True:
        time.sleep(poll)
        tabs = _open_tabs()
        if tabs is None:  # this version of Streamlit does not tell: keep running
            continue
        now = time.time()
        if tabs > 0:
            seen = True
            empty_since = None
            continue
        if not seen:
            if now - started > first_wait:
                os._exit(0)
            continue
        empty_since = empty_since or now
        if now - empty_since >= grace:
            os._exit(0)


def start_if_requested(poll: float = 2.0) -> None:
    """Start the watcher once per program, when SANGERSCOPE_EXIT_WHEN_CLOSED=1."""
    global _started
    if os.environ.get(ENV) != "1":
        return
    with _lock:
        if _started:
            return
        _started = True
    marker = os.environ.get("SANGERSCOPE_LIFETIME_MARKER")
    if marker:  # tells the starting program that a browser page has connected
        try:
            open(marker, "w").close()
        except OSError:
            pass
    threading.Thread(target=_watch, args=(GRACE, FIRST_WAIT, poll), daemon=True, name="sangerscope-lifetime").start()


def first_page_guard(process, marker: str, first_wait: int = FIRST_WAIT) -> None:
    """In the starting program: end the server if no browser page has been shown within `first_wait` seconds."""
    def guard() -> None:
        deadline = time.time() + first_wait
        while time.time() < deadline:
            if os.path.exists(marker) or process.poll() is not None:
                return
            time.sleep(1)
        if not os.path.exists(marker) and process.poll() is None:
            process.terminate()

    threading.Thread(target=guard, daemon=True, name="sangerscope-first-page").start()
