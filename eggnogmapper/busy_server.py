"""Open URLs on the eggNOG data server, waiting while it is busy.

The server allows a few simultaneous downloads and answers 429 to the rest.
"""

import time
from urllib.error import HTTPError
from urllib.request import urlopen

from .utils import colorify

BUSY_STATUS = (429, 503)
WAIT_FIRST = 30  # seconds before the first retry; doubles each time
WAIT_LONGEST = 300
WAIT_TOTAL = 6 * 3600


def open_when_free(req):
    """Open a request, waiting for a free slot while the server is busy.

    Args:
        req: The ``Request`` to open.

    Returns:
        The open HTTP response.

    Raises:
        HTTPError: On any other HTTP error, or when the server is still busy
            after ``WAIT_TOTAL`` seconds.
    """
    wait = WAIT_FIRST
    waited = 0
    while True:
        try:
            return urlopen(req)
        except HTTPError as exc:
            if exc.code not in BUSY_STATUS or waited >= WAIT_TOTAL:
                raise
            exc.close()
        print(colorify(f"  the server is busy; trying again in {wait} s "
                       "(Ctrl-C to stop)", "yellow"), flush=True)
        time.sleep(wait)
        waited += wait
        wait = min(wait * 2, WAIT_LONGEST)
