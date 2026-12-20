"""Share additional calculation slots while reserving the existing full jobs."""

from contextlib import contextmanager
import fcntl
import json
from pathlib import Path
import time

ROOT = Path(__file__).resolve().parents[1]


def capacity():
    old = ROOT/'runs/incoming-photon-next-bound-derivative-completion-v2/ig300/execution.json'
    if old.exists() and json.loads(old.read_text())['status'] not in ('terminal_success', 'terminal_failure'):
        return 1
    stages = [ROOT/'runs/incoming-photon-full-family-bare-solution-v1/f300/execution.json',
              ROOT/'runs/incoming-photon-complete-quark-ordinary-contacts-v1/execution.json']
    if all(p.exists() and json.loads(p.read_text())['status'] in ('terminal_success', 'terminal_failure') for p in stages):
        return 3
    return 2


@contextmanager
def continuation_slot():
    base = ROOT/'runs/incoming-photon-continuation-slots-v1'
    base.mkdir(parents=True, exist_ok=True)
    files = [(base/('slot-'+str(i)+'.lock')).open('a+') for i in range(3)]
    chosen = None
    try:
        while chosen is None:
            for file in files[:capacity()]:
                try:
                    fcntl.flock(file.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
                except BlockingIOError:
                    continue
                chosen = file
                break
            if chosen is None:
                time.sleep(0.25)
        yield
    finally:
        if chosen is not None:
            fcntl.flock(chosen.fileno(), fcntl.LOCK_UN)
        for file in files:
            file.close()
