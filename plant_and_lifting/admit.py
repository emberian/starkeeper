"""Start a MESA case within an existing capped Linux swarm.slice.

STELLAR_ADMISSION_DIR points all three experiments to a shared reservation
directory. Demand is the remaining expected growth of each admitted process,
relative to anonymous memory already charged to its cgroup. Successful
admission execs the command in place, so the case's PID file remains valid.
"""
import fcntl
import json
import os
from pathlib import Path
import sys
import time

GIB = 1024**3
CGROOT = Path('/sys/fs/cgroup')


def scope_of(pid):
    for line in Path(f'/proc/{pid}/cgroup').read_text().splitlines():
        hierarchy, _, path = line.split(':', 2)
        if hierarchy == '0':
            return CGROOT / path.lstrip('/')
    raise RuntimeError('A unified cgroup v2 hierarchy is required')


def pid_identity(pid):
    stat = Path(f'/proc/{pid}/stat').read_text().rsplit(')', 1)[1].split()
    return stat[19] if stat[0] != 'Z' else None


def anon_rss(pid):
    for line in Path(f'/proc/{pid}/status').read_text().splitlines():
        if line.startswith('RssAnon:'):
            return int(line.split()[1]) * 1024
    return 0


def live(entries):
    for entry in entries:
        try:
            pid = entry['pid']
            if pid_identity(pid) == entry['start']:
                yield entry, max(0, entry['peak'] - anon_rss(pid))
        except (FileNotFoundError, ProcessLookupError):
            pass


def fits(group, demand):
    limit = (group / 'memory.max').read_text().strip()
    if limit == 'max':
        return True
    memory = dict(row.split() for row in (group / 'memory.stat').read_text().splitlines())
    # Clean page cache can be reclaimed. Leave half a GiB for changes between
    # samples, dirty pages and work arriving from outside this experiment.
    charge = sum(int(memory.get(k, 0)) for k in ('anon', 'kernel', 'shmem', 'file_dirty', 'file_writeback'))
    return charge + demand + GIB // 2 < int(limit)


def main():
    if len(sys.argv) < 2:
        sys.exit('usage: admit.py EXECUTABLE [ARG ...]')
    pool = Path(os.environ['STELLAR_ADMISSION_DIR'])
    pool.mkdir(exist_ok=True, parents=True)
    pid = os.getpid()
    scope = scope_of(pid)
    groups = []
    for parent in (scope, *scope.parents):
        groups.append(parent)
        if parent.name == 'swarm.slice':
            break
    else:
        raise RuntimeError('Run this launcher inside swarm-build')
    peak = int(float(os.environ.get('STELLAR_PEAK_GIB', '4')) * GIB)
    if peak <= 0:
        raise ValueError('STELLAR_PEAK_GIB must be positive')
    start = pid_identity(pid)
    ledger = pool / 'reservations.json'
    while True:
        with (pool / 'admission.lock').open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            active = list(live(json.loads(ledger.read_text()) if ledger.exists() else []))
            if all(fits(group, peak + sum(growth for e, growth in active
                                         if Path(e['scope']).is_relative_to(group))) for group in groups):
                entries = [entry for entry, _ in active]
                entries.append(dict(pid=pid, start=start, scope=str(scope), peak=peak))
                pending = ledger.with_suffix('.new')
                pending.write_text(json.dumps(entries))
                pending.replace(ledger)
                break
        time.sleep(5)
    os.execvp(sys.argv[1], sys.argv[1:])


if __name__ == '__main__':
    main()
