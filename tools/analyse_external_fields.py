#!/usr/bin/env python3
"""Rank peer external-field timers from native timing.dat; no timing.json."""
from pathlib import Path
import argparse
import math
import re
import pandas as pd

# Rows within each group are peers. Groups overlap and must not be summed.
GROUPS = {
    'passes': ['Ext field pass', 'Ext monitor pass', 'Ext source loss'],
    'traversal': ['Ext bounds', 'Ext candidates', 'Ext path query', 'Ext candidate order',
                  'Ext frame setup', 'Ext frame to local', 'Ext element apply', 'Ext frame to bunch'],
    'candidate_children': ['Ext candidate alloc', 'Ext candidate scan', 'Ext candidate copy',
                           'Ext candidate host'],
    'ffa_classes': ['Ext FFA zero', 'Ext FFA nonzero'],
    'ffa_children': ['Ext FFA alloc', 'Ext FFA coordinates', 'Ext FFA phi copy',
                     'Ext FFA fringe', 'Ext FFA field', 'Ext FFA release'],
}


def read_timing(path):
    rows = {}
    for line in Path(path).read_text().splitlines():
        match = re.match(r'^(.*?)\.+\s+(\d+)\s+(.+)$', line.strip())
        if not match:
            continue
        values = [float(x) for x in match[3].split()]
        if len(values) == 1:  # Wall tot is followed by the Wall max/min/avg table.
            continue
        if len(values) != 3 or not all(math.isfinite(v) and v >= 0 for v in values):
            raise ValueError('Invalid native timer row: ' + line)
        rows[match[1].strip()] = dict(ranks=int(match[2]), wall_max_s=values[0],
                                     wall_min_s=values[1], wall_avg_s=values[2])
    if not any(name.startswith('Ext ') for name in rows):
        raise ValueError('No external-field stages; run with OPALX_PROFILE_EXTERNAL_FIELDS=1')
    expected = {name for names in GROUPS.values() for name in names}
    missing = expected - rows.keys()
    if missing:
        raise ValueError('Incomplete external-field timer table: ' + ', '.join(sorted(missing)))
    if len({rows[name]['ranks'] for name in expected}) != 1:
        raise ValueError('Inconsistent MPI rank counts')
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('timing', type=Path)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    timers = read_timing(args.timing)
    args.out.mkdir(parents=True, exist_ok=True)
    tables = []
    for group, names in GROUPS.items():
        frame = pd.DataFrame([dict(group=group, timer=name, **timers[name]) for name in names])
        frame = frame.sort_values('wall_max_s', ascending=False, kind='stable').reset_index(drop=True)
        frame.insert(1, 'rank_within_group', frame.index + 1)
        tables.append(frame)
        print('\n' + group + ':\n' + frame[['timer', 'wall_max_s', 'wall_avg_s']].to_string(index=False))
    pd.concat(tables, ignore_index=True).to_csv(args.out / 'external-cost-ranking.csv', index=False)
    (args.out / 'README.txt').write_text(
        'Source: ' + str(args.timing.resolve()) + '\n'
        'Completed-device wall seconds, sorted within peer groups by rank maximum.\n'
        'Groups overlap: passes contain traversal; element apply contains FFA classes/children.\n'
        'FFA zero/nonzero are inclusive classes; do not add them to FFA children.\n'
        'Traversals include both field and monitor passes; aperture traversal is excluded.\n'
        'Independent rank maxima need not add to the parent maximum. Prefer one rank for a partition.\n'
        'Fences add synchronization overhead; these are profiling-run costs, not clean speedups.\n')


if __name__ == '__main__':
    main()
