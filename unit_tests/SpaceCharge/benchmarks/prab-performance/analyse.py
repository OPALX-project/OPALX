#!/usr/bin/env python3
"""Read the archived checkpoint tables without accessing LUMI or build trees."""
from pathlib import Path
import pandas as pd


def main():
    root = Path(__file__).resolve().parent
    history = pd.read_csv(root / 'history.csv')
    print(history.to_string(index=False))
    timers = pd.read_csv(root / 'timing-extra-profiling-off.csv').set_index('timer')
    current = float(timers.loc['mainTimer', 's_per_nominal_turn'])
    baseline = 1061.55910695273
    print(f'\nMatched one-GPU checkpoints: {baseline:.3f} -> {current:.3f} s/turn')
    print(f'Speedup: {baseline/current:.6f}x; runtime reduction: {100*(1-current/baseline):.3f}%')
    print('\nCurrent completed-work profile (different instrumentation):')
    print(pd.read_csv(root / 'current-distribution.csv').to_string(index=False))
    print('\nRecorded validation launches:')
    validation = pd.read_csv(root / 'validation.csv')
    assert validation.status.eq('PASS').all()
    print(validation.groupby(['backend', 'status']).size().to_string())


if __name__ == '__main__':
    main()
