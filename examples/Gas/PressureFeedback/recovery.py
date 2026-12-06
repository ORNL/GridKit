"""Compare the peak and final ten seconds after a disturbance is removed."""
import csv
import json
import sys
from pathlib import Path

import numpy as np

from plot import load, root, runs

names = ['pulse', 'surplus', 'balanced', 'transfer', 'two_pulses', 'reclose', 'fault', 'fault_recovery', 'compound', 'pulse_long', 'balanced_long', 'fault_long']
if __name__ == "__main__":
    rows = []
    for name in sys.argv[1:] or names:
        t, signals, labels, _ = load(name)
        quantities = {}
        with (root/'models'/'coupled.calibration.csv').open() as f:
            machines = list(csv.DictReader(f))
        for bus in (1, 3):
            ids = {m['governor'] for m in machines if int(m['gas_bus']) == bus}
            loads = {m['load'] for m in machines if int(m['gas_bus']) == bus}
            quantities[f'bus {bus} pressure (kPa)'] = signals['pressure'][labels['pressure'].index(f'Electric Load {bus}')]
            quantities[f'bus {bus} combined shaft power (MW)'] = signals['shaft'][[g in ids for g in labels['shaft']]].sum(axis=0)
            quantities[f'bus {bus} combined gas withdrawal (kg/s)'] = signals['fuel'][[g in loads for g in labels['fuel']]].sum(axis=0)
        for key, unit in [('frequency','mHz'),('voltage','pu')]:
            quantities[f'grid max absolute {key} deviation ({unit})'] = abs(signals[key]).max(axis=0)
        for quantity, v in quantities.items():
            p = abs(v).argmax()
            rows.append([name, quantity, t[p], v[p], t[-1], v[-1], np.max(abs(v[t >= t[-1] - 10]))])
    with (root/'recovery.csv').open('w') as f:
        writer = csv.writer(f)
        writer.writerow(['scenario','change_from_initial','time_of_peak_s','signed_peak','end_time_s','final_change','max_abs_change_last_10s'])
        writer.writerows(rows)
