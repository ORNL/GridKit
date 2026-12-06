"""Compare native channels on common sample times; use post-event samples at duplicates."""
import csv
from pathlib import Path

import numpy as np

root = Path(__file__).resolve().parent

pairs = [('pulse', 'pulse_long', 60), ('balanced', 'balanced_long', 60),
         ('fault', 'fault_long', 15)]


def window(name, stop):
    fpath=root/name/(Path(name).name+'.csv')
    with fpath.open() as f:
        header = next(csv.reader([f.readline()]))
        values = {}
        for line in f:
            t = round(float(line.split(',',1)[0]), 8)
            if t > stop:
                break
            row = np.fromstring(line,sep=',')
            if row.size != len(header):
                raise ValueError(f'Incomplete sample for {name} at {t}')
            values[t] = row[1:]
    assert stop-max(values) <= 1.0
    return header[1:], values


def compare(a,b,stop):
    ha,x=window(a,stop);hb,y=window(b,stop)
    assert ha==hb
    ts=sorted(x.keys() & y.keys())
    assert ts[0]==0 and stop-ts[-1]<=1.0
    ref=np.stack([x[t] for t in ts])
    delta=np.stack([y[t] for t in ts])-ref
    ref-=ref[0].copy()
    for key,unit,scale in [('p','kPa',.001),('q','kg/s',1),('valve','pu',1),
                           ('pmech','MW',100),('omega','mHz',60000),
                           ('Vm','pu',1),('linepack','kg',1)]:
        mask=np.array([s.endswith('_'+key) for s in ha])
        diff=np.abs(delta[:,mask])*scale
        ix=np.unravel_index(diff.argmax(),diff.shape)
        yield [a,b,ts[-1],len(ts),key,unit,np.max(np.abs(ref[:,mask]))*scale,diff[ix],ts[ix[0]],np.array(ha)[mask][ix[1]]]


if __name__=='__main__':
    with (root/'solver_comparison.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['reference','extended','window_s','matched_times','family','unit','reference_max_change','max_difference','difference_time_s','difference_signal'])
        for args in pairs:w.writerows(compare(*args))
