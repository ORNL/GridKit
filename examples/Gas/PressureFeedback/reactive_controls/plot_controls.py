"""Plot full controller signal families for the sustained-demand diagnostic."""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from plot import chart, groups, textcolor, titlefont

base=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parent
name=base.name
out=base/'figures'
out.mkdir(exist_ok=True)
spec=json.loads((base/(name+'.solver.json')).read_text())
with (base/(name+'.csv')).open() as f:
    header=next(csv.reader(f))[1:]
    data=np.loadtxt(f,delimiter=',')
t=data[:,0]
assert t[-1]==spec['tmax'] and np.isfinite(data).all()
channels={
    'voltage':('Bus_','_Vm',1,6717),
    'qext':('Repca_','_qext',100,146),
    'iqcmd':('Reecb_','_iqcmd',1,160),
    'qconv':('Regca_','_q',100,167),
}
groups.update({'qext':('Plant reactive command','Δ command (Mvar)',.01,'#875a30'),
               'iqcmd':('Converter reactive-current command','Δ current (p.u., system base)',.00001,'#087867'),
               'qconv':('Converter reactive power','Δ reactive power (Mvar)',.01,'#216883')})
stats={}
for k,(prefix,suffix,scale,count) in channels.items():
    ix=[i for i,h in enumerate(header) if h.startswith(prefix) and h.endswith(suffix)]
    assert len(ix)==count
    a=(data[:,np.array(ix)+1]-data[0,np.array(ix)+1]).T*scale
    labels=[header[i][len(prefix):-len(suffix)] for i in ix]
    stats[k]=chart(out/(k+'.png'),k,t,a,labels,spec)
    stats[k]['windows']={}
    for lo,hi in [(10,60),(60,120),(120,180),(180,240),(240,300)]:
        sel=(t>=lo)&(t<=hi)
        swings=np.ptp(a[:,sel],axis=1)
        idx=np.argmax(swings)
        stats[k]['windows'][str(lo)+'-'+str(hi)]=dict(signal=labels[idx],peak_to_peak=float(swings[idx]))
    stats[k]['top5']=[dict(signal=labels[i],excursion=float(np.max(abs(a[i])))) for i in np.argsort(np.max(abs(a),axis=1))[-5:][::-1]]
    if k=='voltage':
        v=a[labels.index('MOBEETIE 1 2')];u,ux=np.unique(t,return_index=True);v=v[ux];late=u>=180
        samples=v[late];freq=np.fft.rfftfreq(len(samples),d=spec['dt_monitor'])
        amp=abs(np.fft.rfft((samples-samples.mean())*np.hanning(len(samples))))
        stats[k]['mobeetie_dominant_Hz']=float(freq[1+np.argmax(amp[1:])])
assert len(header)==sum(entry[-1] for entry in channels.values())
page=Image.new('RGB',(2080,116+806+50),'white');d=ImageDraw.Draw(page)
d.text((64,16),'Mobeetie reactive command disconnected' if name=='mobeetie_loop_test' else 'Sustained gas demand · regional voltage response',font=titlefont(34,True),fill=textcolor)
d.text((65,69),'Bus 1: +80 kg/s demand at 2 s, held to 300 s. Full Texas7k network and controller fleet.',font=titlefont(21),fill='#465f6b')
for i,k in enumerate(channels):
    with Image.open(out/(k+'.png')) as im:page.paste(im,(1040*(i%2),116+403*(i//2)))
d.text((65,page.height-40),'Changes use the initial operating point. Each panel overlays every channel of its type.',font=titlefont(20),fill='#465f6b')
page.save(out/'overview.png',optimize=True)
(out/'metrics.json').write_text(json.dumps(stats,indent=2)+'\n')
