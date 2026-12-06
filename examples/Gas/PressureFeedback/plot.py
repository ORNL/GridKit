"""Validate the native wide CSVs and plot every channel in each monitored family."""
import csv, json, os, re, sys
from pathlib import Path
from collections import defaultdict
root=Path(__file__).resolve().parent
os.environ.setdefault("MPLCONFIGDIR", str(Path(os.environ.get("TMPDIR", "/tmp")) / "gridkit-matplotlib"))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgb
from matplotlib.ticker import MaxNLocator, ScalarFormatter
from PIL import Image, ImageDraw, ImageFont

runs={s["name"]:s for s in json.loads((root/"runs.json").read_text())}
comparisons={"hold_effect":("hold","hold_open","Effect of pressure feedback · sustained demand"),
             "margin_effect":("hold","hold_wide","Effect of regulator margin · sustained demand"),
             "fault_effect":("fault","fault_open","Effect of pressure feedback · electrical fault")}
groups={
 "pressure":("Gas-bus pressure","Δ pressure (kPa)",.01,"#216883"),
 "factor":("Fuel delivery per valve position","Δ pressure factor (percentage points)",.0001,"#236e6e"),
 "fuel":("Turbine gas withdrawal","Δ withdrawal (kg/s)",.0002,"#087867"),
 "stroke":("GGOV1 valve stroke","Δ stroke (p.u.)",.00001,"#4f6993"),
 "shaft":("Governor mechanical power","Δ shaft power (MW)",.005,"#8c443a"),
 "frequency":("Synchronous-machine rotor frequency","Δ rotor frequency (mHz)",.001,"#875a30"),
 "voltage":("Bus voltage magnitude","Δ voltage (p.u.)",.00001,"#66588c"),
 "linepack":("Pipeline linepack","Δ stored gas (kg)",.05,"#557143")}
tail_views = {"pulse_tail": "pulse_long", "balanced_tail": "balanced_long", "fault_tail": "fault_long", "staggered_tail": "staggered"}

def viewdir(name):
    if name in tail_views:
        return root/tail_views[name]/"recovery"/"figures"
    if name == "fault_zoom":
        return root/"fault"/"clearing"/"figures"
    if name in comparisons:
        return root/"comparisons"/name/"figures"
    return root/name/"figures"
textcolor="#192e39"; gridcolor="#dde4e7"

def load(name):
 spec=runs[name]; case=json.loads((root/"models"/(spec["case"]+".case.json")).read_bytes())
 with (root/name/(name+".csv")).open() as f:
    header=next(csv.reader(f)); raw=np.loadtxt(f,delimiter=",",ndmin=2)
 cols={c:i for i,c in enumerate(header)}
 t=raw[:,0]
 if (len(cols)!=len(header) or raw.shape[1]!=len(header) or
     not np.isfinite(raw).all() or abs(t[0])>1e-10 or abs(t[-1]-spec["tmax"])>1e-8 or np.min(np.diff(t)) < -1e-9):
    raise ValueError(f"{name}: incomplete or nonfinite native CSV")
 arr={}; labels={}; used={0}; devices=case["devices"]; buses=case["buses"]
 def subset(key, entries, names, scale):
    ix=[cols[n] for n in names]; used.update(ix)
    values=raw[:,ix].T
    arr[key]=(values-values[:,:1])*scale
    labels[key]=entries
    return values
 gb=[b for b in buses if b["class"] in ("GasBus","GasBusInfinite")]
 eb=[b for b in buses if b["class"]=="Bus"]
 gov=[d for d in devices if d["class"] in ("Ggov1","Tgov1","Hygov")]
 gg=[d for d in gov if d["class"]=="Ggov1"]
 ld=[d for d in devices if d["class"]=="GasLoad"]
 syn=[d for d in devices if d["class"] in ("Genrou","Gensal")]
 pipes=[d for d in devices if d["class"]=="GasBranch"]
 def dev(key,ds,ending,scale):
    return subset(key,[d["id"] for d in ds],[f'{d["class"]}_{d["id"]}_{ending}' for d in ds],scale)
 p=subset("pressure",[b["name"] for b in gb],["GasBus_"+b["name"]+"_p" for b in gb],.001)
 v=subset("voltage",[b["name"] for b in eb],["Bus_"+b["name"]+"_Vm" for b in eb],1.)
 flow=-dev("fuel",ld,"q",-1.)
 stroke=dev("stroke",gg,"valve",1.)
 shaft=dev("shaft",gov,"pmech",case["params"]["va_base"]/1e6)
 omega=dev("frequency",syn,"omega",case["params"]["freq_base"]*1000.)
 dev("linepack",pipes,"linepack",1.)
 assert used==set(range(len(header))) and len(used)==13381
 pi={b["number"]:i for i,b in enumerate(gb)}
 gname={d["id"]:i for i,d in enumerate(gg)}
 mi={d["ports"]["pmech"]:i for i,d in enumerate(syn) if "pmech" in d["ports"]}
 mechidx={d["ports"]["pmech"]:i for i,d in enumerate(gov)}
 g_by_sig={d["ports"].get("qfuel"):d for d in gg}
 h=[]; which=[]; residual=0
 for i,d in enumerate(ld):
    bus=d["ports"]["bus"]
    g=g_by_sig[d["ports"]["qfuel"]]; gp=g["params"]
    factor=np.ones_like(t) if "pgas" not in g["ports"] else 1.-np.logaddexp(0,240*(1-p[pi[bus]]/gp["Preg"]))/240
    expected=gp["Qbase"]*factor*stroke[gname[g["id"]]]*(1+gp["Flag"]*omega[mi[g["ports"]["pmech"]]])
    h.append(factor);which.append(g["id"])
    residual=max(residual,float(np.max(abs(expected-flow[i]))))
 h=np.asarray(h);arr["factor"]=(h-h[:,:1])*100;labels["factor"]=which
 with (root/"models"/"coupled.calibration.csv").open() as f: ref={r["load"]:float(r["withdrawal0_kg_s"]) for r in csv.DictReader(f)}
 initerr=max(abs(flow[i,0]-ref[d["id"]]) for i,d in enumerate(ld))
 assert initerr<1e-8
 metrics={"samples":len(t),"channels":len(header)-1,"initial_fuel_error_kg_s":float(initerr),"max_fuel_equation_error_kg_s":residual,
          "minimum_bus_voltage_pu":float(np.min(v)), "time_min_voltage":float(t[np.unravel_index(np.argmin(v),v.shape)[1]]),
          "minimum_h":float(np.min(h)),
          "p1_drop_kPa":float(-np.min(arr["pressure"][pi[1]])),"p3_drop_kPa":float(-np.min(arr["pressure"][pi[3]])),
          "p1_end_delta_kPa":float(arr["pressure"][pi[1],-1]),"p3_end_delta_kPa":float(arr["pressure"][pi[3],-1])}
 for node in [1,3]:
    ids=[i for i,d in enumerate(ld) if d["ports"]["bus"]==node]
    gindices=[mechidx[g_by_sig[d["ports"]["qfuel"]]["ports"]["pmech"]] for d in (ld[i] for i in ids)]
    for key,ids2 in [("shaft",gindices),("fuel",ids)]:
        z=arr[key][ids2].sum(axis=0)
        metrics[f"{key}_node{node}_min"]=float(z.min());metrics[f"{key}_node{node}_max"]=float(z.max())
        metrics[f"{key}_node{node}_final"]=float(z[-1])
 return t,arr,labels,metrics

def titlefont(size,bold=False):
 return ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans"+("-Bold" if bold else "")+".ttf",size)

def chart(path,key,t,x,labels,spec,comparison=False):
 title,unit,floor,color=groups[key]
 peak=np.max(np.abs(x),axis=1);order=np.argsort(peak,kind="stable");hi=order[-1]
 limit=max(float(peak[hi]),floor)
 # Every row is retained, including repeated governors at one delivery bus.
 points=np.empty((len(order),len(t),2),dtype=np.float32);points[:,:,0]=t;points[:,:,1]=x[order]
 tint=np.sqrt(peak[order]/limit).reshape(-1,1)
 colors=np.array(to_rgb("#c2cdd0"))*(1-tint)+np.array(to_rgb(color))*tint
 fig,ax=plt.subplots(figsize=(8.0,3.10),dpi=130)
 fig.subplots_adjust(left=.103,right=.978,top=.79,bottom=.21)
 ax.add_collection(LineCollection(points,colors=colors,linewidths=.60,alpha=.76),autolim=False)
 if peak[hi]>floor*.01:
    ax.plot(t,x[hi],color=color,lw=1.10,zorder=3)
 ax.axhline(0,color="#879ba2",lw=.45,zorder=0)
 for ev in spec["events"]:
    if t[0]<=ev["time"]<=t[-1]:
        ax.axvline(ev["time"],color="#8f6b43" if ev["type"]=="gas_injection" else "#ab5274",ls="--",lw=.75,alpha=.8,zorder=2)
 lo=min(float(x.min()),0);up=max(float(x.max()),0); span=max(up-lo,2*floor)
 if up-lo<2*floor: lo,up=-floor,floor
 ax.set_xlim(t[0],t[-1]);ax.set_ylim(lo-.06*span,up+.06*span)
 ax.yaxis.set_major_locator(MaxNLocator(5));ax.xaxis.set_major_locator(MaxNLocator(7))
 ax.tick_params(labelsize=8,colors="#405563",length=3)
 for side in ["top","right"]:ax.spines[side].set_visible(False)
 for side in ["bottom","left"]:ax.spines[side].set_color("#aebfc4")
 ax.grid(axis="y",color=gridcolor,lw=.6);ax.set_axisbelow(True)
 ax.set_xlabel("Time (s)",fontsize=9);ax.set_ylabel(("Difference in " if comparison else "")+unit,fontsize=9)
 fig.text(.103,.93,title,fontsize=14,fontweight="bold",color=textcolor)
 note=f"{len(labels):,} traces"
 if peak[hi]>floor*.01:note+=f"   ·   Largest excursion: {labels[hi]}"
 fig.text(.103,.855,note,fontsize=8.7,color="#536870")
 fig.savefig(path,facecolor="white");plt.close(fig)
 row,step=np.unravel_index(np.argmax(np.abs(x)),x.shape)
 return dict(traces=len(labels),signal=labels[row],time_s=float(t[step]),signed_peak=float(x[row,step]),
             min=float(x.min()),max=float(x.max()))

def gallery(name,title,sub,spec,t,a,labels,metrics,comparison=False):
 directory=viewdir(name);directory.mkdir(parents=True,exist_ok=True); stats={}
 for key in groups:
    if key in a:
        stats[key]=chart(directory/(key+".png"),key,t,a[key],labels[key],spec,comparison)
 W,H=1040,403;keys=[k for k in groups if k in a];page=Image.new("RGB",(2*W,116+4*H+47),"white");draw=ImageDraw.Draw(page)
 draw.text((64,16),title,font=titlefont(34,True),fill=textcolor)
 draw.text((65,69),sub,font=titlefont(21),fill="#465f6b")
 for i,key in enumerate(keys):
    with Image.open(directory/(key+".png")) as panel:page.paste(panel,(W*(i%2),116+H*(i//2)))
 draw.text((65,page.height-40),"All channels shown. Changes use each run’s initial operating point. Dashed lines mark events.",font=titlefont(20),fill="#465f6b")
 page.save(directory/"overview.png",optimize=True)
 metrics["families"]=stats;(directory/"metrics.json").write_text(json.dumps(metrics,indent=2)+"\n")
 print(name, "verified",len(t),"rows",len(stats),"families",flush=True)

def event_description(name,s):
 if name in ["hold","hold_open","hold_wide","hold_effect","margin_effect"]:return "Delivery bus 1: +80 kg/s demand at 2 s, held through 300 s."
 if name=="pulse_long":return "Bus 1: +80 kg/s demand at 2–32 s. Recovery through 600 s."
 if name=="balanced_long":return "Bus 1: 80 kg/s withdrawn at 2–12 s and supplied at 12–22 s. Recovery through 600 s."
 if name=="pulse":return "Delivery bus 1: +80 kg/s at 2 s, restored at 32 s."
 if name=="staggered":return "Bus 1: +80 kg/s at 2–362 s. Bus 3: +60 kg/s at 122–542 s. Recovery through 900 s."
 if name=="balanced":return "Bus 1: 80 kg/s withdrawn at 2–12 s, supplied at 12–22 s; initial injection then restored."
 if name=="surplus":return "Bus 1: +80 kg/s supply at 2–32 s. Initial injection restored through 90 s."
 if name=="transfer":return "At 2–22 s: +60 kg/s supply at bus 1 and +60 kg/s demand at bus 3. Net prescribed flow change is zero."
 if name=="reclose":return "Round Rock 4–Cedar Park 17: one parallel circuit opens at 4 s and recloses at 14 s."
 if name=="two_pulses":return "Bus 1: +80 kg/s at 2–22 s. Bus 3: +60 kg/s at 42–62 s. Recovery through 150 s."
 if name=="compound":return "Bus 1: +80 kg/s at 2–32 s. Cedar Park fault applied at 6 s and cleared at 6.15 s."
 if name=="quiet":return "No disturbance · coupled case · 900 s."
 return "Cedar Park three-phase bus fault at 6.00–6.15 s."

def main(name):
 if name in comparisons:
    first,second,title=comparisons[name];t,a,lab,m=load(first);u,b,lab2,_=load(second)
    assert t.shape==u.shape and np.allclose(t,u,rtol=0,atol=1e-9)
    for k in list(a):
        if k not in b:del a[k];continue
        assert lab[k]==lab2[k];a[k]-=b[k]
    gallery(name,title,f"{first} minus {second}   ·   "+event_description(name,runs[first]),runs[first],t,a,lab,{"first":first,"second":second},True)
 else:
    primary=tail_views.get(name, "fault" if name=="fault_zoom" else name)
    t,a,lab,m=load(primary);s=runs[primary];title=s["title"]
    if name in tail_views:
        start = max(s["events"][-1]["time"], s["tmax"] - 120)
        sel = t >= start - 1e-8
        t = t[sel]; a = {k:v[:,sel] for k,v in a.items()}
        title += " · late response"
        gallery(name,title,f"{t[0]:g}–{t[-1]:g} s · deviations from the original operating point",s,t,a,lab,m)
        return
    if name=="fault_zoom":
        sel=(t>=5.75-1e-8)&(t<=7.25+1e-8);t=t[sel];a={k:v[:,sel] for k,v in a.items()};title+=" · fault clearing detail"
    gallery(name,title,event_description(name,s),s,t,a,lab,m)
if __name__=="__main__":
 for name in sys.argv[1:] or list(runs)+list(comparisons)+["fault_zoom"]+list(tail_views):main(name)
