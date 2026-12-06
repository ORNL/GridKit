"""Build the gallery, figure book and extrema table from per-scenario plots."""
import csv
import html
import json
import sys
import textwrap

from plot import comparisons, event_description, groups, root, runs, viewdir, tail_views
from matplotlib.backends.backend_pdf import PdfPages
from PIL import Image
import matplotlib.pyplot as plt


def path(name):
    return viewdir(name).relative_to(root).as_posix()


def view(name):
    primary = comparisons[name][0] if name in comparisons else tail_views.get(name,'fault' if name == 'fault_zoom' else name)
    run = runs[primary]
    title = comparisons[name][2] if name in comparisons else run['title']
    if name in tail_views:
        title+=' · late response'
    if name == 'fault_zoom':
        title += ' · clearing detail'
    sources = comparisons[name][:2] if name in comparisons else (primary,)
    description = 'Last 120 s, measured from the initial operating point.' if name in tail_views else event_description(name, run)
    if name in comparisons:
        description += f' Channel differences are {sources[0]} minus {sources[1]}, relative to each initial point.'
    return dict(key=name, title=title, folder=path(name), sources=sources, description=description,
                metrics=json.loads((viewdir(name)/'metrics.json').read_text()))


def early_loss(name, time=4):
    with (root/name/(name+'.csv')).open() as f:
        reader = csv.reader(f)
        header = next(reader)
        ix = [header.index('Ggov1_'+gid+'_pmech') for gid in ['111180_1_ggov1', '111181_1_ggov1']]
        first = next(reader)
        for row in reader:
            if abs(float(row[0])-time) < 1e-8:
                return sum(float(first[i])-float(row[i]) for i in ix)*100
    raise ValueError(f'Missing {time} s output in {name}')


if __name__ == '__main__':
    partial = '--partial' in sys.argv
    order = ['balanced_long','balanced_tail','pulse_long','pulse_tail','fault_long','fault_tail','balanced','pulse','surplus','transfer','two_pulses','reclose','hold','hold_open',
             'hold_wide','hold_effect','margin_effect','staggered','staggered_tail','compound','fault','fault_recovery','fault_zoom',
             'fault_open','fault_effect','quiet']
    order = [n for n in order if n in runs or n in comparisons or n=='fault_zoom' or n in tail_views]
    if partial:
        order = [n for n in order if (viewdir(n)/'metrics.json').exists()]
    views = [view(n) for n in order]
    m = {v['key']:v['metrics'] for v in views}
    field = 'shaft_node1_min'
    findings = []
    if 'pulse' in m:
        q=m['pulse']
        findings.append(f"At bus 1, the 30 s withdrawal pulse lowered pressure by {q['p1_drop_kPa']:.2f} kPa. Its two turbines lost {abs(q[field]):.2f} MW combined.")
    if all(n in m for n in ['hold','hold_wide','hold_open']):
        a,b,c=map(early_loss,['hold','hold_wide','hold_open'])
        findings.append(f"Two seconds into the sustained withdrawal, the bus 1 turbines lost {a:.2f} MW at the close regulator setting, {b:.4f} MW at the wider setting, and {abs(c):.2g} MW with pressure feedback disconnected.")
    if 'pulse_long' in m:
        q=m['pulse_long'];findings.append(f"At 600 s after the 30 s demand-pulse scenario began, bus 1 pressure was {q['p1_end_delta_kPa']:+.2f} kPa from its starting value and combined shaft power was {q['shaft_node1_final']:+.2f} MW from dispatch.")
    if 'surplus' in m:
        q=m['surplus'];findings.append(f"For the equal-sized supply pulse, the two bus 1 turbines gained at most {q['shaft_node1_max']:.2f} MW. The pressure rebound after supply was restored took them {abs(q['shaft_node1_min']):.2f} MW below dispatch.")
    if (root/'recovery.csv').exists():
        with (root/'recovery.csv').open() as f:rec={(r['scenario'],r['change_from_initial']):r for r in csv.DictReader(f)}
        for n,label,key,unit in [('balanced_long','After the withdrawal and replenishment','bus 1 combined shaft power (MW)','MW'),('reclose','For the line opening and reclosing','grid max absolute frequency deviation (mHz)','mHz')]:
            if (n,key) in rec:
                r=rec[n,key]; findings.append(f"{label}, the peak excursion was {abs(float(r['signed_peak'])):.2f} {unit}. Across the last 10 s of the {r['end_time_s'].split('.')[0]} s run, the maximum remaining departure was {float(r['max_abs_change_last_10s']):.3f} {unit} ({key.split(' (')[0]}).")
    with (root/'extrema.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['view','family','unit','channels','largest_excursion_channel','time_s','signed_peak','minimum','maximum'])
        for v in views:
            for k,q in v['metrics']['families'].items():
                w.writerow([v['key'],k,groups[k][1],q['traces'],q['signal'],q['time_s'],q['signed_peak'],q['min'],q['max']])
    links = '[Plot viewer](index.html) · [Figure book](Texas7k-pressure.pdf) · [Signal extrema](extrema.csv) · [Post-event recovery](recovery.csv) · [Solver comparison](solver_comparison.csv)'
    if partial and not (root/'Texas7k-pressure.pdf').exists(): links=links.replace(' · [Figure book](Texas7k-pressure.pdf)','')
    if partial and not (root/'recovery.csv').exists(): links=links.replace(' · [Post-event recovery](recovery.csv)','')
    lines=['# Texas7k gas pressure feedback','',links,'']+['- '+s for s in findings]
    lines+=['','## Scenarios','','| Scenario | Duration | Sampling | Solver settings | All signal families |','|---|---:|---:|---|---|']
    for name,r in runs.items():
        plot=f'[Figure]({path(name)}/overview.png)' if name in m else 'Running'
        lines.append(f"| {r['title']} | {r['tmax']:g} s | {r['dt']:g} s | [{name}.solver.json]({name}/{name}.solver.json) | {plot} |")
    lines+=['','## Comparisons and time windows','']+[f"- [{v['title']}]({v['folder']}/overview.png)" for v in views if v['key'] in comparisons or v['key']=='fault_zoom' or v['key'] in tail_views]
    lines+=['','## Late voltage and pressure oscillations','','[Diagnosis and proposed fixes](diagnosis.md) · [Controller signals](reactive_controls/figures/overview.png) · [Single-loop test](mobeetie_loop_test/figures/overview.png) · [Direct canonical-case check](canonical_check/canonical_check.solver.json).','','## Model and measurement','',
        'The nominal [study input](models/coupled.case.json) adds the all-channel monitors to the [combined Texas7k case](../../../cases/PhasorDynamics/Texas7k/Texas7k.case.json). All scenarios use the [Texas7k state](../../../cases/PhasorDynamics/Texas7k/Texas7k.state.json). Each of 418 turbine withdrawals was matched to the native initial dispatch with $Q_{base}=q_0/(W_{fnl}+P_{m0}/(T_{rate}K_{turb}))$, using MW for power and turbine rating. One pressure signal per delivery bus supplies the linked governors. The shared inputs can be regenerated with `python3 examples/Gas/PressureFeedback/models/prepare.py`. [Calibration table](models/coupled.calibration.csv) · [Source hashes](models/source.json).','',
        'The regulator setpoints are synthetic. The close and wide settings use 99.5% and 95% of initial absolute gas pressure. The smooth minimum gives initial delivery factors of 0.998909 and approximately 1, respectively. Each governor’s initial valve stroke is trimmed to deliver the same initial shaft power and fuel. The open control uses actual fuel with pressure disconnected.','',
        'Each family figure overlays all its channels. Pressure factors are reconstructed at the 418 fuel ports. The other 13,380 signals are native monitors. Changes use each run’s initial value. Pressure is in kPa, fuel use in kg/s, shaft power in MW, rotor frequency in mHz and linepack in kg. Matched difference plots subtract changes on identical sample grids. Peaks and the last-ten-second recovery statistics use the recorded samples.','',
        'The paired 15 s Cedar Park fault cases use identical solver settings at the example’s relative tolerance of 1e-3. Tighter feedback-off trials encountered very small steps after clearing.','',
        'The ten-minute gas replays use a 0.1 s BDF2 step. A 0.05 s step check through 200 s changed the recorded pressures by at most 1.00 kPa for the demand pulse and 2.12 kPa for withdrawal/replenishment. The 900 s two-site case uses 0.05 s BDF2. Its 0.1 s repeat ended within 0.10 kPa at both perturbed delivery buses. The 300 s fault uses adaptive IDA (rtol 1e-3, atol 1e-8, BDF order at most two). The fine event windows preserve peaks between the coarser long-run samples.','',
        '## Reproduce','','Run a solver in its scenario folder so the native CSV lands beside it. From the repository root:','','```sh','python3 examples/Gas/PressureFeedback/models/prepare.py','(cd examples/Gas/PressureFeedback/balanced && ../../../../build/application/PhasorDynamics/DynamicSimulation balanced.solver.json)','python3 examples/Gas/PressureFeedback/plot.py balanced','```','','After running all scenarios, use `plot.py` without arguments, followed by `recovery.py`, `compare_solver.py` and `report.py` to regenerate the tables and figure book.']
    (root/'README.md').write_text('\n'.join(lines)+'\n')
    if not partial:
        with PdfPages(root/'Texas7k-pressure.pdf') as pdf:
            fig=plt.figure(figsize=(11.7,9.7));fig.text(.075,.91,'Texas7k | Gas pressure and turbine response',size=21,weight='bold',color='#183a46')
            fig.text(.075,.85,f'{len(runs)} scenarios + 2 controller diagnostics   /   418 fuel withdrawals   /   108 delivery buses',size=13,color='#396f78')
            y=.76
            for item in findings: fig.text(.075,y,'\n'.join(textwrap.wrap(item,98)),va='top',size=11,linespacing=1.4);y-=min(.12,.68/len(findings))
            fig.text(.075,.045,'Synthetic regulator setpoints. Figures show changes from initial dispatch. Each panel includes all channels of its type.',size=10)
            pdf.savefig(fig);plt.close(fig)
            for v in views:
                with Image.open(root/v['folder']/'overview.png') as im:
                    fig=plt.figure(figsize=(12,12*im.height/im.width));ax=fig.add_axes([0,0,1,1]);ax.imshow(im);ax.set_axis_off();pdf.savefig(fig,dpi=170);plt.close(fig)
            for n in ['reactive_controls','mobeetie_loop_test']:
                with Image.open(root/n/'figures/overview.png') as im:
                    fig=plt.figure(figsize=(12,12*im.height/im.width));ax=fig.add_axes([0,0,1,1]);ax.imshow(im);ax.set_axis_off();pdf.savefig(fig,dpi=170);plt.close(fig)
    data=[{**{k:v[k] for k in ('key','title','folder','sources','description')},'families':list(v['metrics']['families'])} for v in views]
    template=(root/'gallery.html.in').read_text()
    if partial and not (root/'Texas7k-pressure.pdf').exists(): template=template.replace('<a href="Texas7k-pressure.pdf">Figure book</a>','')
    if partial and not (root/'recovery.csv').exists(): template=template.replace('<a href="recovery.csv">Post-event recovery</a>','')
    (root/'index.html').write_text(template.replace('VIEW_DATA',json.dumps(data)).replace('FAMILY_NAMES',json.dumps({k:v[0] for k,v in groups.items()})).replace('RESULTS',''.join('<li>'+html.escape(s)+'</li>' for s in findings)))
