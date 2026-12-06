"""Add study monitors to Texas7k and generate its regulator sensitivity controls."""
import hashlib
import json
from pathlib import Path

root = Path(__file__).resolve().parent
repo = root.parents[3]
source = repo/'cases/PhasorDynamics/Texas7k/Texas7k.case.json'
state = source.with_name('Texas7k.state.json')
app = repo/'build/application/PhasorDynamics/DynamicSimulation'
monitors = {'Bus':['Vm'], 'GasBus':['p'], 'GasBusInfinite':['p'], 'Ggov1':['pmech','valve'],
            'Hygov':['pmech'], 'Tgov1':['pmech'], 'GasLoad':['q'], 'GasBranch':['linepack'],
            'Genrou':['omega'], 'Gensal':['omega']}
controller_monitors = {'Bus':['Vm'], 'Repca':['qext'], 'Reecb':['iqcmd'], 'Regca':['q']}


def prepare(name, selection):
    case = json.loads(source.read_bytes())
    initial = json.loads(state.read_bytes())['buses']
    fuel_bus = {d['ports']['qfuel']:d['ports']['bus'] for d in case['devices'] if d['class']=='GasLoad'}
    for d in case['buses'] + case['devices']:
        d.pop('mon',None)
        if d['class'] in selection:
            d['mon'] = selection[d['class']]
        if d['class']=='Ggov1' and 'qfuel' in d['ports']:
            if name=='open':
                del d['ports']['pgas']
                del d['params']['Preg']
            elif name=='wide':
                bus = fuel_bus[d['ports']['qfuel']]
                d['params']['Preg'] = .95*initial[str(bus)]['p']
    if name=='open':
        pressure = {d['ports'].pop('pgas') for d in case['devices'] if d['class']=='GasLoad' and 'pgas' in d['ports']}
        case['signals'] = [s for s in case['signals'] if s['signal_id'] not in pressure]
    (root/(name+'.case.json')).write_text(json.dumps(case,separators=(',',':'))+'\n')


if __name__=='__main__':
    for variant in ['coupled','open','wide']:
        prepare(variant,monitors)
    prepare('controllers',controller_monitors)
    controls = json.loads((root/'controllers.case.json').read_bytes())
    mobeetie = next(d for d in controls['devices'] if d['id']=='190139_1_reeca')
    del mobeetie['ports']['qext']
    loop_test = root.parent/'mobeetie_loop_test'/'mobeetie_loop_test.case.json'
    loop_test.parent.mkdir(exist_ok=True)
    loop_test.write_text(json.dumps(controls,separators=(',',':'))+'\n')
    files = [source,state] + ([app] if app.is_file() else [])
    (root/'source.json').write_text(json.dumps({str(p.relative_to(repo)):hashlib.sha256(p.read_bytes()).hexdigest()
                                               for p in files},indent=2)+'\n')
