from dataclasses import replace
from pathlib import Path
import csv, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from physics.model import Parameters, channel, reference, local_phase_corrected_cz, analyze, COMP
from physics.instrument import replacement_instrument, twirl_instrument, outcome_effects


def savefig(name):
    plt.tight_layout()
    for ext in ('png', 'pdf'):
        plt.savefig(f'figures/{name}.{ext}', dpi=180)
    plt.close()


def savecsv(name, rows):
    with open(f'results/{name}.csv', 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)


def run():
    p = Parameters(); u, block = reference(p); target = local_phase_corrected_cz(u)
    rows = []; channels = {}
    cases = [('nominal', p, {}), ('coherent', p, dict(scattering=False, decay=False, detuning=False)),
             ('scattering', p, dict(decay=False, detuning=False)), ('decay', p, dict(scattering=False, detuning=False)),
             ('detuning', p, dict(scattering=False, decay=False))]
    cases += [(f'blockade_{v}', replace(p, blockade=v), {}) for v in (50, 100, 200, 300, 600, 900)]
    cases += [(f't2star_{v}', replace(p, t2star=v), {}) for v in (1., 2., 5., 10.)]
    for name, params, options in cases:
        ks, ev = channel(params, **options)
        # Keep the nominal phase calibration fixed across the sensitivity sweep.
        a = analyze(ks, target)
        row = dict(case=name, blockade_MHz=params.blockade, t2star_us=params.t2star,
                   identity=a['pauli']['II'], pauli=sum(a['pauli'].values())-a['pauli']['II'],
                   residual_r=a['residual_r'], out_of_model=a['loss'], fidelity=a['average_fidelity'],
                   tp_error=a['trace_error'], min_choi=float(ev.min()))
        assert abs(row['identity']+row['pauli']+row['residual_r']+row['out_of_model']-1)<1e-8
        assert row['tp_error']<1e-8
        rows.append(row); channels[name] = a['pauli']; print(row, flush=True)
        if name == 'nominal':
            np.savez('results/channel.npz', kraus=ks, reference=u, target=target, noiseless_block=block, choi_eigenvalues=ev)
            Path('results/channel.json').write_text(json.dumps(dict(reference=analyze(ks,u),phase_corrected_cz=a),indent=2))
            inst = replacement_instrument(ks,target); tw = twirl_instrument(inst)
            np.savez('results/instrument.npz', **{f'flag_{a}{b}': v for (a,b),v in inst.items()})
            Path('results/instrument.json').write_text(json.dumps({''.join(map(str,f)):q for f,q in tw.items()},indent=2))
            effects = outcome_effects(inst)
            savecsv('sector_by_input',[dict(flag=''.join(map(str,f)), **{f'p_{s}':float(v) for s,v in zip(('00','01','10','11'),e.diagonal().real)}) for f,e in effects.items()])
    savecsv('physical_sweep',rows)
    Path('results/physical_sweep_pauli.json').write_text(json.dumps(channels,indent=2))
    for key, xlabel, name in [('blockade','blockade (MHz)','14_blockade'),('t2star','T2* (µs)','15_detuning')]:
        xkey = 'blockade_MHz' if key=='blockade' else 't2star_us'
        rr=sorted([r for r in rows if r['case'].startswith(key+'_') or r['case']=='nominal'],key=lambda r:r[xkey])
        for k in ('pauli','residual_r','out_of_model'):
            plt.plot([r[xkey] for r in rr],[r[k] for r in rr],'o-',label=k)
        plt.xlabel(xlabel); plt.ylabel('Probability'); plt.yscale('log'); plt.legend(); savefig(name)
    rr=rows[1:5]; plt.bar([r['case'] for r in rr],[1-r['identity'] for r in rr]); plt.ylabel('Nonidentity weight'); savefig('16_mechanisms')

if __name__=='__main__': run()
