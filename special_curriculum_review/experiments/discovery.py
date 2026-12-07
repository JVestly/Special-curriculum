from pathlib import Path
import json
from time import perf_counter
import numpy as np
import matplotlib.pyplot as plt
from code_discovery.codes import bits, pauli, span, correctable, candidate_table, failures, independent_noise, pair_noise, uniform_pair, describe
from code_discovery.sat import solve
from qec.noise import pair_distribution, pair_product, flagged_pairs, flagged_success, independent_erasure, erasure_correctable
from experiments.physical import savecsv, savefig

SCALE=10**12
SEEDS=((),('ZZII',),('ZZII','IIZZ'))


def inputs():
    tw=json.loads(Path('results/instrument.json').read_text())
    q=pair_distribution(tw['00']); q/=q.sum()
    full=pair_product(q)
    flagged=flagged_pairs(tw); flagged/=flagged.sum()
    p=sum(v for e,v in enumerate(q) if pauli(e,2)[0]!='I')
    eta=sum(v for e,v in enumerate(q) if pauli(e,2)[0]=='Z')/sum(v for e,v in enumerate(q) if pauli(e,2)[0]=='X')
    uniform=pair_noise(uniform_pair({pauli(e,2):v for e,v in enumerate(q)}))
    return full, flagged, uniform, independent_noise(4,p,eta), p, eta


def run():
    full,flagged,uniform,bias,p,eta=inputs(); candidates,table=candidate_table()
    seeds=[set(map(bits,s)) for s in SEEDS]; groups=[set(span(b)) for b in candidates]
    strict_errors=list(map(bits,['IIII','ZIII','IZII','IIZI','IIIZ']))
    strict=np.array([correctable(b,strict_errors,4) for b in candidates]); scores={}
    for name,dist in [('uniform',uniform),('bias',bias),('full',full)]: scores[name]=1-failures(table,dist)
    scores['flagged']=flagged_success(table,flagged)
    erase=independent_erasure(full,4,.01); scores['erasure_1pct']=flagged_success(table,erase)
    rows=[]; selected={}; baseline=np.flatnonzero(np.isclose(scores['uniform'],scores['uniform'].max(),atol=1e-12,rtol=0))
    # One deterministic representative; retain the complete tie range.
    median=sorted(baseline,key=lambda i:(scores['full'][i],i))[len(baseline)//2]
    selected['uniform']=candidates[median]
    for label,idx in [('uniform_ties',baseline),('all',np.arange(len(candidates)))]:
        print(label,len(idx),'full failure range',1-scores['full'][idx].max(),1-scores['full'][idx].min(),flush=True)
    for seed,ss in zip(SEEDS,seeds):
        idx=np.array([i for i,g in enumerate(groups) if ss<=g],dtype=int)
        for design in scores:
            use=idx
            if not len(use): continue
            best=use[scores[design][use].argmax()]
            key=f'{design}_'+('eps' if not seed else 'H'+str(len(seed)))
            selected[key]=candidates[best]
            rows.append(dict(code=key,seed=' '.join(seed),design=design,feasible=len(use),generators=describe(candidates[best],4),
                pauli_failure=1-scores['full'][best],flagged_failure=1-scores['flagged'][best],erasure_1pct_failure=1-scores['erasure_1pct'][best],
                ties=int(np.isclose(scores[design][use],scores[design][best],atol=1e-12,rtol=0).sum())))
        use=idx[strict[idx]]
        if len(use):
            # Select a fixed, non-noise-optimized code among the strict feasible set.
            key='strict_'+('eps' if not seed else 'H'+str(len(seed)))
            best=use[0]; selected[key]=candidates[best]
            rows.append(dict(code=key,seed=' '.join(seed),design='strict Z',feasible=len(use),generators=describe(candidates[best],4),
                pauli_failure=1-scores['full'][best],flagged_failure=1-scores['flagged'][best],erasure_1pct_failure=1-scores['erasure_1pct'][best],ties=len(use)))
    savecsv('design_comparison',rows)
    savecsv('all_codes',[dict(generators=describe(b,4),seed_ZZII=int(seeds[1]<=groups[i]),both_seeds=int(seeds[2]<=groups[i]),strict_Z=int(strict[i]),**{key+'_failure':float(1-val[i]) for key,val in scores.items()}) for i,b in enumerate(candidates)])
    Path('results/selected_codes.json').write_text(json.dumps({k:[pauli(e,4) for e in b] for k,b in selected.items()},indent=2))
    rates=np.r_[0.,np.geomspace(1e-5,.2,40)]; sweeps=[]
    names=['uniform','strict_eps','strict_H1','full_eps','full_H1','flagged_eps','erasure_1pct_eps']
    lookup={b:i for i,b in enumerate(candidates)}
    for q in rates:
        sc=flagged_success(table,independent_erasure(full,4,q)); best=sc.max()
        for name in names:
            if name in selected: sweeps.append(dict(erasure=q,code=name,failure=1-sc[lookup[selected[name]]],optimum=1-best))
    savecsv('erasure_sweep',sweeps)
    for name in names:
        rr=[r for r in sweeps if r['code']==name]
        if rr: plt.loglog([r['erasure'] for r in rr[1:]],[r['failure'] for r in rr[1:]],label=name)
    plt.xlabel('Independent erasure probability / atom');plt.ylabel('Logical failure');plt.legend(fontsize=8);savefig('17_erasure_sweep')
    # Exact recovery probabilities by erasure pattern, including zero-Pauli limit.
    erows=[]
    for name in names:
        if name not in selected: continue
        b=selected[name]
        for m in range(16): erows.append(dict(code=name,mask=m,size=m.bit_count(),correctable=erasure_correctable(b,4,m)))
    savecsv('erasure_patterns',erows)
    return candidates,table,selected,full,flagged


def maxsat_tests():
    full,flagged,uniform,bias,_,_=inputs(); candidates,table=candidate_table(); rows=[]
    strict=['ZIII','IZII','IIZI','IIIZ'];
    for seed in SEEDS:
        t=perf_counter(); status,basis,chosen=solve(4,1,2,seed=seed,mandatory=strict,timeout_ms=20000)
        feasible=[b for b in candidates if set(map(bits,seed))<=set(span(b)) and correctable(b,list(map(bits,['IIII',*strict])),4)]
        assert (status=='sat')==bool(feasible)
        if basis: assert correctable(tuple(map(bits,basis)),list(map(bits,chosen)),4)
        rows.append(dict(test='strict feasibility',seed=' '.join(seed),status=status,objective='',exact='',certified=True,seconds=perf_counter()-t,generators=' '.join(basis or []),retained_mass='',full_failure=''))
    for name,dist,top,flagtop in [('uniform',uniform[None,:],16,0),('bias',bias[None,:],16,0),('Pauli',full[None,:],16,0),('Pauli32',full[None,:],32,0),('Pauli64',full[None,:],64,0),('PauliAll',full[None,:],256,0),('flagged',flagged,16,8),('erasure1pct',independent_erasure(full,4,.01),16,8),('flagged32',flagged,32,16)]:
        trunc=np.zeros_like(dist,dtype=np.int64)
        for f,row in enumerate(dist):
            count=top if f==0 else flagtop
            if not count: continue
            ids=np.argsort(-row,kind='stable')[:count]; trunc[f,ids]=np.rint(row[ids]*SCALE).astype(np.int64)
        ws={pauli(int(e),4):int(trunc[0,e]) for e in np.flatnonzero(trunc[0])}
        flags={f:{pauli(int(e),4):int(trunc[f,e]) for e in np.flatnonzero(trunc[f])} for f in range(1,len(trunc)) if trunc[f].any()}
        # Enforce the identity anchor in the exhaustive reference as well.
        sc=np.zeros(len(candidates),dtype=np.int64)
        for f,row in enumerate(trunc):
            vals=row[table].sum(-1)
            if f==0:
                vals[:,0,:]=np.where((table[:,0,:]==0).any(-1),vals[:,0,:],0)
            sc+=vals.max(-1).sum(-1)
        for seed in SEEDS if name in ('Pauli','flagged') else SEEDS[:1]:
            idx=[i for i,b in enumerate(candidates) if set(map(bits,seed))<=set(span(b))]; optimum=int(sc[idx].max())
            t=perf_counter(); status,basis,chosen=solve(4,1,2,errors=ws,seed=seed,flagged=flags or None,timeout_ms=45000)
            objective=None; ff=None; valid=False
            if basis:
                b=tuple(map(bits,basis)); chosen={0:chosen} if not flags else chosen
                assert all(correctable(b,list(map(bits,v)),4) for v in chosen.values())
                objective=sum((ws if f==0 else flags[f]).get(w,0) for f,words in chosen.items() for w in words)
                assert objective<=optimum
                valid=objective==optimum
                ff=1-float(flagged_success(table[[next(i for i,x in enumerate(candidates) if span(x)==span(b))]],dist)[0])
            row=dict(test=name,seed=' '.join(seed),status=status,objective=objective,exact=optimum,certified=valid,seconds=perf_counter()-t,generators=' '.join(basis or []),retained_mass=trunc.sum()/SCALE,full_failure=ff)
            rows.append(row); print(row,flush=True); savecsv('maxsat_validation',rows)
    erows=[]
    for seed in SEEDS:
        # Probabilities of the observed masks, independent of their Pauli content.
        weights={m:int(round(v*SCALE)) for m,v in enumerate(flagged.sum(-1)) if m and v>0}
        t=perf_counter(); status,basis,chosen=solve(4,1,2,seed=seed,erasure_events=weights,timeout_ms=30000)
        idx=[b for b in candidates if set(map(bits,seed))<=set(span(b))]
        optimum=max(sum(w for m,w in weights.items() if erasure_correctable(b,4,m)) for b in idx)
        objective=sum(weights[m] for m in chosen['erasures']) if basis else None
        if basis:
            assert objective==optimum
            assert all(erasure_correctable(tuple(map(bits,basis)),4,m) for m in chosen['erasures'])
        erows.append(dict(seed=' '.join(seed),status=status,objective=objective,exact=optimum,certified=objective==optimum,seconds=perf_counter()-t,generators=' '.join(basis or []),correctable_masks=str(chosen['erasures']) if basis else ''))
    savecsv('maxsat_erasure_guarantees',erows)
    return rows

if __name__=='__main__':
    import sys
    if '--maxsat' in sys.argv: maxsat_tests()
    else: run()
