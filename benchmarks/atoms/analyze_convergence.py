"""Consolidated diagnostics for a completed merged atomic benchmark (no SCF)."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import shutil

import numpy as np
import pandas as pd
from plot_ionization import NIST, compare_modern, summarize
from ionization import HARTREE_EV
import run_benchmark as pipeline

BASES = ['cc-pVDZ','cc-pVTZ','cc-pVQZ','cc-pV5Z']
KEY = ['atom','charge','basis','method']
EV = HARTREE_EV


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load_inputs(run, analysis):
    run, analysis = Path(run).resolve(), Path(analysis).resolve()
    meta = json.loads((run/'metadata.json').read_text(encoding='utf-8'))
    manifest = json.loads((analysis/'pipeline.json').read_text(encoding='utf-8'))
    require(meta['kind']=='merged_scf_runs', 'Expected a merged run')
    require(manifest['status']=='completed', 'Analysis not completed')
    for name in ('energies.csv','timing.csv','attempts.csv','source_index.csv'):
        require(digest(run/name)==meta['output_sha256'][name], f'Merged hash mismatch: {name}')
    require(digest(run/'energies.csv')==manifest['input_sha256']==digest(analysis/'source/energies.csv'), 'Analysis source mismatch')
    require(digest(run/'metadata.json')==manifest['source_metadata_sha256']==digest(analysis/'source/metadata.json'), 'Analysis metadata mismatch')
    expected = {'fit_basis.py':'cbs/fits.csv','ionization.py':'ionization/ionization.csv','plot_ionization.py':'benchmark/metrics.csv'}
    require(len(manifest['stages'])==3, 'Expected three completed stages')
    for stage in manifest['stages']:
        # Older manifests use the producer's OS-specific path separators.
        artifact = stage['artifact'].replace('\\', '/')
        canonical = expected.pop(stage['script'], None)
        require(stage['status']=='completed' and canonical is not None and canonical==artifact, 'Unexpected analysis stage')
        require(digest(analysis/canonical)==stage['sha256'], 'Stage artifact hash mismatch')
    paths = [run/'energies.csv',run/'timing.csv',analysis/'cbs/fits.csv',analysis/'ionization/ionization.csv',NIST]
    frames = [pd.read_csv(p) for p in paths]
    require(len(frames[0])==meta['n_cases'], 'Unexpected number of energies')
    pipeline.validate_source((run/'energies.csv').read_bytes(),meta)
    return frames, {str(p):digest(p) for p in paths}, float(meta.get("hartree_to_ev", EV))


def tables(energies, timing, fits, ions, reference, hartree_ev=EV, metadata=None):
    require(np.isfinite(hartree_ev) and hartree_ev>0, "Invalid Hartree conversion")
    require(not energies.duplicated(KEY).any() and not timing.duplicated(KEY).any(), 'Duplicate SCF cases')
    require(set(energies.basis)==set(BASES), 'All four bases required')
    e = energies.merge(timing[KEY+['elapsed_seconds','status']], on=KEY, how='outer', validate='one_to_one', suffixes=('','_timing'), indicator=True)
    require(e._merge.eq('both').all() and e.status.eq('converged').all() and e.status_timing.eq('converged').all(), 'Incomplete or failed case')
    require(np.isfinite(e[['energy_hartree','elapsed_seconds','s2','spin']]).all().all() and (e.elapsed_seconds>=0).all(), 'Invalid energy, spin or timing')
    expected = pipeline.expected_inventory(metadata)
    if expected is None:
        expected = {(a,q,b,m) for a in e.atom.unique() for q in (0,1) for b in BASES for m in e.method.unique()}
    plan = {m: [b for b in BASES if any(k[2]==b and k[3]==m for k in expected)] for m in e.method.unique()}
    require(set(e[KEY].itertuples(index=False,name=None))==expected, 'Incomplete Cartesian inventory')
    require(not fits.duplicated(['atom','charge','method']).any() and set(fits[['atom','charge','method']].itertuples(index=False,name=None))=={(a,q,m) for a,q,b,m in expected}, 'Invalid fit inventory')
    e['target_s2']=e.spin/2*(e.spin/2+1)
    e['spin_excess']=e.s2-e.target_s2
    errors, coverage=compare_modern(ions,reference)
    finite=errors[errors.estimate.isin(BASES)].copy()
    require(set(finite[['atom','estimate','method']].itertuples(index=False,name=None))=={(a,b,m) for a,q,b,m in expected}, 'Incomplete finite ionization inventory')
    pairs=e.pivot(index=['atom','method','basis'],columns='charge',values='energy_hartree')
    check=(pairs[1]-pairs[0]).mul(hartree_ev).rename('delta_scf_ev').reset_index()
    joined=finite.merge(check,left_on=['atom','method','estimate'],right_on=['atom','method','basis'],validate='one_to_one')
    require(np.allclose(joined.calculated_ev,joined.delta_scf_ev,atol=2e-6,rtol=0), 'Ionization inconsistent with SCF energies')
    from ionization import analyze as delta_scf
    expected_ions=delta_scf(energies,fits,hartree_ev=hartree_ev)
    check_ions=ions.merge(expected_ions,on=['atom','method','estimate'],how='outer',suffixes=('','_expected'),indicator=True,validate='one_to_one')
    require(check_ions._merge.eq('both').all() and check_ions.status.eq(check_ions.status_expected).all() and np.allclose(check_ions.ionization_ev,check_ions.ionization_ev_expected,atol=2e-6,rtol=0,equal_nan=True), 'Ionization status or value inconsistent with SCF and fits')
    summary=summarize(finite)
    cost=e.groupby(['basis','method']).agg(n_cases=('atom','size'),seconds=('elapsed_seconds','sum'),median_seconds=('elapsed_seconds','median'),max_seconds=('elapsed_seconds','max')).reset_index()
    cost=cost.merge(summary,left_on=['basis','method'],right_on=['estimate','method']).drop(columns='estimate')
    spin=e[KEY+['spin','s2','target_s2','spin_excess']].copy()
    changes=[]
    for (a,q,m),g in e.groupby(['atom','charge','method']):
        bs=plan[m]
        v=g.set_index('basis').energy_hartree.reindex(bs).to_numpy()
        for i in range(1,len(bs)):
            changes.append(dict(atom=a,charge=q,method=m,from_basis=bs[i-1],to_basis=bs[i],delta_hartree=v[i]-v[i-1],delta_ev=(v[i]-v[i-1])*hartree_ev))
    changes=pd.DataFrame(changes)
    wide=finite.pivot(index=['atom','method'],columns='estimate',values='calculated_ev').reindex(columns=BASES)
    ie_changes=wide.diff(axis=1).iloc[:,1:].rename(columns={b:'delta_'+b+'_ev' for b in BASES[1:]}).reset_index()
    cbs=errors[errors.estimate=='CBS'][['atom','method','error_ev','calculated_ev']].rename(columns={'error_ev':'cbs_error_ev','calculated_ev':'cbs_ev'})
    five=finite[finite.estimate==BASES[-1]][['atom','method','error_ev','calculated_ev']].rename(columns={'error_ev':'five_error_ev','calculated_ev':'five_ev'})
    matched=cbs.merge(five,on=['atom','method'],validate='one_to_one')
    matched['delta_abs_error_ev']=matched.cbs_error_ev.abs()-matched.five_error_ev.abs()
    matched['delta_ionization_ev']=matched.cbs_ev-matched.five_ev
    result=[]
    for method,g in matched.groupby('method'):
        result.append(dict(method=method,n_atoms=len(g),mae_5z_ev=g.five_error_ev.abs().mean(),mae_cbs_ev=g.cbs_error_ev.abs().mean(),rmse_5z_ev=np.sqrt((g.five_error_ev**2).mean()),rmse_cbs_ev=np.sqrt((g.cbs_error_ev**2).mean()),improved=int((g.delta_abs_error_ev<0).sum()),worsened=int((g.delta_abs_error_ev>0).sum()),unchanged=int((g.delta_abs_error_ev==0).sum())))
    planned=pd.DataFrame([dict(method=m,basis=b,n_planned_atoms=len({a for a,q,bb,mm in expected if bb==b and mm==m}),scope_status='planned' if b in bs else 'not_planned') for m,bs in plan.items() for b in BASES])
    return dict(planned_basis_coverage=planned,finite_errors=finite,finite_metrics=summary,cost_precision=cost,spin_diagnostics=spin,energy_steps=changes,ionization_steps=ie_changes,cbs_paired=matched,cbs_paired_metrics=pd.DataFrame(result,columns=['method','n_atoms','mae_5z_ev','mae_cbs_ev','rmse_5z_ev','rmse_cbs_ev','improved','worsened','unchanged']),cbs_screening=fits,cbs_reasons=fits.groupby(['method','status','reason']).size().rename('n_states').reset_index(),coverage=coverage)


def figures(t,out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    def save(fig,name):
        for ext in ('png','pdf'):
            fig.savefig(out/f'{name}.{ext}',dpi=300,bbox_inches='tight')
        plt.close(fig)
    def basis_plot(frame,field,ylabel,name):
        fig,ax=plt.subplots(figsize=(6.2,4),layout='constrained')
        for m,g in frame.groupby('method'):
            ax.plot(range(4),g.set_index('basis')[field].reindex(BASES),marker='o',label=m)
        ax.set(xticks=range(4),xticklabels=['DZ','TZ','QZ','5Z'],xlabel='Basis',ylabel=ylabel)
        ax.legend(); ax.grid(alpha=.2); save(fig,name)
    for field,label in [('mae_ev','MAE vs NIST (eV)'),('rmse_ev','RMSE vs NIST (eV)'),('seconds','Summed case time (s)')]:
        basis_plot(t['cost_precision'],field,label,field)
    fig,ax=plt.subplots(figsize=(6.2,4),layout='constrained')
    for m,g in t['cost_precision'].groupby('method'):
        g=g.set_index('basis').reindex(BASES)
        ax.plot(g.seconds,g.mae_ev,marker='o',label=m)
        for b,r in g.dropna(subset=['seconds','mae_ev']).iterrows(): ax.annotate(b[5:],(r.seconds,r.mae_ev),xytext=(3,5),textcoords='offset points',fontsize=8)
    ax.set(xscale='log',xlabel='Summed case time (s)',ylabel='MAE vs NIST (eV)');ax.legend();save(fig,'cost_vs_mae')
    for name,frame,field,ylabel in [('energy_convergence',t['energy_steps'],'delta_ev','Absolute energy step (eV)'),('spin_excess',t['spin_diagnostics'],'spin_excess','Spin excess (absolute)'),('ionization_convergence',t['ionization_steps'].melt(id_vars=['atom','method'],var_name='step',value_name='delta'),'delta','Absolute ionization step (eV)')]:
        fig,ax=plt.subplots(figsize=(6.5,4),layout='constrained')
        col={'energy_convergence':'to_basis','spin_excess':'basis','ionization_convergence':'step'}[name]
        order=BASES if name=='spin_excess' else BASES[1:] if name=='energy_convergence' else ['delta_'+b+'_ev' for b in BASES[1:]]
        for m,g in frame.groupby('method'):
            agg=g.assign(absval=g[field].abs()).groupby(col).absval
            ax.plot(range(len(order)),agg.median().reindex(order),marker='o',label=m+' median')
            ax.plot(range(len(order)),agg.max().reindex(order),marker='x',linestyle='--',label=m+' max')
        ax.set(xticks=range(len(order)),xticklabels=['DZ','TZ','QZ','5Z'] if len(order)==4 else ['DZ→TZ','TZ→QZ','QZ→5Z'],ylabel=ylabel);ax.legend(fontsize=8);save(fig,name)
    fig,ax=plt.subplots(figsize=(7.5,4),layout='constrained')
    for m,g in t['cbs_paired'].groupby('method'):
        ax.scatter(g.atom,g.delta_abs_error_ev*1000,label=m)
    ax.axhline(0,color='0.4',linestyle='--'); ax.set(ylabel='CBS − 5Z absolute error (meV)',xlabel='Matched atoms');
    if not t['cbs_paired'].empty: ax.legend()
    save(fig,'cbs_paired')


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--run',type=Path,required=True);p.add_argument('--analysis-name',default='v1');p.add_argument('--output',type=Path,required=True);args=p.parse_args(argv)
    out=args.output.resolve()
    try:
        require(not out.exists(),'Output already exists')
        require(Path(args.analysis_name).name==args.analysis_name and args.analysis_name not in ('','.','..'),'Invalid analysis name')
        frames,hashes,conversion=load_inputs(args.run,args.run/'analyses'/args.analysis_name)
        meta=json.loads((args.run/'metadata.json').read_text(encoding='utf-8'))
        t=tables(*frames,hartree_ev=conversion,metadata=meta)
        out.parent.mkdir(parents=True,exist_ok=True)
        tmp=Path(tempfile.mkdtemp(prefix='.convergence-',dir=out.parent))
        try:
            for name,df in t.items(): df.to_csv(tmp/f'{name}.csv',index=False)
            figures(t,tmp)
            (tmp/'metadata.json').write_text(json.dumps(dict(scope=meta.get("scope"),basis_by_method=meta.get("basis_by_method"),inputs_sha256=hashes,hartree_to_ev=conversion,script_sha256=digest(Path(__file__)),outputs_sha256={f.name:digest(f) for f in tmp.iterdir()},notes=['CBS provisional, matched cohorts only','Timing sums exclude postprocessing','Spin excess is not an orbital stability test','Basis increments are not rigorous error bounds']),indent=2),encoding='utf-8')
            out.mkdir(exist_ok=False)
            try:
                for f in tmp.iterdir(): f.rename(out/f.name)
            except BaseException:
                shutil.rmtree(out); raise
        finally: shutil.rmtree(tmp)
        print(t['cost_precision'].to_string(index=False));print(t['cbs_paired_metrics'].to_string(index=False));print(f'Saved to {out}');return 0
    except (ValueError,OSError,KeyError,TypeError) as exc:
        print(f'Analysis stopped: {exc}',file=sys.stderr);return 2

if __name__=='__main__': sys.exit(main())
