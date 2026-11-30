"""Audit the fixed S10D TMEM183A example without altering publication outputs."""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

EVENT = 'ENST00000965092.1|NA|chr1|+'

def phase_map(path):
    out = {}
    for row in csv.DictReader(path.open()):
        for sample in row['sample'].replace('"','').split(','):
            sample = sample.strip()
            if sample.startswith('TCGA-'):
                assert sample not in out
                out[sample] = float(row['phi']) % (2*np.pi) * 12/np.pi
    return out

def read_event(path):
    if path is None:
        return {}, None
    with path.open() as stream:
        header = stream.readline().rstrip('\r\n').split('\t')
        for line in stream:
            if line.startswith(EVENT+'\t'):
                return dict(zip(header,line.rstrip('\r\n').split('\t'))), hashlib.sha256(line.encode()).hexdigest()
    return {}, None

def number(value):
    try: return float(value)
    except (ValueError,TypeError): return np.nan

def fit(y, phase):
    y, phase = np.asarray(y,float), np.asarray(phase,float)
    good = np.isfinite(y) & np.isfinite(phase)
    y, phase = y[good], phase[good]
    x = np.c_[np.ones(len(y)),np.cos(phase*np.pi/12),np.sin(phase*np.pi/12)]
    beta = np.linalg.lstsq(x,y,rcond=None)[0]
    pred = x@beta
    sse, sst = ((y-pred)**2).sum(), ((y-y.mean())**2).sum()
    f = max(0.,(sst-sse)/2)/(sse/(len(y)-3))
    return {'n':len(y),'beta0':float(beta[0]),'beta_cos':float(beta[1]),'beta_sin':float(beta[2]),
            'amplitude':float(np.hypot(beta[1],beta[2])),
            'peak_to_trough':float(2*np.hypot(beta[1],beta[2])),
            'phase_h':float(np.arctan2(beta[2],beta[1])%(2*np.pi)*12/np.pi),
            'r_squared':float(1-sse/sst),'p':float(stats.f.sf(f,2,len(y)-3))}

def audit(args):
    root, baseline = args.project_root.resolve(), args.baseline_data.resolve()
    out = args.out_dir.resolve(); out.mkdir(parents=True,exist_ok=True)
    manifest = pd.read_csv(root/'config/tcga_pdac_150.tsv',sep='\t')
    allowed = set(manifest.sample_id)
    current_phase = phase_map(root/'data/Merged/CHIRAL_dual_penalty_phi_12h.csv')
    old_phase = phase_map(baseline/'Merged/CHIRAL_dual_penalty_phi_12h.csv')
    assert len(allowed)==150 and set(current_phase)==allowed and len(old_phase)==178
    assert allowed.issubset(old_phase)
    rows = []
    for sample in sorted(old_phase):
        directory = root/'data/polyAPA/TCGA/results'/sample
        files = sorted(directory.glob('*_result_All_Prediction_Results.txt'))
        path = files[0] if files else None
        raw, row_hash = read_event(path)
        rows.append({'sample_id':sample,'included_150':sample in allowed,
                     'original_phase_h':old_phase[sample], 'current_phase_h':current_phase.get(sample,np.nan),
                     'pdui':number(raw.get('A_1_PDUI')),'long_exp':number(raw.get('A_1_long_exp')),
                     'short_exp':number(raw.get('A_1_short_exp')),'proximal_pa':number(raw.get('Predicted_Proximal_APA')),
                     'event_found':bool(raw),'raw_file':str(path) if path else '', 'raw_event_row_sha256':row_hash})
    samples = pd.DataFrame(rows)
    samples.to_csv(out/'tmem183a_raw_observations.tsv',sep='\t',index=False)
    qcs, fits = [], []
    for name, group, phase in [('original178_original_phases',samples,'original_phase_h'),
                                ('retained150_original_phases',samples.loc[samples.included_150],'original_phase_h'),
                                ('retained150_refit_phases',samples.loc[samples.included_150],'current_phase_h')]:
        n = len(group); minimum = int(np.ceil(n*.5)); y = group.pdui
        long_n, short_n = int(group.long_exp.ge(20).sum()), int(group.short_exp.ge(20).sum())
        sd, span = float(y.std()),float(y.max()-y.min())
        qc={'analysis':name,'cohort_n':n,'finite_pdui':int(y.notna().sum()),'prevalence':float(y.notna().mean()),
            'long_exp_ge20':long_n,'short_exp_ge20':short_n,'read_support_minimum':minimum,
            'passes_long_support':long_n>=minimum,'passes_short_support':short_n>=minimum,
            'pdui_sd':sd,'sd_minimum':.05,'passes_sd':sd>=.05,
            'pdui_range':span,'range_minimum':.10,'passes_range':span>=.10,
            'passes_current_notebook_qc':long_n>=minimum and short_n>=minimum and sd>=.05 and span>=.10}
        qcs.append(qc); fits.append({'analysis':name,**fit(y,group[phase]),'eligible_current_qc':qc['passes_current_notebook_qc']})
    pd.DataFrame(qcs).to_csv(out/'tmem183a_qc_comparison.tsv',sep='\t',index=False)
    pd.DataFrame(fits).to_csv(out/'tmem183a_fit_comparison.tsv',sep='\t',index=False)
    eligible_fits = pd.read_csv(root/'data/publication/fig04_apa_mirna_coordination/TCGA_apa_harmonic_fits.tsv',sep='\t')
    assert not eligible_fits.event.eq(EVENT).any()
    current=samples.loc[samples.included_150 & samples.pdui.notna()].copy()
    y, phase = current.pdui.to_numpy(), current.current_phase_h.to_numpy()
    full=fit(y,phase); loo=[]
    for i,row in enumerate(current.itertuples()):
        keep=np.arange(len(y))!=i
        loo.append({'omitted_sample':row.sample_id,**fit(y[keep],phase[keep])})
    pd.DataFrame(loo).to_csv(out/'tmem183a_leave_one_out.tsv',sep='\t',index=False)
    rng=np.random.default_rng(1010); boot=[]
    for _ in range(args.bootstrap_n):
        idx=rng.integers(0,len(y),len(y)); boot.append(fit(y[idx],phase[idx]))
    boot=pd.DataFrame(boot); boot.to_csv(out/'tmem183a_bootstrap.tsv',sep='\t',index=False)
    phase_lag=(boot.phase_h-full['phase_h']+12)%24-12
    x=np.c_[np.ones(len(y)),np.cos(phase*np.pi/12),np.sin(phase*np.pi/12)]
    permuted=np.array([rng.permutation(y) for _ in range(args.permutation_n)])
    coef=permuted@np.linalg.pinv(x).T
    sst=((y-y.mean())**2).sum(); r2=1-((permuted-coef@x.T)**2).sum(axis=1)/sst
    permutation_p=float((1+np.sum(r2>=full['r_squared']))/(1+len(r2)))
    current['phase_bin_4h']=np.floor(current.current_phase_h/4).astype(int)*4
    phase_qc=current.groupby('phase_bin_4h').pdui.agg(n='size',mean='mean',sd='std').reset_index()
    phase_qc.to_csv(out/'tmem183a_phase_bin_qc.tsv',sep='\t',index=False)
    legacy=root/'data/ref/legacy_coverage/fig04'
    provenance=json.loads((legacy/'S10D_TMEM183A_source_provenance.json').read_text())
    for name, expected in provenance['source_sha256'].items():
        assert hashlib.sha256((legacy/name).read_bytes()).hexdigest()==expected
    reps=pd.read_csv(legacy/'S10D_TMEM183A_coverage_manifest.tsv',sep='\t')
    reps=reps.rename(columns={'phase_h':'displayed_original_phase_h','observed_pdui':'displayed_pdui',
                               'fitted_pdui':'displayed_original_fitted_pdui'})
    reps=reps.merge(samples[['sample_id','included_150','current_phase_h','pdui']],on='sample_id',validate='one_to_one')
    beta=np.array([full['beta0'],full['beta_cos'],full['beta_sin']])
    reps['current_fitted_pdui']=np.c_[np.ones(len(reps)),np.cos(reps.current_phase_h*np.pi/12),np.sin(reps.current_phase_h*np.pi/12)]@beta
    reps['current_absolute_residual']=abs(reps.pdui-reps.current_fitted_pdui)
    cov=pd.read_csv(legacy/'S10D_TMEM183A_per_base_coverage.tsv',sep='\t')
    ratios=[]
    for row in reps.itertuples():
        z=cov.loc[cov.sample_id.eq(row.sample_id)]
        # DaPars fitted locus, excluding 20 bases either side of the pA boundary.
        pre=z.loc[z.position.between(203023188,int(row.proximal_pa)-20),'coverage']
        post=z.loc[z.position.between(int(row.proximal_pa)+20,int(row.distal_pa)-20),'coverage']
        ratios.append({'sample_id':row.sample_id,'upstream_mean_depth':float(pre.mean()),
                       'distal_mean_depth':float(post.mean()),'distal_upstream_depth_ratio':float(post.mean()/pre.mean())})
    reps=reps.merge(pd.DataFrame(ratios),on='sample_id')
    reps.to_csv(out/'tmem183a_legacy_representative_audit.tsv',sep='\t',index=False)
    loo=pd.DataFrame(loo)
    report={'event':EVENT,'gene':'TMEM183A','current_event_in_tested_fit_table':False,
            'eligible_event_family_n':len(eligible_fits),'qc':qcs,'fits':fits,
            'methods':{'phase_input':'Non-GEO CHIRAL phases, matching Figure 4 APA analysis',
                       'model':'OLS intercept + 24-hour cosine + sine; F test against intercept-only model',
                       'pdui_transform':'none','pdui_sd_ddof':1,'bootstrap_unit':'patient, paired PDUI and phase',
                       'seed':1010,'read_support_contract':'Both DaPars long_exp and short_exp >=20 in at least half the cohort',
                       'eligibility':'PDUI SD >=0.05 and range >=0.10, in addition to expression support'},
            'current_fit_status':'Exploratory refit only: excluded by the prespecified input QC; no published-family q value',
            'robustness':{'leave_one_out_n':len(loo),'leave_one_out_p_min':float(loo.p.min()),
                'leave_one_out_p_max':float(loo.p.max()),'leave_one_out_p_lt05_fraction':float(loo.p.lt(.05).mean()),
                'bootstrap_n':args.bootstrap_n,'peak_to_trough_ci95':boot.peak_to_trough.quantile([.025,.975]).tolist(),
                'phase_offset_ci95_h':phase_lag.quantile([.025,.975]).tolist(),'permutation_n':args.permutation_n,
                'permutation_p':permutation_p},
            'legacy_representatives':reps[['sample_id','included_150','displayed_original_phase_h','current_phase_h',
                'displayed_pdui','current_fitted_pdui','current_absolute_residual','distal_upstream_depth_ratio']].replace({np.nan:None}).to_dict('records'),
            'legacy_source_checksums_pass':True,'coverage_rows':len(cov),
            'coverage_audit_scope':'Checksums, full per-base source tables, coordinates, and gene model; original four BAMs were unavailable for re-extraction',
            'coverage_ratio_note':'Distal/upstream mean depth is qualitative QC only, not the DaPars PDUI estimator',
            'recommendation':'Retain TMEM183A as a labeled historical/follow-up illustration only; replace the displayed example for a strict QC-eligible TCGA150 panel',
            'notebook_documentation_issue':'Legacy mode returns before current-fit selection and cache validation, despite markdown claiming those checks always run',
            'input_manifest_sha256':hashlib.sha256((root/'config/tcga_pdac_150.tsv').read_bytes()).hexdigest(),
            'runtime_packages':{p:__import__('importlib.metadata',fromlist=['version']).version(p) for p in ['numpy','pandas','scipy']}}
    (out/'s10d_audit.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps(report,indent=2,allow_nan=False))

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project-root',type=Path,required=True)
    parser.add_argument('--baseline-data',type=Path,required=True)
    parser.add_argument('--out-dir',type=Path,required=True)
    parser.add_argument('--bootstrap-n',type=int,default=2000)
    parser.add_argument('--permutation-n',type=int,default=10000)
    audit(parser.parse_args())
