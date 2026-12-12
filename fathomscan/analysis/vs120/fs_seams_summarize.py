import json,numpy as np
rng=np.random.default_rng(20261208)
D=[json.load(open(f'results/fs_seams_{S}.json')) for S in ('B1','B2','B3','B4')]
segs=[s for d in D for s in d['segments']]
out={"slides":{},"all":{}}
def med_ci(v):
    v=np.asarray(v); b=[np.median(rng.choice(v,v.size)) for _ in range(2000)]
    return {"n":int(v.size),"median":float(np.median(v)),"ci95":[float(np.percentile(b,2.5)),float(np.percentile(b,97.5))],"iqr":[float(np.percentile(v,25)),float(np.percentile(v,75))]}
def summ(ss):
    r={}
    for kind in('seam','control'):
        k_={}
        for ch in('385','473','568'):
            v=[abs(np.expm1(s['step'][ch]))*100 for s in ss if s['kind']==kind and s['step'][ch] is not None]
            k_[f'step_pct_{ch}']=med_ci(v) if v else None
        for dr in('x','y'):
            pl=[s['place'] for s in ss if s['kind']==kind and s['dir']==dr and s['place'] and min(s['place']['ncc'])>=0.6]
            k_[f'place_um_{dr}']=med_ci([p['err_um'] for p in pl]) if pl else None
            k_[f'place_um_{dr}_window_px']=pl[0]['W'] if pl else None
            k_[f'place_{dr}_not_fit']=sum(1 for s in ss if s['kind']==kind and s['dir']==dr and s.get('place_note'))
            k_[f'place_{dr}_ncc_below_0.6']=sum(1 for s in ss if s['kind']==kind and s['dir']==dr and s['place'] and min(s['place']['ncc'])<0.6)
        pl=[p for dr in('x','y') for p in [s['place'] for s in ss if s['kind']==kind and s['dir']==dr and s['place'] and min(s['place']['ncc'])>=0.6]]
        k_['place_um_both']=med_ci([p['err_um'] for p in pl]) if pl else None
        if kind=='control':
            p96=[s['place96'] for s in ss if s['kind']=='control' and s.get('place96') and min(s['place96']['ncc'])>=0.6]
            k_['place_um_window96']=med_ci([p['err_um'] for p in p96]) if p96 else None
        r[kind]=k_
    return r
for d in D: out['slides'][d['slide']]={"run":d['run'],"overlap_um":d['overlap_um'],"blend_sensitivity":d['blend_sensitivity'],"stack_fields_used":len(d['field_shifts']),**summ(d['segments'])}
out['all']=summ(segs)
json.dump(out,open('results/fs_seams_summary.json','w'),indent=1)
a=out['all']
for kind in('seam','control'):
    k=a[kind]; print(kind, ' '.join(f"{c} {k['step_pct_'+c]['median']:.2f}% (n {k['step_pct_'+c]['n']})" for c in('385','473','568')))
    for dr in('x','y','both'): 
        q=k['place_um_'+dr]; print('  place',dr, f"{q['median']:.2f} um [{q['ci95'][0]:.2f}-{q['ci95'][1]:.2f}] IQR {q['iqr'][0]:.2f}-{q['iqr'][1]:.2f} n {q['n']}")
    if kind=='control': q=k['place_um_window96']; print('  place W96', f"{q['median']:.2f} n {q['n']}")
for S,v in out['slides'].items(): print(S, 'seam steps',[round(v['seam']['step_pct_'+c]['median'],2) for c in('385','473','568')],'ctrl',[round(v['control']['step_pct_'+c]['median'],2) for c in('385','473','568')],'place seam x/y',[round(v['seam']['place_um_'+d]['median'],2) if v['seam']['place_um_'+d] else None for d in 'xy'],'ctrl',[round(v['control']['place_um_'+d]['median'],2) if v['control']['place_um_'+d] else None for d in 'xy'], 'notfit',v['seam']['place_x_not_fit'],v['seam']['place_y_not_fit'])
