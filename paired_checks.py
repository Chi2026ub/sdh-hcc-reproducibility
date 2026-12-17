"""Recompute paired endpoints and check cross-table identities before plotting."""
import csv
import itertools
import json
import math
from collections import Counter, defaultdict
from statistics import median

GROUPS = ('DIA44', 'outside_DIA44')
PAIRS = ('CA', 'CB', 'CD', 'AB', 'AD', 'BD')
TOL = 1e-12


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def sign(x):
    if not math.isfinite(x):
        raise ValueError('Contrast must be finite')
    return int(x > TOL) - int(x < -TOL)


def opposed(a, b):
    return sign(a) * sign(b) == -1


def agree(x, y, label):
    require(math.isclose(float(x), float(y), abs_tol=1e-10, rel_tol=1e-11),
            f'{label}: {x!r} disagrees with {y!r}')


def unique(rows, key):
    result = {}
    for row in rows:
        k = key(row)
        require(k not in result, f'Duplicate key {k}')
        result[k] = row
    return result


def compact(x):
    return x[3] + x[-1]


def summary(rows, margin=0):
    # Zero margin denotes the unfiltered analysis, retaining any ties.
    first, second, both, switched, passed = 0, 0, 0, 0, 0
    values = [tuple(float(r[k]) for k in ('RNA', 'CDAP', 'MaxQuant')) for r in rows]
    for x, a, b in values:
        if margin and min(abs(a), abs(b)) <= margin:
            continue
        passed += 1
        first += opposed(x, a)
        second += opposed(x, b)
        both += opposed(x, a) and opposed(x, b)
        switched += opposed(a, b)
    n = len(rows)
    return dict(n_complete=n, n_passing_protein_margin=passed, RNA_CDAP_opposite=first,
                RNA_MaxQuant_opposite=second, CDAP_MaxQuant_opposite=switched,
                opposite_with_CDAP_only=first-both, opposite_with_MaxQuant_only=second-both,
                opposite_with_both=both, opposite_with_neither=n-first-second+both,
                RNA_zero=sum(sign(x)==0 for x, _, _ in values),
                CDAP_zero=sum(sign(a)==0 for _, a, _ in values),
                MaxQuant_zero=sum(sign(b)==0 for _, _, b in values),
                net_reduction_pp=100*(first-second)/n)


def selection_bounds(n, first, second, missing):
    """Range of the net difference for extreme unobserved binary outcomes."""
    require(0 <= first <= n and 0 <= second <= n-missing and 0 <= missing < n,
            'Invalid missingness counts')
    return [100*(first-second-missing)/n, 100*(first-second)/n]


def analyze(inputs, output, records, write_json, write_tsv):
    def table(label):
        files = list((inputs/'tables').glob('Table_'+label+'_*.tsv'))
        require(len(files)==1, f'Expected one table {label}')
        return records(files[0])

    def case(r):
        return r['pdc_case_id']

    def key(r):
        return case(r), r['contrast']

    def long_key(r):
        return case(r), compact(r['contrast'])

    gao = unique(records(inputs/'analysis/gao156_contrasts.tsv'), long_key)
    status = unique(table('S18'), case)
    matched = unique(table('S17'), key)
    complete = {c for c, r in status.items() if r['complete']=='True'}
    require(len(status)==156 and len(complete)==152, 'Wrong coverage')
    require(set(gao)==set(itertools.product(status, PAIRS)), 'Unpaired Gao156')
    require(set(matched)==set(itertools.product(complete, PAIRS)), 'Unpaired TMT')
    missing = set(status)-complete
    require(all(status[c]['missing_export_cells']=='SDHD:N;SDHD:T' for c in missing),
            'Changed SDHD omissions')
    groups = {g: sorted(c for c in complete if status[c]['group']==g) for g in GROUPS}
    require([len(groups[g]) for g in GROUPS]==[44,108], 'Changed group membership')
    plex = {g:{status[c]['plex'] for c in groups[g]} for g in GROUPS}
    report = {'group_plexes':[len(plex[g]) for g in GROUPS],
              'shared_plexes':len(plex[GROUPS[0]] & plex[GROUPS[1]]),
              'excluded_by_plex':dict(Counter(status[c]['plex'] for c in missing))}
    for (c, label), row in gao.items():
        for field in ('rna_patient_id','pdc_patient_id','plex'):
            require(row[field]==status[c][field], 'Identifier disagreement')
        for field in ('RNA','protein'):
            agree(sign(float(row[field+'_D'])),row[field+'_sign'],field)
        if c in complete:
            m = matched[c,label]
            require(m['plex']==row['plex'] and m['group']==status[c]['group'], 'TMT key mismatch')
            agree(m['RNA'],row['RNA_D'],'RNA')
            agree(m['CDAP'],row['protein_D'],'CDAP')

    # Recompute from tissue-specific values, including incomplete cells.
    cells = unique(records(inputs/'analysis/paired_values.tsv'),
                   lambda r:(case(r), r['tissue'], r['gene']))
    require(set(cells)==set(itertools.product(status,'TN','ABCD')), 'Missing source rows')
    def contrast(c, field, label):
        a, b = label
        return math.fsum([float(cells[c,'T',a][field]), -float(cells[c,'N',a][field]),
                          -float(cells[c,'T',b][field]), float(cells[c,'N',b][field])])
    for (c,label), row in gao.items():
        agree(contrast(c,'RNA',label),row['RNA_D'],'RNA tissue contrast')
        agree(contrast(c,'CDAP',label),row['protein_D'],'CDAP tissue contrast')
        if c in complete:
            agree(contrast(c,'MaxQuant',label), matched[c,label]['MaxQuant'],'MaxQuant tissue contrast')
        else:
            require(not cells[c,'N','D']['MaxQuant'] and not cells[c,'T','D']['MaxQuant'],'Missing tissue status')
    report.update(tissue_rows=len(cells), gao_rows=len(gao), matched_rows=len(matched))
    unshared = unique(table('S21A'), key)
    require(unshared.keys()==matched.keys(),'Unshared patient keys')
    for k, row in unshared.items():
        for a,b in [('CDAP_all','CDAP'),('MaxQuant','MaxQuant'),('RNA','RNA')]:
            agree(row[a],matched[k][b],a)
        agree(contrast(k[0],'unshared',k[1]),row['CDAP_unshared'],'Unshared CDAP')
    focal = [r for (_,label),r in unshared.items() if label=='CD']
    report['unshared'] = dict(n=len(focal),reversals=sum(opposed(float(r['CDAP_all']),float(r['CDAP_unshared'])) for r in focal),
                               max_delta=max(abs(float(r['CDAP_all'])-float(r['CDAP_unshared'])) for r in focal))
    from scipy.stats import spearmanr
    original = unique(table('S3'),lambda r:compact(r['contrast']))
    report['sign_tables']={}
    for label in PAIRS:
        xy=[(float(gao[c,label]['RNA_D']),float(gao[c,label]['protein_D'])) for c in status]
        counts=[sum((sign(x),sign(y))==k for x,y in xy) for k in ((1,1),(1,-1),(-1,1),(-1,-1))]
        for field, n in zip(('both_positive','RNA_positive_protein_nonpositive','RNA_nonpositive_protein_positive','both_nonpositive'),counts,strict=True):
            agree(n,original[label][field],field)
        rho=float(spearmanr(*zip(*xy)).statistic)
        agree(rho,original[label]['spearman_rho'],'Spearman')
        report['sign_tables'][label]=dict(counts_pp_pn_np_nn=counts,rho=rho)
    s16=unique(table('S16'),lambda r:(r['group'],r['contrast'],float(r['protein_magnitude_margin'])))
    require(len(s16)==36,'S16 length')
    result,leave={},[]
    for group,label in itertools.product(GROUPS,PAIRS):
        rows=[matched[c,label] for c in groups[group]]
        for margin in (0,.1,.2):
            s=summary(rows,margin)
            for k,v in s.items():
                agree(v,s16[group,label,margin][k],k)
            if margin==0:
                result[group,label]=s
        for batch in sorted(plex[group]):
            partial=[r for r in rows if r['plex']!=batch]
            removed=summary(partial)
            leave.append([group,label,batch,len(partial),removed['RNA_CDAP_opposite'],
                          removed['RNA_MaxQuant_opposite'],removed['net_reduction_pp']])
    write_tsv(output/'source_data/plex_sensitivity.tsv',
              ['group','contrast','omitted_plex','retained','opposed_CDAP','opposed_MaxQuant','net_reduction_pp'],leave)
    report['leave_one_plex_out']={}
    for g in GROUPS:
        values=[r[-1] for r in leave if r[0]==g and r[1]=='CD']
        report['leave_one_plex_out'][g]=[min(values),max(values)]
    lost=sum(opposed(float(gao[c,'CD']['RNA_D']),float(gao[c,'CD']['protein_D'])) for c in missing)
    other=result[GROUPS[1],'CD']
    report['bounds_112']=selection_bounds(112,other['RNA_CDAP_opposite']+lost,other['RNA_MaxQuant_opposite'],len(missing))
    report['cdap_opposed_missing']=lost

    # Reconstruct every available S4C value from S13 and all four-export pairs.
    source={}
    for r in table('S13'):
        k=(case(r),r['modality'],r['tissue'],r['gene'][-1])
        require(k not in source,'Non-unique S13 key')
        try:
            z=float(r['raw_source_token'])
        except ValueError:
            z=math.nan
        if r['modality'].startswith('DIA'):
            z=math.log2(z) if z>0 else math.nan
        source[k]=z
    dia={}
    common=set()
    n_valid=0
    for r in table('S4C'):
        c, label = long_key(r)
        mod=r['modality']
        a,b=label
        z=(source[c,mod,'T',a]-source[c,mod,'N',a])-(source[c,mod,'T',b]-source[c,mod,'N',b])
        require(math.isfinite(z)==(r['available']=='True'), 'DIA availability')
        if math.isfinite(z):
            agree(z,r['D'],'S4C')
            n_valid+=1
        if mod=='DIA_final_PG' and r['in_platform_44']=='True':
            dia[c,label]=z
        if r['in_common_processing_41']=='True':
            common.add(r['rna_patient_id'])
    require(len(dia)==264 and len(common)==41 and n_valid==1610, 'DIA inventory')
    report['s4c_available']=n_valid
    s20=unique(table('S20'),lambda r:(r['contrast'],r['left'],r['right']))
    require(len(s20)==36,'S20 length')
    report['RNA_correlations_44']={}
    for label in PAIRS:
        vals={k:[float(matched[c,label][k]) for c in groups['DIA44']] for k in ('RNA','CDAP','MaxQuant')}
        vals['DIA']=[dia[c,label] for c in groups['DIA44']]
        if label=='CD':
            for k in ('CDAP','MaxQuant','DIA'):
                report['RNA_correlations_44'][k]=float(spearmanr(vals['RNA'],vals[k]).statistic)
        for a,b in itertools.combinations(vals,2):
            signed=Counter((sign(x),sign(y)) for x,y in zip(vals[a],vals[b],strict=True))
            counts=dict(n=sum(signed.values()),left_positive=sum(sign(x)==1 for x in vals[a]),
                        right_positive=sum(sign(y)==1 for y in vals[b]),opposite_left_pos_right_neg=signed[1,-1],
                        opposite_left_neg_right_pos=signed[-1,1],strict_opposite=signed[1,-1]+signed[-1,1],
                        zero_left=sum(sign(x)==0 for x in vals[a]),zero_right=sum(sign(y)==0 for y in vals[b]))
            for k,n in counts.items():
                agree(n,s20[label,a,b][k],k)

    by_seq=defaultdict(list)
    for r in table('S7D'):
        by_seq[r['field'],r['patient'],r['gene'],r['sequence']].append(float(r['delta']))
    values=defaultdict(dict)
    for (field,patient,gene,seq),deltas in by_seq.items():
        values[field,patient,gene][seq]=median(deltas)
    report['sequence']={}
    populations=[]
    for row in table('S7C'):
        field=row['field']
        dual={p for f,p,g in values if f==field and g=='SDHD' and len(values[f,p,g])==2}
        populations.append(dual)
        pairs=[]
        residuals=[]
        for patient in sorted(dual):
            cv=median(values[field,patient,'SDHC'].values())
            d=values[field,patient,'SDHD']
            a,b=d['AASLHWTSER'],d['AVAMLWK']
            pairs.append((sign(cv-a),sign(cv-b)))
            residuals.append(a-b)
        obs=dict(n=len(dual),both_positive=pairs.count((1,1)),both_negative=pairs.count((-1,-1)),
                 mixed=sum(x*y<0 for x,y in pairs),AAS_positive=sum(x>0 for x,_ in pairs),
                 AVA_positive=sum(y>0 for _,y in pairs))
        for k,n in obs.items():
            agree(n,row[k],k)
        report['sequence'][field]=dict(**obs,median_residual=median(residuals),negative=sum(x<0 for x in residuals))
    require(len(populations)==2 and populations[0]==populations[1],'Different precursor populations')
    report['dual_and_processing']=len(populations[0]&common)

    from scipy.stats import false_discovery_control
    for label,n in [('S1',42),('S2',36)]:
        rows=table(label)
        require(len(rows)==n,'Unexpected historical family')
        q=false_discovery_control([float(r['current_p']) for r in rows],method='by')
        for r,x in zip(rows,q,strict=True):
            require(math.isclose(x,float(r['current_q_BY'+str(n)]),rel_tol=1e-7,abs_tol=1e-100),'BY mismatch')
    s19=table('S19A')
    for row in table('S19B'):
        panel=[r for r in s19 if r['tier']==row['tier'] and r['kind']=='control'
               and float(r['protein_margin'])==float(row['protein_margin']) and r['eligible_min_36']=='True']
        rates=[float(r['net_opposition_change_pp']) for r in panel]
        agree(len(panel),row['control_positions_eligible'],'S19 counts')
        for method,fn in [('min',min),('median',median),('max',max)]:
            agree(fn(rates),row['controls_net_change_'+method+'_pp'],'S19 rates')
    report['mitochondrial_pairs']={}
    for g in GROUPS:
        panel=[r for r in table('S22A') if r['group']==g and r['kind']=='control'
               and float(r['protein_margin'])==0 and r['qualified']=='True']
        for r in panel:
            agree(int(r['RNA_CDAP_opposed'])-int(r['RNA_MaxQuant_opposed']), r['net_reduction_n'],'S22 counts')
        report['mitochondrial_pairs'][g]=len({tuple(sorted([r['gene1'],r['gene2']])) for r in panel})
    digest=table('S24')
    require(len(digest)==96,'Digest branches')
    for r in digest:
        require(opposed(float(r['baseline_log2']),float(r['restricted_log2']))==(r['strict_sign_reversal']=='True'),
                'Restriction sign mismatch')
    report['digest_reversals']={k:[r['contrast'] for r in digest if r['branch']==k and r['strict_sign_reversal']=='True']
                                for k in sorted({r['branch'] for r in digest})}
    report['checked_rows']={'S16':len(s16),'S20':len(s20),'S19B':len(table('S19B')),'S1_BY':42,'S2_BY':36}
    write_json(output/'checks/paired_endpoints.json',report)
    display=[]
    for g,pair in itertools.product(GROUPS,PAIRS):
        r=result[g,pair]
        display.append([r['n_complete'],'−'.join(pair),r['RNA_CDAP_opposite'],r['RNA_MaxQuant_opposite'],
                        r['opposite_with_CDAP_only'],r['opposite_with_MaxQuant_only'],
                        r['CDAP_MaxQuant_opposite'],f"{r['net_reduction_pp']:+.1f}"])
    return display
