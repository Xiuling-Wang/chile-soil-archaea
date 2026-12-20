"""Regenerate supporting data. Run with one argument, the output directory."""
from pathlib import Path
from statistics import mean, median
import csv, sys
src=Path(__file__).resolve().parent
out=Path(sys.argv[1])
out.mkdir(exist_ok=True,parents=True)
def read(path,sep='\t'):
    with path.open(encoding='utf-8-sig') as h:
        return list(csv.DictReader(h,delimiter=sep))
def save(name,header,rows):
    with (out/(name+'.tsv')).open('w',newline='',encoding='utf-8') as h:
        w=csv.writer(h,delimiter='\t',lineterminator='\n')
        # Keep the SILVA source key for selection and use the accepted spelling in the tables.
        def display(row):
            return [v.replace('Nitrocosmicus','Nitrosocosmicus') if isinstance(v,str) else v for v in row]
        w.writerow(display(header))
        w.writerows(display(row) for row in rows)
    print(name,len(rows))

from collections import defaultdict
path=src.parent/'data'
raw=read(path/'file_A.txt')
non=next(x for x in raw if x['asv_id']=='NON_ARCHAEAL_TOTAL')
arc=[x for x in raw if x['Kingdom']=='Archaea']
ex={x['library']:int(x['unassigned'])+int(x['eukaryotic']) for x in read(src/'inputs/outside_domains.tsv')}
keys=read(src/'inputs/soil.tsv')
controls=[k for k in non if '_NC_' in k or k.startswith(('NC_','NTC_'))]
assert len(controls)==27
clean=[x for x in arc if not any(int(x[c]) for c in controls)]
groups=[('Phylum',['Crenarchaeota','Thermoplasmatota']),('Class',['Nitrososphaeria','Halobacteria','Thermoplasmata','Bathyarchaeia','Thermoprotei']),('Order',['Methanomassiliicoccales','Nitrososphaerales','Nitrosotaleales','Group_1.1c']),('Genus',['Candidatus_Nitrososphaera','Candidatus_Nitrocosmicus','Candidatus_Nitrosotalea'])]
taxa=[(rank,t)for rank,ts in groups for t in ts]
pairs,libs,ranks=[],[],[]
ab=defaultdict(list)
for x in keys:
    pos=[x['site'],int(x['pit'][-1]),x['depths_cm'].replace('_','–')]
    row=pos[:]
    for pool in ('iDNA','eDNA'):
        k=x[pool]
        num=sum(int(t[k])for t in arc)
        den=num+int(non[k])-ex[k]
        row.extend([k,num,den,100*num/den,'Yes' if num>=202 else 'No'])
        if num<202: continue
        fractions=[100*sum(int(t[k]) for t in arc if t[rank]==name)/num for rank,name in taxa]
        libs.append([*pos,pool,k,num,*fractions])
        if x['site']=='LC':
            for label,data in [('Original',arc),('Filtered',clean)]:
                total=sum(int(t[k]) for t in data)
                assert total>0
                for genus in sorted(set(t['Genus'] for t in arc)-{'','Not_applicable'}):
                    ab[pool,label,genus].append(100*sum(int(t[k]) for t in data if t['Genus']==genus)/total)
    pairs.append(row+['Yes' if row[11]>row[6] else 'Tie' if row[11]==row[6] else 'No'])
assert len(pairs)==60 and len(libs)==95 and sum(r[-1]=='Yes' for r in pairs)==50
eligible=[r for r in pairs if r[7]==r[12]=='Yes']
assert len(eligible)==39 and sum(r[-1]=='Yes' for r in eligible)==37
save('Paired_shares',['Site','Profile','Depth (cm)']+[p+' '+h for p in ('iDNA','eDNA') for h in ('sample ID','archaeal reads','prokaryotic reads','archaea (%)','≥202 archaeal reads')]+['Higher in eDNA'],pairs)
save('Taxon_library',['Site','Profile','Depth (cm)','DNA pool','Sample ID','Archaeal reads']+[t.replace('_',' ')+' (%)' for k,t in taxa],libs)
summary=[]
for s in ('All','AZ','SG','LC','NA'):
    for p in ('Both','iDNA','eDNA'):
        for d in (['All'] if s=='All' else ['All','0–5','5–10','10–20','20–40','40–60']):
            sel=[r for r in libs if (s=='All' or r[0]==s) and (p=='Both' or r[3]==p) and (d=='All'or r[2]==d)]
            if sel:
                for j,(rank,t) in enumerate(taxa):
                    vs=[r[6+j] for r in sel]
                    summary.append([s,p,d,len(vs),rank,t.replace('_',' '),sum(x>0 for x in vs),mean(vs)])
save('Taxon_means',['Site','DNA pool','Depth (cm)','Libraries (n)','Rank','Taxon','Detected (n)','Mean (%)'],summary)
for p in ('iDNA','eDNA'):
    for label in ('Original','Filtered'):
        data=sorted([(mean(v),g,len(v)) for (q,z,g),v in ab.items() if q==p and label==z],reverse=True)
        print(p,label,data[0])
        for m,g,n in data:
            if m or any(mean(ab[p,z,g]) for z in ('Original','Filtered')):
                ranks.append(['LC',p,label,n,g.replace('_',' '),m,1+sum(t[0]>m for t in data) if m else None])
save('LC_genera',['Site','DNA pool','Filter','Libraries (n)','Classified genus','Mean (%)','Rank'],ranks)
