"""Independent comparison of a downloaded result archive with the paper workbook."""
import sys, zipfile, openpyxl, numpy as np, pandas as pd
if not __debug__:
    raise RuntimeError("Run without -O. The tests use assertions.")
z=zipfile.ZipFile(sys.argv[1])
w=openpyxl.load_workbook(sys.argv[2],read_only=True,data_only=True)
def ref(i):
    it=w['TableS'+str(i)].values
    next(it)
    cols=next(it)
    return pd.DataFrame([r for r in it if r[0] and not str(r[0]).startswith('Note.')],
                         columns=cols).dropna(axis=1,how='all')
def tab(name):
    return pd.read_csv(z.open(name+'.csv'))
def close(x,y,tol=1e-6):
    np.testing.assert_allclose(np.asarray(x,float),np.asarray(y,float),atol=tol,rtol=0,equal_nan=True)
def aligned(x,y):
    assert x.index.is_unique and set(x.index)==set(y.index) and len(x)==len(y)
    return x.loc[y.index]
def label(s):
    return s.replace(' ','_')
assert not z.testzip()
samples=tab('samples')
assert set(samples.sample_id)==set(ref(3).iloc[:,0]) and len(samples)==30
print('PASS S3 sample IDs')
for i in range(4,8):
    a=ref(i)
    a=a.set_index(a.columns[0])
    x=aligned(tab('S'+str(i)).set_index('ID'),a)
    assert set(x.columns)==set(a.columns)
    close(x[a.columns],a,5.001e-5 if i==7 else 1e-7)
    print('PASS S'+str(i),a.shape)
gold=ref(8).set_index('Protein ID')
count=tab('S9').set_index('stage')
total=0
for i,(name,up,down,n) in enumerate(ref(9).values):
    key=label(name)
    expected=gold.iloc[:,i*8:i*8+8].dropna(subset=[gold.columns[8*i]])
    data=aligned(tab('S8_'+key).set_index('ID'),expected)
    total+=len(data)
    for j,col in enumerate(['logFC','AveExpr','t','P.Value','adj.P.Val','B_fixed_prior']):
        close(data[col],expected.iloc[:,j],1e-10 if j in (3,4) else 1e-6)
    assert (data.regulation.replace({'Upregulated':'B73-enriched','Downregulated':'Y12-enriched'})==expected.iloc[:,6]).all()
    print("Native B differences > 1e-6", int((abs(data.B-expected.iloc[:,5])>1e-6).sum()))
    assert (data.B73_retained==~expected.iloc[:,7].str.startswith("Y12-only")).all()
    assert (data.Y12_retained==~expected.iloc[:,7].str.startswith("B73-only")).all()
    close(count.loc[key],[len(data),up,down,n],0)
    print('PASS S8/S9',name,len(data),n)
print('Total tests',total)
ora=tab('significant').set_index(['stage','direction','term'])
keys=set()
for i,group in [(10,'B73'),(11,'Y12')]:
    for r in ref(i).values:
        key=(label(r[0]),group,r[1])
        keys.add(key)
        a=ora.loc[key]
        close([a.p,a.adjusted,a.hits],[r[5],r[6],r[8]],1e-10)
        assert set(a.proteins.split('/'))==set(r[9].split('/'))
        assert r[3]==f'{a.hits}/{a.mapped}' and r[4]==f'{a["size"]}/{a.total}'
assert keys==set(ora.index) and len(keys)==len(ora)
print('PASS S10/S11',len(keys))
hits=tab('GSEA_hits')
g=tab('GSEA_summary').set_index(['stage','term'])
details=ref(13)
assert len(hits)==len(details)
assert g.index.is_unique and len(g)==6
for r in ref(12).values:
    k=label(r[2])
    a=g.loc[(k,r[0])]
    close([a.ranked,a.hits,a.leading_edge,a.ES],r[[3,5,6,7]])
    b=details[(details.Comparison==r[2])&(details.iloc[:,0]==r[0])]
    y=hits[(hits.stage==k)&(hits.term==r[0])]
    assert set(b['Protein ID'])==set(y.ID)
    assert set(b.loc[b['Leading-Edge']=='Yes','Protein ID'])==set(y.loc[y.leading_edge,'ID'])
    ordered=y.set_index("ID").loc[b['Protein ID']]
    close(ordered.logFC,b.log2FC)
    close(ordered.adjusted,b["adj.P.Val"],1e-10)
    ranking=tab("S8_"+k).logFC.sort_values(ascending=False).to_numpy()
    close(ranking[b["Rank"].to_numpy(dtype=int)-1],ordered.logFC,1e-10)
    close(ordered["rank"],b["Rank"],0)
    assert a.permutations==50000
    close(a.NES,r[8],5.001e-5)  # workbook reports NES to four decimals
    close(a.P,r[9],1e-12)
    print('PASS S12/S13 ES, NES, P, ranks and core',k,r[0],a.ES,a.NES,a.P)
print('PASS all hit ranks',len(hits))
for part,exp in [('Root',[43.1,12.6]),('Shoot',[47.2,18.9])]:
    pcs=tab('PCA_'+part).filter(regex=r'^PC[0-9]+$')
    close((100*pcs.var()/pcs.var().sum()).iloc[:2],exp,0.051)
    print('PASS PCA',part)
