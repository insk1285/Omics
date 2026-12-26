import sys; sys.path.insert(0, "/home/user/omics/real_data")
import numpy as np, pandas as pd, idmap, upstream, upstream_null
refs="/tmp/work/refs"
hgnc=idmap.load_hgnc(refs+"/hgnc_complete_set.txt"); net=upstream.load_collectri(refs,set(hgnc.symbol))
for f in sys.argv[1:]:
    symt=pd.read_csv(f,sep="\t"); uni=set(symt.dropna(subset=["log2fc"]).gene_id)
    rng=np.random.default_rng(99); res=[]
    for i in range(20):
        fake=upstream_null.randomized(net,uni,rng,by_degree=True)
        r0=upstream.upstream(symt,fake)
        r=upstream.degree_null(r0,symt,fake,seed=1000+i)
        pred=(r.overlap_q<.05)&(r.state!="")
        spec=pred&(r.degnull_overlap_q<.05)&(r.degnull_z_q<.05)
        res.append((int(pred.sum()),int(spec.sum()), float((r.degnull_z_p<.05).mean()) if len(r) else 0))
    a=np.array(res); print(f.split('/')[-1], "fake-net predicted mean",a[:,0].mean(),"specific mean",a[:,1].mean(),"max",a[:,1].max(),"frac raw z_p<.05",a[:,2].mean().round(3))
