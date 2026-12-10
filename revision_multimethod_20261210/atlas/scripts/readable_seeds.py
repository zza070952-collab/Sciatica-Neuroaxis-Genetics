"""Convert the locally generated cNMF parameter dataframe NPZ into a reader-ready exact TSV."""
from pathlib import Path
import sys
import numpy as np,pandas as pd
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('.')
path=root/'work/cnmf/adult/cnmf_tmp/adult.nmf_params.df.npz'
if not path.is_file():path=root/'review/provenance/adult.nmf_params.df.npz'
x=np.load(path,allow_pickle=True)
d=pd.DataFrame(x['data'],columns=x['columns'],index=x['index'])
assert len(d)==250 and len(d.groupby('n_components'))==5 and d.groupby('n_components').size().eq(50).all()
d=d[['n_components','iter','nmf_seed']].copy()
tmp=root/'work/cnmf/adult/cnmf_tmp'
if tmp.is_dir():
 d['official_spectra_present']=[(tmp/f'adult.spectra.k_{k}.iter_{i}.df.npz').is_file() for k,i in zip(d.n_components,d.iter)]
 assert d.official_spectra_present.all()
d.to_csv(root/'review/provenance/cnmf_250_actual_seeds.tsv',sep='\t',index=False,lineterminator='\n')
