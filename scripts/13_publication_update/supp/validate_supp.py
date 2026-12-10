"""Independent second renderer, missingness assertions and export checks. Does not change the inputs or outputs."""
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse, csv, hashlib, json, subprocess
import fitz
import numpy as np
import pandas as pd
from PIL import Image
from xml.etree import ElementTree as ET

def main():
    p=argparse.ArgumentParser()
    for name in ['inputs','figures','baseline','revised','qc-dir']:p.add_argument('--'+name,required=True,type=Path)
    p.add_argument('--pdftoppm',default='pdftoppm');a=p.parse_args();a.qc_dir.mkdir(exist_ok=True,parents=True)
    def rd(s):return pd.read_csv(a.inputs/(s+'.tsv'),sep='\t')
    def close(actual,expected,atol=1e-10):np.testing.assert_allclose(actual,expected,atol=atol,rtol=0)
    d=rd('S22_estimates');base=d[d.analysis=='primary'];assert len(base)==2 and set(base.N_cells)=={800,849}
    close(base.BH_q,[.56449,.56449]);assert len(d[d.analysis=='LODO'])==10 and d.beta.isna().sum()==3
    six=d[d.analysis!='LODO'];assert len(six)==6 and all(six.BH_q>.05) and all((six.beta-1.96*six.SE<0)&(six.beta+1.96*six.SE>0))
    assert d.loc[d.beta.isna(),'status'].str.contains('collinear').all() and d.loc[d.beta.isna(),'BH_q'].isna().all()
    q=rd('S21_QTL');assert len(q)==7 and q.susie_PP4.count()==1
    assert sum(q.susie_status=='COMPLETED_NO_SIGNAL_PAIR')==1 and sum(q.susie_status=='NOT_RUN_ORIGINAL_SELECTION')==5
    close(q.loc[q.dataset_id=='QTD000021','abf_PP4'],[.887804266011851])
    close(q.loc[q.dataset_id=='QTD000021','susie_PP4'],[.973238912340367])
    close(q.loc[q.dataset_id=='QTD000021','clean_PP4'],[.888411289326159])
    s=rd('S21_shared').iloc[0];assert (s.GWAS_cs_n,s.QTL_cs_n)==(21,20)
    assert (s.aligned_effect,s.aligned_other)==('T','C') and s.gwas_beta>0 and s.qtl_aligned_beta>0 and .6888<s.conditional_on_H4_SNP_PP<.6889
    l=rd('S21_LD');a1=l[l.partner=='rs579636'].set_index('reference');assert pd.isna(a1.r2['FUSION_EUR'])
    assert a1.r2['MAGMA_EUR']==a1.r2['MAGMA_FIN_nested']==1 and len(l)==15
    assert l.loc[l.partner!='rs579636','r2'].dropna().max()<.006
    assert rd('S21_context_coverage').set_index('gene').loc['GFPT1','strong']==5
    assert rd('S21_genes').coloc_status.str.startswith('not tested').sum()==4
    rgb=lambda img:hashlib.sha256(img.convert('RGB').tobytes()).hexdigest()
    with TemporaryDirectory() as folder:
        loc=Path(folder)
        for key,src in [('old',a.baseline),('new',a.revised)]:
            subprocess.run([str(a.pdftoppm),'-q','-r','96','-png',str(src),str(loc/key)],check=True)
        old=sorted(loc.glob('old-*.png'));new=sorted(loc.glob('new-*.png'))
        assert len(old)==23 and len(new)==27
        with (a.qc_dir/'poppler_page_comparisons.tsv').open('w',encoding='utf-8',newline='') as out:
            w=csv.writer(out,delimiter='\t');w.writerow(['baseline_page','updated_page','old_RGB_sha256','updated_RGB_sha256','status','dpi'])
            for i,path in enumerate(old):
                j=i if i<20 else i+2
                with Image.open(path) as op, Image.open(new[j]) as npic:
                    oh,nh=rgb(op),rgb(npic);assert op.size==npic.size and oh==nh,(i,oh,nh)
                w.writerow([i+1,j+1,oh,nh,'IDENTICAL',96])
    exports={}
    for n,pcount in [(21,6),(22,5)]:
        stem='FigureS'+str(n);pdf=fitz.open(a.figures/(stem+'.pdf'))
        blocks=pdf[0].get_text('dict')['blocks']
        spans=[s for b in blocks if 'lines' in b for lin in b['lines'] for s in lin['spans']]
        combined=' '.join(s['text'] for s in spans)
        titles=[chr(65+i) for i in range(pcount)]
        for token in titles:assert any(s['text'].strip()==token for s in spans),(n,token)
        assert all(s['bbox'][0]>=-.5 and s['bbox'][1]>=-.5 and s['bbox'][2]<pdf[0].rect.width+.5 and s['bbox'][3]<pdf[0].rect.height+.5 for s in spans)
        pix=Image.open(a.figures/(stem+'.tif'));dpi=list(map(float,pix.info['dpi']));assert pix.tag_v2[259]==5 and np.allclose(dpi,[600,600],atol=.1)
        xml=ET.parse(a.figures/(stem+'.svg'));cnt=len(list(xml.iter('{http://www.w3.org/2000/svg}text')));assert cnt>50
        exports[stem]={'width_px':pix.width,'height_px':pix.height,'dpi':dpi,'tiff_compression':'LZW','min_font_pt':round(min(s['size'] for s in spans),2),'editable_svg_text':cnt,'graphics_width_mm':round(pdf[0].rect.width/72*25.4,2),'off_page_text':0}
        if n==21:
            for term in ['0.88780','0.88841','0.9732','0.6888','No pair','Not run','NA','5/7']:assert term in combined,term
        else:
            for term in ['0.564','NE','15,704','1,837','5 donors','0.934']:assert term in combined,term
        pix.close();pdf.close()
    summary={'baseline_pages_unchanged_MuPDF_120dpi':23,'baseline_pages_unchanged_Poppler_96dpi':23,'updated_pages':27,'original_methods_physical_pages':[23,24,25],'new_methods_physical_pages':[26,27],'S21_panels':6,'S22_panels':5,'discovery_or_wetlab_refit':False,'missing_states_retained':True,'exports':exports}
    (a.qc_dir/'supplementary_QC.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
