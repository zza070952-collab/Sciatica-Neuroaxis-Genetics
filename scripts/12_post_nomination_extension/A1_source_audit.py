from pathlib import Path
import csv
from openpyxl import load_workbook
root=Path.cwd(); w=load_workbook(root/'work/A1_Stanaway.xlsx',read_only=True,data_only=True)
region=list(csv.DictReader(open(root/'results/locus/A1_region_definition.tsv'),delimiter='\t'))[0]
columns=[(2,1,2,38),(3,1,2,38),(13,3,5,38),(17,5,6,37),(21,5,6,37),(23,3,4,37),(24,3,4,37)]
oo=root/'results/locus'
with open(oo/'A1_public_table_coverage.tsv','w',newline='') as f,open(oo/'A1_prior_EUR_significant_regional_rows.tsv','w',newline='') as g:
    out=csv.writer(f,delimiter='\t');out.writerow(['supplement','sheet','build','position_rule','matches','excel_rows'])
    detail=csv.writer(g,delimiter='\t');detail.writerow(['sheet','excel_row','rsid','GRCh38_pos','a1','a2','GWAS_P','beta','se','freq1'])
    for sheet,chrom,pos,b in columns:
        s=w.worksheets[sheet];lo=int(region[f'build{b}_start']);hi=int(region[f'build{b}_end'])
        hits=[(i,rec) for i,rec in enumerate(s.values,1) if rec[chrom]==18 and isinstance(rec[pos],(int,float)) and lo<=rec[pos]<=hi]
        out.writerow([sheet,s.title,b,'lead/associated variant position or annotated gene start in fixed region',len(hits),';'.join(str(i) for i,_ in hits)])
        if sheet==3:
            for i,r in hits:detail.writerow([s.title,i,r[3],r[2],*r[4:10]])
