"""Assemble independently memory-bounded Artifact Tool sheet exports and reconcile every authored cell."""
from copy import deepcopy
import hashlib,json,zipfile,re,sys,csv,math
from lxml import etree as E
import openpyxl
from pathlib import Path
from prepare_tables import OUT,T
N='http://schemas.openxmlformats.org/spreadsheetml/2006/main';R='http://schemas.openxmlformats.org/officeDocument/2006/relationships';P='http://schemas.openxmlformats.org/package/2006/relationships';C='http://schemas.openxmlformats.org/package/2006/content-types'
qn=lambda ns,k:'{'+ns+'}'+k
def x(z,p): return E.fromstring(z.read(p))
def output(z,p,el): z.writestr(p,E.tostring(el,encoding='UTF-8',xml_declaration=True,standalone=True))
def assemble():
 tmp=T/'sheets'; book_path=OUT/'journal_upload'/'Additional_file_2_Key_computational_results.xlsx';count=0
 with zipfile.ZipFile(book_path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=4) as z:
  with zipfile.ZipFile(tmp/'sheet0.xlsx') as t:
   w=x(t,'xl/workbook.xml'); ss=w.find(qn(N,'sheets'));ss.clear()
   rel=x(t,'xl/_rels/workbook.xml.rels');ct=x(t,'[Content_Types].xml')
   for child in list(rel):
    if child.get('Type').endswith('/worksheet'):rel.remove(child)
   for child in list(ct):
    if child.get('PartName','').startswith(('/xl/tables/','/xl/worksheets/')):ct.remove(child)
   styles=t.read('xl/styles.xml')
   for fp in ['xl/styles.xml','xl/theme/theme1.xml','xl/sharedStrings.xml','_rels/.rels']:z.writestr(fp,t.read(fp))
  for j in range(15):
   s=j+1; meta=json.loads((tmp/f'sheet{j}.json').read_text(encoding='utf8'));name=meta['name']
   with zipfile.ZipFile(tmp/f'sheet{j}.xlsx') as t:
    check_style=x(t,'xl/styles.xml');plain=E.fromstring(styles);xfs=check_style.find(qn(N,'cellXfs'));norm=plain.find(qn(N,'cellXfs'))
    assert all(E.tostring(a)==E.tostring(b) for a,b in zip(xfs,norm)) and len(xfs) in (len(norm),len(norm)+1)
    boolean_style=len(xfs)>len(norm)
    if boolean_style:assert 'xfComplement' in E.tostring(xfs[-1]).decode()
    assert len(x(t,'xl/sharedStrings.xml'))==0,'Shared strings need remapping'
    rid='rSheet'+str(s);sh=E.SubElement(ss,qn(N,'sheet'),name=name,sheetId=str(s));sh.set(qn(R,'id'),rid)
    target=f'/xl/worksheets/sheet{s}.xml';E.SubElement(rel,qn(P,'Relationship'),Id=rid,Type=R+'/worksheet',Target=target);E.SubElement(ct,qn(C,'Override'),PartName=target,ContentType='application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml')
    data=t.read('xl/worksheets/sheet1.xml')
    if boolean_style:data=data.replace(b' s="5"',b' s="0"')  # stored boolean values stay boolean, no feature-property-bag dependency
    # A real numeric zero is never substituted for a missing result.
    z.writestr(target[1:],data)
    sr=x(t,'xl/worksheets/_rels/sheet1.xml.rels')
    for q in sr:
     assert q.get('Type').endswith('/table');tb=x(t,q.get('Target').lstrip('/'));count+=1;tb.set('id',str(count));new=f'/xl/tables/table{count}.xml';q.set('Target',new)
     E.SubElement(ct,qn(C,'Override'),PartName=new,ContentType='application/vnd.openxmlformats-officedocument.spreadsheetml.table+xml');output(z,new[1:],tb)
    output(z,f'xl/worksheets/_rels/sheet{s}.xml.rels',sr)
  E.SubElement(w,qn(N,'calcPr'),calcMode='autoNoTable',iterate='1',iterateCount='100',iterateDelta='0.001')
  output(z,'xl/workbook.xml',w);output(z,'[Content_Types].xml',ct);output(z,'xl/_rels/workbook.xml.rels',rel)
 with zipfile.ZipFile(book_path) as z:assert z.testzip() is None
 cfg=json.loads((T/'payload.json').read_text(encoding='utf8'))
 sources=[('Index',[{'label':'Supplementary computational results','rows':cfg['index']}])]+list(cfg['groups'].items())
 check=[];w=openpyxl.load_workbook(book_path,read_only=True)
 assert len(w.sheetnames)==15 and w.sheetnames==[a for a,b in sources]
 for j,(name,bs) in enumerate(sources):
  r=iter(w[name].values);reads=0;nnums=0;missing=0;maxdiff=0
  for k,b in enumerate(bs):
   while True:
    row=next(r);reads+=1
    if any(i is not None for i in row):break
   assert row[0]==b['label'],(name,reads,b['label'])
   head=next(r);reads+=1
   if 'columns' in b:assert list(head[:len(b['columns'])])==b['columns'],(name,reads,head)
   for ref in b['rows']:
    actual=next(r);reads+=1
    for c,v in enumerate(ref):
     o=actual[c] if c<len(actual) else None
     if v is None:missing+=1;assert o is None,(name,reads,c,o)
     elif isinstance(v,(int,float)) and not isinstance(v,bool):
      nnums+=1; assert type(o) in (int,float) and math.isclose(float(o),float(v),rel_tol=1e-14,abs_tol=0),(name,reads,c,v,o)
      maxdiff=max(maxdiff,abs(o-v))
     else:
      assert o==v or (v=='' and o is None),(name,reads,c,v,o)
      if isinstance(o,str):assert not re.search(r'\bwestern blot|immunoblot|WB_Raw|/home/|/mnt/DATA|C:\\Users',o,re.I),(name,reads,c)
  check.append([name,sum(len(b['rows']) for b in bs),len(bs),nnums,missing,maxdiff,'PASS'])
 with (OUT/'audit'/'Additional2_cell_reconciliation.tsv').open('w',encoding='utf8',newline='') as o:
  wr=csv.writer(o,delimiter='\t');wr.writerow(['sheet','data_records','table_blocks','numeric_cells_checked','missing_cells_checked','largest_absolute_roundtrip_difference','status']);wr.writerows(check)
 print('Reopened, data checks',len(check),sum(a[1] for a in check),count,book_path.stat().st_size)
if __name__=='__main__':assemble()
