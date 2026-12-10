"""Append S21/S22 and two Methods sections. Copy the 23 baseline PDF pages without rasterizing them."""
import argparse
import hashlib
import io
from pathlib import Path
import re
import fitz
import matplotlib.font_manager as fm
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Paragraph
from xml.sax.saxutils import escape

def paragraphs(s):return [x.strip() for x in s.strip().split('\n\n') if x.strip()]
def fonts():
    for name,weight in [('SuppRegular','normal'),('SuppBold','bold')]:
        face=fm.findfont(fm.FontProperties(family='DejaVu Sans',weight=weight))
        pdfmetrics.registerFont(TTFont(name,face))
    pdfmetrics.registerFontFamily('SuppRegular',normal='SuppRegular',bold='SuppBold')
class Sheet:
    def __init__(self,size,kicker,foot):
        self.buf=io.BytesIO();self.w,self.h=size
        self.c=c=Canvas(self.buf,pagesize=size);c.setTitle('Additional file 1 | '+foot)
        self.ink='#253641';self.secondary='#576E79';self.accent='#23697A'
        c.setFillColor(HexColor(self.accent));c.setFont('SuppBold',8.7);c.drawString(39,self.h-38,kicker)
        c.setStrokeColor(HexColor('#C8D5DA'));c.setLineWidth(.65);c.line(39,self.h-47,self.w-39,self.h-47)
        c.line(39,36,self.w-39,36);c.setFillColor(HexColor(self.secondary));c.setFont('SuppRegular',8)
        c.drawString(39,22,'ADDITIONAL FILE 1');c.drawRightString(self.w-39,22,foot)
    def para(self,s,top,size,leading,bold=False,indent=39,bodyw=None,color=None):
        sty=ParagraphStyle('para',fontName='SuppBold' if bold else 'SuppRegular',fontSize=size,leading=leading,
                           textColor=HexColor(color or self.ink),splitLongWords=1,allowWidows=0)
        width=bodyw or self.w-2*indent; para=Paragraph(s,sty)
        _,h=para.wrap(width,800);para.drawOn(self.c,indent,self.h-top-h);return top+h
    def finish(self):
        self.c.showPage();self.c.save();return fitz.open(stream=self.buf.getvalue(),filetype='pdf')
def make_figure_page(n,size,src):
    sheet=Sheet(size,'SUPPLEMENTARY FIGURES     /     POST-NOMINATION ANALYSES',f'Figure S{n}')
    title,legend=(src/f'FigureS{n}_legend.md').read_text('utf-8').strip().split('. (A',1)
    title=title.split('|',1)[1].strip()
    top=sheet.para('Figure S'+str(n)+' | '+escape(title),57,14.2,17.3,True)
    art=fitz.open(src/f'FigureS{n}.pdf')
    # Fixed physique: 180-mm-native vector artwork. Never upscale a raster page.
    artw=510.24;arth=artw*(art[0].rect.height/art[0].rect.width)
    y=top+12;x=(size[0]-artw)/2
    legend=escape('(A'+legend)
    legend=re.sub(r'\(([A-F](?:,[A-F])?)\)',r'<b>(\1)</b>',legend)
    end=sheet.para(legend,y+arth+12,9,13.45)
    if end>size[1]-46:raise ValueError('Figure legend overflow, page '+str(n)+' '+str(end))
    under=sheet.finish();under[0].show_pdf_page(fitz.Rect(x,y,x+artw,y+arth),art,0);art.close()
    return under
def make_method(section,size,index):
    parts=section.split('\n',1)
    s=Sheet(size,'SUPPLEMENTARY METHODS     /     POST-NOMINATION ANALYSES',f'Methods extension {index} of 2')
    y=s.para(escape(parts[0].strip()),58,16.3,20.1,True)+14
    for block in paragraphs(parts[1]):
        if not block.startswith('## '):raise ValueError('Expected a methods subheading: '+block[:90])
        h,body=block[3:].split('\n',1)
        y=s.para(escape(h),y,10.7,14,True,color=s.accent)+3
        y=s.para(escape(body),y,9.7,14.45)+13
    if y>size[1]-36:raise ValueError('Method page overflow '+str((index,y)))
    return s.finish()
def rgbhash(page,dpi):
    p=page.get_pixmap(matrix=fitz.Matrix(dpi/72,dpi/72),colorspace=fitz.csRGB,alpha=False)
    return hashlib.sha256(p.samples).hexdigest()
def streamhash(page):
    return hashlib.sha256(page.read_contents()).hexdigest()
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for chunk in iter(lambda:f.read(1048576),b''):h.update(chunk)
    return h.hexdigest()
def main():
    p=argparse.ArgumentParser();p.add_argument('--baseline',type=Path,required=True);p.add_argument('--figures',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--qc-dir',type=Path,required=True);p.add_argument('--methods',type=Path,default=Path(__file__).with_name('supp_methods.md'));p.add_argument('--dpi',type=int,default=120);a=p.parse_args()
    if a.baseline.resolve()==a.out.resolve():raise ValueError('Cannot overwrite the baseline')
    a.out.parent.mkdir(exist_ok=True,parents=True);a.qc_dir.mkdir(exist_ok=True,parents=True)
    baseline_sha=sha(a.baseline);base=fitz.open(a.baseline)
    assert len(base)==23 and 'S1' in base[0].get_text() and 'METHODS' in base[20].get_text()
    size=(float(base[0].rect.width),float(base[0].rect.height))
    # Keep the full original page tree and inherited graphics resources; graft
    # the new author pages into a separate copy, not the old pages into a blank PDF.
    fonts();out=fitz.open(a.baseline)
    for n in [21,22]:
        new=make_figure_page(n,size,a.figures);out.insert_pdf(new,start_at=n-1);new.close()
    secs=re.split(r'(?m)^# ',a.methods.read_text('utf-8').strip())[1:];assert len(secs)==2
    for j,section in enumerate(secs,1):
        new=make_method(section,size,j);out.insert_pdf(new);new.close()
    out.set_toc([[1,'Supplementary Figures S1–S20',1],[1,'Supplementary Figure S21',21],[1,'Supplementary Figure S22',22],[1,'Original Supplementary Methods',23],[1,'Post-nomination regional and allele-aligned analyses',26],[1,'DRG gene-property analysis',27]])
    # A detached content credential authenticates only the old file, not this derivative.
    if 'Content Credentials' in out.embfile_names():
        out.embfile_del('Content Credentials')
        out.xref_set_key(out.pdf_catalog(),'AF','null')
    out.set_metadata({'title':'Additional file 1 | Supplementary figures and methods','subject':'Sciatica study: original supplement with two post-nomination follow-up analyses'})
    out.save(a.out,garbage=0);out.close()
    rev=fitz.open(a.out);assert len(rev)==27
    stats=[]
    for old in range(23):
        final=old if old<20 else old+2
        orig_rgb,new_rgb=rgbhash(base[old],a.dpi),rgbhash(rev[final],a.dpi)
        orig_stream,new_stream=streamhash(base[old]),streamhash(rev[final])
        assert orig_rgb==new_rgb and orig_stream==new_stream and base[old].rect==rev[final].rect,(old,final)
        stats.append([old+1,final+1,orig_rgb,new_rgb,orig_stream,new_stream,'IDENTICAL'])
    for n in [21,22,26,27]:
        rp=rev[n-1];px=rp.get_pixmap(matrix=fitz.Matrix(a.dpi/72,a.dpi/72),alpha=False)
        px.save(str(a.qc_dir/f'inserted_page_{n:02d}.png'))
        assert len(rp.get_text())>800
    hdr='original_page\trevised_page\toriginal_pixel_sha256\trevised_pixel_sha256\toriginal_stream_sha256\trevised_stream_sha256\tcomparison\n'
    (a.qc_dir/'pdf_page_comparisons.tsv').write_text(hdr+''.join('\t'.join(map(str,row))+'\n' for row in stats),encoding='utf-8')
    assert sha(a.baseline)==baseline_sha
    (a.qc_dir/'supp_pdf_QC.md').write_text(f'# Additional file 1: page-preservation audit\n\nBaseline: {baseline_sha}. Revised: {sha(a.out)}.\n\nAll 23 original pages matched in decoded PDF content-stream SHA-256, page geometry and every RGB byte after rendering at {a.dpi} dpi with MuPDF. The original 20 figure pages remain physical pages 1–20 (including protected 17–20). New vector figures S21/S22 are physical pages 21/22 with their own captions. Original Methods pages 21–23 are now pages 23–25; their printed pagination was not altered. Methods extensions are physical pages 26/27 and use section-specific footer labels. All four inserted pages were separately rendered for visual review. Physical PDF sequence: 27 pages. No changes were made to baseline files.\n',encoding='utf-8')
    rev.close();base.close()
    print('23 equal page renders and content streams; 27 pages total.',sha(a.out))
if __name__=='__main__':main()
