"""Create a review copy with native tables and in-line panels from the built paper."""
import re
import sys
from pathlib import Path
from docx import Document
from docx.shared import Pt, RGBColor, Mm
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.opc.constants import RELATIONSHIP_TYPE as RT

root=Path(sys.argv[1])
parts=(root/'manuscript.md').read_text(encoding='utf-8').strip().split('\n\n')
assert len(parts)==84 and parts[83].startswith('1. ')
doc=Document()
sec=doc.sections[0]
sec.page_height=Mm(297)
sec.page_width=Mm(210)
sec.top_margin=Mm(18)
sec.bottom_margin=Mm(18)
sec.left_margin=Mm(21)
sec.right_margin=Mm(21)
sec.footer_distance=Mm(8)
def color(s):
    return RGBColor.from_string(s)
def font(obj,name,size,shade='151B20',bold=False):
    obj.font.name=name
    obj.font.size=Pt(size)
    obj.font.color.rgb=color(shade)
    obj.font.bold=bold

body=doc.styles['Normal']
font(body,'Cambria',11.25)
body.paragraph_format.space_after=Pt(6)
body.paragraph_format.line_spacing=1.12
body.paragraph_format.widow_control=True
for name,size,shade in [('Title',23,'000000'),('Heading 1',16,'14384A'),('Heading 2',12.5,'1F4555')]:
    sty=doc.styles[name]
    font(sty,'Calibri',size,shade,True)
    sty.paragraph_format.space_before=Pt(7)
    sty.paragraph_format.space_after=Pt(5)
    for b in sty.element.xpath('.//w:pBdr'):
        b.getparent().remove(b)
    for el in sty.element.xpath('.//w:spacing[@w:val]'):
        el.getparent().remove(el)
    for el in sty.element.xpath('.//w:rFonts'):
        for a in list(el.attrib):
            if 'theme' in a.lower():del el.attrib[a]

p=sec.footer.paragraphs[0]
p.alignment=2
font(p.add_run('SDHC and SDHD in hepatocellular carcinoma     /     '),'Calibri',9,'536672')
field=OxmlElement('w:fldSimple')
field.set(qn('w:instr'),'PAGE')
p._p.append(field)

def hyperlink(p,title,href):
    rel=p.part.relate_to(href,RT.HYPERLINK,is_external=True)
    item=OxmlElement('w:hyperlink')
    item.set(qn('r:id'),rel)
    rr=OxmlElement('w:r')
    pr=OxmlElement('w:rPr')
    col=OxmlElement('w:color')
    col.set(qn('w:val'),'075F79')
    pr.append(col)
    size=OxmlElement('w:sz')
    size.set(qn('w:val'),'19')
    pr.append(size)
    rr.append(pr)
    txt=OxmlElement('w:t')
    txt.text=title
    rr.append(txt)
    item.append(rr)
    p._p.append(item)

def rich(p,t,size=11.25,face='Cambria',shade='151B20'):
    for piece in re.split(r'(\*\*[^*]+\*\*|\*[^*]+\*|\[[^\]]+\]\(https?://[^)]+\))',t):
        if not piece:continue
        if '](' in piece:
            a,b=piece[1:-1].split('](',1)
            if a=='Article' and 'doi.org/' in b:a='doi.org/'+b.split('doi.org/')[1]
            hyperlink(p,a,b)
        else:
            run=p.add_run(piece.strip('*'))
            font(run,face,size,shade,piece.startswith('**'))
            run.italic=piece.startswith('*') and not piece.startswith('**')

def matrix(i):
    rows=[[x.strip() for x in r.strip('|').split('|')] for r in parts[i].splitlines()]
    del rows[1]
    widths={16:[.255,.345,.4],35:[.195,.119,.125,.135,.257,.169],39:[.078,.087,.12,.104,.108,.123,.154,.126]}[i]
    tb=doc.add_table(rows=0,cols=len(widths))
    tb.autofit=False
    tb.alignment=1
    for j,k in enumerate(widths):tb.columns[j].width=Mm(168*k)
    for n,values in enumerate(rows):
        tr=tb.add_row()
        prop=tr._tr.get_or_add_trPr()
        prop.append(OxmlElement('w:cantSplit'))
        if n==0:prop.append(OxmlElement('w:tblHeader'))
        for j,(cell,v) in enumerate(zip(tr.cells,values,strict=True)):
            cell.width=Mm(168*widths[j])
            cell.vertical_alignment=1
            sh=OxmlElement('w:shd')
            shade='20465A' if n==0 else ('D6EBE9' if i in (35,39) and n in (3,9) else ('F0F4F6' if n%2 else 'FBFCFD'))
            sh.set(qn('w:fill'),shade)
            cell._tc.get_or_add_tcPr().append(sh)
            pp=cell.paragraphs[0]
            pp.alignment=0 if i==16 or j==0 else 1
            pp.paragraph_format.line_spacing=1.01
            pp.paragraph_format.space_before=Pt(3.5)
            pp.paragraph_format.space_after=Pt(3.5)
            font(pp.add_run(v),'Calibri',9.2 if i!=35 else 9,'FFFFFF' if not n else '122F3C',not n or (j==0 and i==16))

def block(i):
    t=parts[i]
    if t.startswith('|'):
        matrix(i)
    elif t.startswith('#'):
        level=len(t)-len(t.lstrip('#'))
        p=doc.add_paragraph(t.lstrip('# '),style={1:'Title',2:'Heading 1',3:'Heading 2'}[level])
        if level==1:
            p.paragraph_format.space_before=Pt(36)
            p.paragraph_format.space_after=Pt(26)
    elif t.startswith('!['):
        path=root/t.split('](')[1].rstrip(')')
        p=doc.add_paragraph()
        p.alignment=1
        p.paragraph_format.space_before=Pt(5)
        p.paragraph_format.space_after=Pt(3)
        p.paragraph_format.keep_with_next=True
        p.add_run().add_picture(str(path),width=Mm(163))
    elif t.startswith('**'):
        p=doc.add_paragraph()
        p.paragraph_format.space_before=Pt(4)
        p.paragraph_format.line_spacing=1.04
        rich(p,t,10,'Calibri','183744')
        if t.startswith('**Table'):p.paragraph_format.keep_with_next=True
    else:
        p=doc.add_paragraph()
        rich(p,t,12 if i<=4 else 11.25)
        if i<=4:
            p.paragraph_format.line_spacing=1.28
            p.paragraph_format.space_after=Pt(12)

def page(indices):
    if indices[0]!=0: doc.add_page_break()
    for i in indices:block(i)

page(list(range(6)))
page(list(range(6,15)))
page(list(range(15,22)))
page(list(range(22,31)))
page(list(range(31,36))+[75,74])
page(list(range(36,42)))
page(list(range(42,49))+[77,76])
page([49,50,51,79,78,52,53,54])
page([55,81,80,56,57,58])
page(list(range(59,67)))
page(list(range(67,73))+[82])
for idx,ref in enumerate(parts[83].splitlines(),1):
    if idx==6:doc.add_page_break()
    p=doc.add_paragraph()
    p.paragraph_format.left_indent=Mm(7)
    p.paragraph_format.first_line_indent=Mm(-7)
    p.paragraph_format.line_spacing=1.03
    p.paragraph_format.space_after=Pt(4)
    rich(p,ref,9.75)
doc.core_properties.title=parts[0][2:]
doc.core_properties.author=''
doc.core_properties.last_modified_by=''
doc.core_properties.comments=''
doc.save(sys.argv[2])
