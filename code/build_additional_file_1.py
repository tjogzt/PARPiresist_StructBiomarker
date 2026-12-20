#!/usr/bin/env python3
"""Build the single Additional file 1 PDF (mapping + Notes 1-3 + Figs S1-S4 + Tables S1-S34)
and copy the four large tables (S12, S21, S32, S34) as machine-readable CSVs (Additional files 2-5)."""
import sys, re, html, shutil
from pathlib import Path
import pandas as pd, numpy as np
import fitz
from reportlab.lib.pagesizes import A4, landscape
from reportlab.lib.units import inch
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.enums import TA_LEFT, TA_CENTER
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, PageBreak, Image, LongTable, TableStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

ROOT=Path('/Users/taozhu/jcode/PARPiresist_StructBiomarker')
SP=ROOT/'submission_preparation'; MM=SP/'my_manuscript'; TF=MM/'tables_final'; GF=MM/'figures_final'; TMP=ROOT/'results/enhance_005/build_tmp'; TMP.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(SP))
from rebuild_submission_exports import SUPP_CAPTIONS
# Fonts
FONT='DejaVu'; FONTB='DejaVu-Bold'
pdfmetrics.registerFont(TTFont(FONT,'/opt/anaconda3/lib/python3.12/site-packages/matplotlib/mpl-data/fonts/ttf/DejaVuSans.ttf'))
pdfmetrics.registerFont(TTFont(FONTB,'/opt/anaconda3/lib/python3.12/site-packages/matplotlib/mpl-data/fonts/ttf/DejaVuSans-Bold.ttf'))
pdfmetrics.registerFontFamily(FONT,normal=FONT,bold=FONTB,italic=FONT,boldItalic=FONTB)
ss=getSampleStyleSheet()
def PS(name,size=9,leading=None,align=TA_LEFT,space_after=4,wordWrap=None):
    return ParagraphStyle(name,parent=ss['Normal'],fontName=FONT,fontSize=size,leading=(leading or size*1.25),alignment=align,spaceAfter=space_after,wordWrap=wordWrap or 'LTR')
title_st=PS('title',16,21,TA_CENTER,8); sub_st=PS('sub',10.5,14,TA_CENTER,6); body_st=PS('body',9.0,12.2,TA_LEFT,5); small_st=PS('small',7.8,10,TA_LEFT,4)
cap_st=PS('cap',9.2,12.4,TA_LEFT,5); note_st=PS('note',9.0,12.4,TA_LEFT,9)
# figure legends from manuscript
ms=(MM/'MANUSCRIPT_FULL_LENGTH.md').read_text()
figcaps={}
for line in ms.splitlines():
    m=re.match(r'^\*\*(Additional file 1: Fig\. (S\d)\..*?)\*\*(.*)$',line)
    if m:
        figcaps[m.group(2)]=(m.group(1)+m.group(3)).strip()
# remove markdown bold/italic markers from captions if any
def clean(t): return t.replace('*','')
# large table mapping
LARGE={'S12':('Additional file 2','Additional_file_2_Table_S12_VUS_predictions.csv','5,238 VUS predictions, 29 columns'),
       'S21':('Additional file 3','Additional_file_3_Table_S21_SGE_variant_predictions.csv','1,837 SGE variant predictions, 20 columns'),
       'S32':('Additional file 4','Additional_file_4_Table_S32_FoldX_SGE_variant_predictions.csv','154 FoldX-SGE variant predictions, 21 columns'),
       'S34':('Additional file 5','Additional_file_5_Table_S34_SGE_variant_comparator_scores.csv','1,508 SGE variant comparator scores, 13 columns')}
# copy large CSVs
for sid,(af,fname,desc) in LARGE.items():
    src=next(TF.glob(f'Supplementary_Table_{sid}_*.csv'))
    shutil.copy2(src,SP/fname)
# ---------- FRONT MATTER ----------
def make_front():
    out=TMP/'frontmatter.pdf'; doc=SimpleDocTemplate(str(out),pagesize=A4,leftMargin=42,rightMargin=42,topMargin=40,bottomMargin=40,title='Additional file 1',author='Mo et al.')
    story=[]
    story.append(Paragraph('<b>Additional file 1</b>',title_st))
    story.append(Paragraph('Supplementary notes, figures and tables for:<br/><i>Coverage limited stability and domain context in BRCA missense variant classification</i>',sub_st))
    story.append(Spacer(1,6))
    story.append(Paragraph('Mo Q, Chen P, Xu C, Wang Y, Hu T, Sun Q, Zhu T. <i>Human Genomics</i> (submission). Version v1.1.0; 2026-12-20.',PS('v',8.5,11,TA_CENTER,10)))
    story.append(Paragraph('<b>S-number mapping and file organization.</b> This single PDF contains Supplementary Notes 1–3, Supplementary Figures S1–S4, and the captions and typeset tables for Supplementary Tables S1–S34, in S-number order. Four large per-variant tables are not repeated in this PDF; their captions appear in sequence below and their full contents are supplied as machine-readable CSV files: <b>Additional file 2 = Table S12</b>, <b>Additional file 3 = Table S21</b>, <b>Additional file 4 = Table S32</b>, and <b>Additional file 5 = Table S34</b>. In the main text, citations of the form “Additional file 1: Table Sx”, “Additional file 1: Fig. Sx” and “Additional file 1: Note x” refer to this PDF; citations of Additional files 2–5 refer to the corresponding CSV files.',body_st))
    story.append(Paragraph('The S labels below are the same labels used in the main text, figure legends and archived release. For Notes, the table lists the three Supplementary Notes; for figures, Supplementary Figures S1–S4; for tables, Supplementary Tables S1–S34 with their captions.',body_st))
    story.append(Spacer(1,4)); story.append(Paragraph('<b>S-number mapping</b>',PS('maph',11,14,TA_LEFT,5)))
    rows=[[Paragraph('<b>Label</b>',small_st),Paragraph('<b>Content</b>',small_st),Paragraph('<b>Location</b>',small_st)]]
    # notes
    notes=[('Note 1','GDSC2 olaparib pharmacogenomic analysis (Methods, Results, Interpretation)'),('Note 2','Heuristic single-feature threshold comparisons'),('Note 3','ACMG/AMP evidence mapping: an uncalibrated research hypothesis')]
    for lab,desc in notes: rows.append([Paragraph(lab,small_st),Paragraph(desc,small_st),Paragraph('Additional file 1 (this PDF)',small_st)])
    for i in range(1,5):
        ft=clean(figcaps.get(f'S{i}','')).replace(f'Additional file 1: Fig. S{i}. ','').split('. ')[0].rstrip('.')+'.'
        rows.append([Paragraph(f'Fig. S{i}',small_st),Paragraph(ft,small_st),Paragraph('Additional file 1 (this PDF)',small_st)])
    for i in range(1,35):
        sid=f'S{i}'; desc=SUPP_CAPTIONS[sid]; loc='Additional file 1 (this PDF)'
        if sid in LARGE: loc=f"{LARGE[sid][0]} (CSV)"
        rows.append([Paragraph(f'Table {sid}',small_st),Paragraph(desc,small_st),Paragraph(loc,small_st)])
    tbl=LongTable(rows,colWidths=[52,330,130],repeatRows=1)
    ts=[('GRID',(0,0),(-1,-1),0.25,colors.grey),('BACKGROUND',(0,0),(-1,0),colors.HexColor('#E8EEF5')),('VALIGN',(0,0),(-1,-1),'TOP'),('LEFTPADDING',(0,0),(-1,-1),3),('RIGHTPADDING',(0,0),(-1,-1),3),('TOPPADDING',(0,0),(-1,-1),2),('BOTTOMPADDING',(0,0),(-1,-1),2)]
    tbl.setStyle(TableStyle(ts)); story.append(tbl)
    doc.build(story); return out
# ---------- FIGURES ----------
def make_figures():
    out=TMP/'figures.pdf'; doc=SimpleDocTemplate(str(out),pagesize=A4,leftMargin=36,rightMargin=36,topMargin=32,bottomMargin=36,title='Additional file 1 Figures S1-S4')
    files={'S1':'Supplementary_Fig1.pdf','S2':'Supplementary_Fig2_GDSC2_olaparib.pdf','S3':'Supplementary_Fig3_calibration_reliability.pdf','S4':'Supplementary_Fig4_external_validation.pdf'}
    story=[]
    for i in range(1,5):
        sid=f'S{i}'; src=GF/files[sid]; d=fitz.open(src); pg=d[0]; pix=pg.get_pixmap(matrix=fitz.Matrix(2.5,2.5),alpha=False); png=TMP/f'fig_{sid}.png'; pix.save(png)
        # available width/height
        maxw=520; maxh=520; iw,ih=pix.width,pix.height; scale=min(maxw/iw,maxh/ih); w=iw*scale; h=ih*scale
        story.append(Paragraph(f'<b>Additional file 1: Fig. {sid}</b>',PS('fh',12,15,TA_LEFT,4)))
        story.append(Spacer(1,4)); story.append(Image(str(png),width=w,height=h)); story.append(Spacer(1,8))
        story.append(Paragraph(clean(figcaps[sid]),cap_st)); story.append(PageBreak())
    doc.build(story); return out
# ---------- TABLES ----------
def esc(x):
    if pd.isna(x): return 'NA'
    if isinstance(x,(float,np.floating)):
        try:
            if float(x).is_integer(): return str(int(x))
            return f'{float(x):.4g}'
        except: return str(x)
    return html.escape(str(x),quote=False)
def build_table_flowable(sid,df):
    ncols=len(df.columns); nrows=len(df)
    # choose font size
    if ncols<=6: fs=6.8
    elif ncols<=10: fs=6.0
    elif ncols<=15: fs=5.1
    elif ncols<=22: fs=4.2
    else: fs=3.5
    hst=PS(f'h{sid}',fs,fs*1.12,TA_LEFT,0,'CJK'); dst=PS(f'd{sid}',fs,fs*1.12,TA_LEFT,0,'CJK')
    data=[[Paragraph(f'<b>{esc(c)}</b>',hst) for c in df.columns]]
    for row in df.itertuples(index=False,name=None): data.append([Paragraph(esc(v),dst) for v in row])
    # widths based on capped string length
    maxlens=[]
    for c in df.columns:
        vals=[len(esc(v)) for v in df[c].head(300).tolist()]
        maxlens.append(max([len(str(c))]+vals))
    weights=[min(max(4,m),26) for m in maxlens]
    total=sum(weights); avail=landscape(A4)[0]-2*18
    widths=[max(13,avail*w/total) for w in weights]
    # rescale if sum > avail due to mins
    if sum(widths)>avail: widths=[w*avail/sum(widths) for w in widths]
    tbl=LongTable(data,colWidths=widths,repeatRows=1)
    tbl.setStyle(TableStyle([('GRID',(0,0),(-1,-1),0.2,colors.HexColor('#B0B0B0')),('BACKGROUND',(0,0),(-1,0),colors.HexColor('#E8EEF5')),('VALIGN',(0,0),(-1,-1),'TOP'),('LEFTPADDING',(0,0),(-1,-1),1.2),('RIGHTPADDING',(0,0),(-1,-1),1.2),('TOPPADDING',(0,0),(-1,-1),1),('BOTTOMPADDING',(0,0),(-1,-1),1)]))
    return tbl
def make_tables():
    out=TMP/'tables.pdf'; doc=SimpleDocTemplate(str(out),pagesize=landscape(A4),leftMargin=18,rightMargin=18,topMargin=22,bottomMargin=22,title='Additional file 1 Tables S1-S34')
    story=[]
    for i in range(1,35):
        sid=f'S{i}'; src=next(TF.glob(f'Supplementary_Table_{sid}_*.csv')); df=pd.read_csv(src,low_memory=False)
        story.append(Paragraph(f'<b>Additional file 1: Table {sid}. {html.escape(SUPP_CAPTIONS[sid],quote=False)}</b>',cap_st)); story.append(Spacer(1,3))
        if sid in LARGE:
            af,fname,desc=LARGE[sid]
            story.append(Paragraph(f'<b>Machine-readable dataset.</b> Table {sid} contains {len(df):,} rows and {len(df.columns)} columns ({html.escape(desc,quote=False)}). To keep this PDF typeset and manageable, the table body is supplied separately as <b>{af}: Table {sid}</b> (<font name="DejaVu">{html.escape(fname,quote=False)}</font>).',note_st))
        else:
            story.append(build_table_flowable(sid,df))
        story.append(PageBreak())
    # remove last page break not important
    doc.build(story); return out
def main():
    front=make_front(); figs=make_figures(); tabs=make_tables(); notes=MM/'SUPPLEMENTARY_NOTES_v01.pdf'
    merged=fitz.open(); pages=[]
    parts=[('front',front),('notes',notes),('figs',figs),('tables',tabs)]; ranges={}; cur=1
    for nm,p in parts:
        d=fitz.open(p); n=d.page_count; ranges[nm]=(cur,cur+n-1); cur+=n; merged.insert_pdf(d); d.close()
    N=merged.page_count
    for idx,pg in enumerate(merged):
        txt=f'Additional file 1  |  page {idx+1} of {N}'
        w=pg.rect.width; tw=fitz.get_text_length(txt,fontname='helv',fontsize=7)
        pg.insert_text((w/2-tw/2, 11),txt,fontname='helv',fontsize=7,color=(0.35,0.35,0.35))
    # TOC
    toc=[[1,'Additional file 1: title, S-number mapping',1]]
    def find_page(needle,section):
        a,b=ranges[section]
        for k in range(a-1,b):
            if needle in merged[k].get_text(): return k+1
        return None
    # notes
    for lab,needle in [('Supplementary Note 1', 'Supplementary Note 1.'),('Supplementary Note 2','Supplementary Note 2.'),('Supplementary Note 3','Supplementary Note 3.')]:
        pn=find_page(needle,'notes')
        if pn: toc.append([1,lab,pn])
    for i in range(1,5):
        pn=find_page(f'Additional file 1: Fig. S{i}', 'figs')
        if pn: toc.append([1,f'Additional file 1: Fig. S{i}',pn])
    for i in range(1,35):
        pn=find_page(f'Additional file 1: Table S{i}.','tables')
        if pn: toc.append([1,f'Additional file 1: Table S{i}',pn])
    merged.set_toc(toc)
    out=SP/'Additional_file_1.pdf'; merged.save(str(out),garbage=4,deflate=True); print('wrote',out,'pages',N,'size',out.stat().st_size)
    # stats and missing checks
    full=''.join(p.get_text() for p in merged)
    missing_t=[f'S{i}' for i in range(1,35) if f'Additional file 1: Table S{i}.' not in full]
    missing_f=[f'S{i}' for i in range(1,5) if f'Additional file 1: Fig. S{i}' not in full]
    print('missing table captions:',missing_t,'missing figures:',missing_f,'toc entries',len(toc))
    for sid,(af,fname,desc) in LARGE.items(): print(sid,af,fname,(SP/fname).stat().st_size)
if __name__=='__main__': main()
