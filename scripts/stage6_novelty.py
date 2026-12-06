"""Stage 6: novelty gate per finalist.
(a) all-catalogue VizieR cone (CfA mirror): parse every table that returns >=1 data row within R arcsec, keep _r.
    HARD = table from a variability catalogue (variable/suspected/periodic/eclipsing/... lists, Gaia vari tables, alerts).
    SOFT = generic survey/model tables that mention variability words but make no variability claim for this star.
(b) SIMBAD (CfA mirror TAP) objects within 10" with otype.
A candidate is NOVEL only if HARD is empty and SIMBAD has no variable-type object within 5"."""
import sys, re, json, urllib.request, urllib.parse
VARWORDS=re.compile(r'variab|periodic|eclips|binar|RR ?Lyr|cephei|pulsat|rotat|flare|transient|light ?curve|Mira|semiregular|delta ?Sct|outburst|dipper|alert|suspected|LPV|long.period|anomal|spurious|epoch.?phot|microlens',re.I)
SOFT=re.compile(r'^(IV/38|IV/39|J/ApJ/867/105|J/A\+A/594/A116|I/355/paramsup|I/355/paramp|II/387|I/337/qso|J/A\+A/677/A137|J/A\+A/692/A115|J/MNRAS/458/3479|VII/293|II/287|II/390/xcat|I/360/binmass|J/A\+A/638/A21|J/A\+A/674/A25)')
VARIABLE_OTYPES=re.compile(r'V\*|Ce\*|RR\*|EB\*|LP\*|Mi\*|sr\*|Pu\*|Ro\*|Er\*|Fl\*|No\*|CV\*|SN\*|Ir\*|Or\*|BY\*|RS\*|dS\*|gD\*|El\*|WU\*|Al\*|bL\*|C\*|s\*|YSO|TT\*|Ae\*|out|var',re.I)
def vizier(ra,dec,r=5,cache=None):
    u=f"https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-c={ra}%20{dec:+}&-c.rs={r}&-out.max=5&-out.add=_r"
    for k in range(4):  # the all-VizieR cone is ~0.5 MB and the mirror sometimes truncates it
        try:
            txt=urllib.request.urlopen(u,timeout=400).read().decode('utf8','replace')
            if not txt.endswith('\n'): raise IOError(f'truncated asu-tsv response ({len(txt)} bytes, no final newline)')
            break
        except Exception:
            if k==3: raise
            import time; time.sleep(5*(k+1))
    if cache: open(cache,'w').write(txt)
    return parse(txt)
def _table_hit(s):
    """One '#Table' block -> hit (table, title, rows within the cone, min _r, first row); None if it has no data rows."""
    tname=s.split(':',1)[0].strip(); nm=re.search(r'#Name: (.*)',s); ti=re.search(r'#Title: (.*)',s)
    name=nm.group(1).strip() if nm else tname; title=ti.group(1).strip() if ti else ''
    lines=[l for l in s.split('\n') if l and not l.startswith('#')]
    if len(lines)<4: return None
    hdr=lines[1].split('\t'); rows=[dict(zip(hdr,l.split('\t'))) for l in lines[4:]]
    rows=[x for x in rows if x.get('_r','').strip()]
    if not rows: return None
    seps=[float(x['_r']) for x in rows if re.match(r'^\s*[\d.]+\s*$',x['_r'])]
    return dict(table=name,title=title,n=len(rows),min_sep=min(seps) if seps else None,row=rows[0])
def parse(txt):
    """Row-counted parse of an asu-tsv response. A complete response ends with a newline; CfA sometimes closes the
    connection mid-table with HTTP 200 (seen 2026-12-05), so callers must check txt.endswith('\\n')."""
    exam=re.search(r'CatalogsExamined=(\d+)',txt)
    hits=[h for h in map(_table_hit,re.split(r'\n#Table\t',txt)[1:]) if h]
    hard=[h for h in hits if VARWORDS.search(h['table']+' '+h['title']) and not SOFT.match(h['table'])]
    soft=[h for h in hits if h not in hard and VARWORDS.search(h['table']+' '+h['title'])]
    return dict(examined=int(exam.group(1)) if exam else None, n_tables_with_rows=len(hits), hard=hard, soft=soft, all=[(h['table'],h['min_sep']) for h in hits])
def simbad(ra,dec,r=10):
    q=f"SELECT main_id, otype, DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{ra},{dec}))*3600 AS sep FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{r/3600}))=1"
    u="https://simbad.cfa.harvard.edu/simbad/sim-tap/sync?"+urllib.parse.urlencode(dict(request='doQuery',lang='adql',format='csv',query=q))
    lines=urllib.request.urlopen(u,timeout=120).read().decode().strip().splitlines()[1:]
    out=[]
    for l in lines:
        p=l.rsplit(',',2); out.append(dict(id=p[0].strip('"'),otype=p[1].strip('"'),sep=float(p[2])))
    return out
def audit(ra,dec,cache=None):
    v=vizier(ra,dec,cache=cache); s=simbad(ra,dec)
    simvar=[x for x in s if x['sep']<5 and VARIABLE_OTYPES.search(x['otype'])]
    return dict(vizier=v,simbad=s,simbad_var=simvar,novel=(not v['hard']) and (not simvar))
if __name__=='__main__':
    a=audit(float(sys.argv[1]),float(sys.argv[2]))
    print('examined',a['vizier']['examined'],'tables with rows',a['vizier']['n_tables_with_rows'])
    print('HARD:',[(h['table'],h['min_sep']) for h in a['vizier']['hard']]); print('SOFT:',[(h['table'],h['min_sep']) for h in a['vizier']['soft']])
    print('SIMBAD:',a['simbad']); print('NOVEL' if a['novel'] else 'KNOWN/CLAIMED')
