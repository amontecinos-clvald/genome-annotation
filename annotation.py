#!/usr/bin/env python3
"""Strict nuclear eukaryotic GFF3 subset audit and CDS extraction."""
import argparse, collections, gzip, hashlib, html, json, math, re, shutil, subprocess, sys
from pathlib import Path
from urllib.parse import unquote
VERSION='0.1.0'
class Invalid(ValueError): pass

def digest(p):
    with p.open('rb') as f:
        h=hashlib.sha256()
        for block in iter(lambda:f.read(1024*1024),b''): h.update(block)
    return h.hexdigest()

def reader(p):
    return gzip.open(p,'rt',encoding='utf-8') if p.name.endswith('.gz') else p.open(encoding='utf-8')

def fasta(p, alphabet='dna'):
    seqs={}; key=None; chunks=[]
    allowed=r'[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+' if alphabet=='dna' else r'[A-Za-z*]+'
    with reader(p) as f:
        for n,line in enumerate(f,1):
            s=line.strip()
            if not s: continue
            if s.startswith('>'):
                if key is not None:
                    if not chunks: raise Invalid('empty FASTA sequence: '+key)
                    seqs[key]=''.join(chunks)
                ids=s[1:].split(); key=ids[0] if ids else ''
                if not key or key in seqs: raise Invalid(f'line {n}: missing or duplicate FASTA ID')
                chunks=[]
            else:
                if key is None or not re.fullmatch(allowed,s): raise Invalid(f'line {n}: invalid FASTA sequence')
                chunks.append(s)
    if key is None or not chunks: raise Invalid('empty FASTA or final sequence')
    seqs[key]=''.join(chunks)
    return seqs

def attrs(s):
    if s=='.': return {}
    result={}
    for item in s.rstrip(';').split(';'):
        k,sep,v=item.partition('=')
        if not sep or not k or not v or k in result: raise Invalid('malformed or duplicate GFF3 attribute')
        if re.search(r'%(?![0-9a-fA-F]{2})',v): raise Invalid('bad GFF3 percent escape')
        result[k]=[unquote(x,errors='strict') for x in v.split(',')]
    if 'ID' in result and len(result['ID'])!=1: raise Invalid('ID must be singular')
    return result

def parse_gff(p, seqs):
    nodes={}; features=[]; counts=collections.Counter(); version=False
    with reader(p) as f:
        for n,line in enumerate(f,1):
            s=line.rstrip('\r\n')
            if s=='##FASTA': raise Invalid('embedded FASTA not supported; supply separate genome')
            if s=='##gff-version 3': version=True; continue
            if not s or s.startswith('#'): continue
            a=s.split('\t')
            if len(a)!=9: raise Invalid(f'line {n}: expected 9 columns')
            chrom,source,typ,start,end,score,strand,phase,at=a
            chrom=unquote(chrom,errors='strict')
            try: start,end=int(start),int(end)
            except ValueError: raise Invalid(f'line {n}: invalid coordinates') from None
            if chrom not in seqs or not 1<=start<=end<=len(seqs[chrom]): raise Invalid(f'line {n}: unknown contig or out-of-range coordinates')
            if strand not in ('+','-','.','?'): raise Invalid(f'line {n}: invalid strand')
            if score!='.':
                try: valid=math.isfinite(float(score))
                except ValueError: valid=False
                if not valid: raise Invalid(f'line {n}: invalid score')
            if typ=='CDS' and (phase not in ('0','1','2') or strand not in ('+','-')): raise Invalid(f'line {n}: CDS requires strand and phase')
            if typ!='CDS' and phase!='.': raise Invalid(f'line {n}: non-CDS phase must be dot')
            at=attrs(at); ident=at.get('ID',[None])[0]; parents=at.get('Parent',[])
            if typ in ('gene','mRNA','transcript') and not ident: raise Invalid(f'line {n}: missing feature ID')
            if typ in ('mRNA','transcript','CDS','exon') and not parents: raise Invalid(f'line {n}: missing Parent')
            row=dict(chrom=chrom,typ=typ,start=start,end=end,strand=strand,phase=phase,ident=ident,parents=parents,line=n)
            if ident:
                if ident in nodes:
                    old=nodes[ident]
                    if typ not in ('CDS','exon') or any(old[k]!=row[k] for k in ('chrom','typ','strand','parents')): raise Invalid(f'line {n}: incompatible duplicate ID {ident}')
                else: nodes[ident]=row
            features.append(row); counts[typ]+=1
    if not version or not features: raise Invalid('GFF3 version 3 header and features required')
    for r in features:
        for parent in r['parents']:
            if parent not in nodes: raise Invalid(f"line {r['line']}: unknown Parent {parent}")
            par=nodes[parent]
            if par['typ'] in ('CDS','exon'): raise Invalid('CDS/exon cannot be parent in supported subset')
            if par['chrom']!=r['chrom'] or not par['start']<=r['start']<=r['end']<=par['end'] or (par['strand'] in '+-' and r['strand'] in '+-' and par['strand']!=r['strand']): raise Invalid(f"line {r['line']}: child incompatible with parent {parent}")
            if r['typ'] in ('mRNA','transcript') and par['typ']!='gene': raise Invalid('transcript parent must be gene')
            if r['typ']=='CDS' and par['typ'] not in ('mRNA','transcript'): raise Invalid('CDS parent must be transcript')
    visiting=set(); done=set()
    def visit(k):
        if k in visiting: raise Invalid('cyclic Parent graph')
        if k in done: return
        visiting.add(k)
        for parent in nodes[k]['parents']: visit(parent)
        visiting.remove(k); done.add(k)
    for k in nodes: visit(k)
    return features,counts

BASES='TCAG'; CODONS=[a+b+c for a in BASES for b in BASES for c in BASES]
TABLE=dict(zip(CODONS,'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
COMP=str.maketrans('ACGTRYSWKMBDHVN','TGCAYRSWMKVHDBN')
def revcomp(s): return s.upper().translate(COMP)[::-1]
def translate(s): return ''.join(TABLE.get(s[i:i+3],'X') for i in range(0,len(s)-2,3))

def extract(seqs,features):
    groups=collections.defaultdict(list)
    for r in features:
        if r['typ']=='CDS':
            for p in r['parents']: groups[p].append(r)
    if not groups: raise Invalid('no CDS-bearing transcripts found')
    results=[]
    for tid,rows in sorted(groups.items()):
        if len({(r['chrom'],r['strand']) for r in rows})!=1: raise Invalid('inconsistent CDS contig/strand: '+tid)
        genomic=sorted(rows,key=lambda r:r['start'])
        if any(a['end']>=b['start'] for a,b in zip(genomic,genomic[1:])): raise Invalid('overlapping CDS segments: '+tid)
        strand=rows[0]['strand']; ordered=genomic if strand=='+' else genomic[::-1]
        pieces=[]; length=0; initial=int(ordered[0]['phase'])
        for i,r in enumerate(ordered):
            expected=initial if i==0 else (-length)%3
            if int(r['phase'])!=expected: raise Invalid(f'inconsistent CDS phase: {tid} at line {r["line"]}; expected {expected}')
            s=seqs[r['chrom']][r['start']-1:r['end']].upper()
            if strand=='-': s=revcomp(s)
            if i==0:
                if initial>=len(s): raise Invalid('initial CDS phase exceeds segment: '+tid)
                s=s[initial:]
            pieces.append(s); length+=len(s)
        cds=''.join(pieces); protein=translate(cds); flags=[]
        if len(cds)<3 or re.search(r'\s',tid): raise Invalid('CDS too short or invalid transcript ID: '+tid)
        if initial: flags.append('INITIAL_PHASE_NONZERO')
        if len(cds)%3: flags.append('PARTIAL_CODON')
        if not protein.startswith('M'): flags.append('NO_CANONICAL_START')
        if not protein.endswith('*'): flags.append('NO_TERMINAL_STOP')
        if '*' in protein[:-1]: flags.append('INTERNAL_STOP')
        if 'X' in protein: flags.append('AMBIGUOUS_CODON')
        results.append((tid,cds,protein,flags))
    return results

def write_fasta(p, items):
    with p.open('w') as f:
        for k,s in items:
            if re.search(r'\s',k): raise Invalid('whitespace in decoded transcript ID: '+k)
            f.write('>'+k+'\n')
            for i in range(0,len(s),80): f.write(s[i:i+80]+'\n')

def audit(genome,gff,out):
    seqs=fasta(genome); features,counts=parse_gff(gff,seqs); results=extract(seqs,features)
    out.mkdir(parents=True,exist_ok=False)
    write_fasta(out/'cds.fasta',((r[0],r[1]) for r in results)); write_fasta(out/'proteins.fasta',((r[0],r[2]) for r in results))
    with (out/'transcript_qc.tsv').open('w') as f:
        f.write('transcript_id\tcds_bp\tprotein_symbols\tflags\n')
        for tid,cds,protein,flags in results: f.write(f'{tid}\t{len(cds)}\t{len(protein)}\t{";".join(flags) or "NONE"}\n')
    summary=dict(version=VERSION,scope='standard nuclear genetic code; strict GFF3 subset',status='WARN' if any(r[3] for r in results) else 'PASS',contigs=len(seqs),genome_bp=sum(map(len,seqs.values())),features=dict(counts),coding_transcripts=len(results),flagged_transcripts=sum(bool(r[3]) for r in results),inputs={str(p):digest(p) for p in (genome,gff)})
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    (out/'report.html').write_text('<!doctype html><html lang="en"><meta charset="utf-8"><title>Annotation QC</title><style>body{font:16px system-ui;max-width:850px;margin:48px auto;padding:16px}pre{background:#edf2f5;padding:20px;white-space:pre-wrap}</style><h1>Genome annotation QC</h1><p>Structural checks and translation diagnostics; not biological completeness.</p><pre>'+html.escape(json.dumps(summary,indent=2))+'</pre></html>')
    (out/'outputs.sha256').write_text(''.join(f'{digest(p)}  {p.name}\n' for p in sorted(out.iterdir()) if p.is_file()))
    print(f"{summary['status']}: {len(results)} coding transcripts | {summary['flagged_transcripts']} flagged | {out}")
    return 1 if summary['status']=='WARN' else 0

def braker_command(genome,bam,proteins,work,threads,species):
    return ['braker.pl',f'--genome={genome}',f'--bam={bam}',f'--prot_seq={proteins}',f'--workingdir={work}',f'--threads={threads}',f'--species={species}','--gff3']

def main():
    parser=argparse.ArgumentParser(description=__doc__); parser.add_argument('--version',action='version',version=VERSION)
    sub=parser.add_subparsers(dest='mode',required=True)
    for mode in ('audit','predict'):
        p=sub.add_parser(mode); p.add_argument('--genome',type=Path,required=True); p.add_argument('--out',type=Path,required=True)
        if mode=='audit': p.add_argument('--gff',type=Path,required=True)
        else:
            p.add_argument('--bam',type=Path,required=True); p.add_argument('--proteins',type=Path,required=True); p.add_argument('--species',required=True); p.add_argument('--threads',type=int,default=4); p.add_argument('--plan',action='store_true')
    a=parser.parse_args(); out=a.out.resolve(); genome=a.genome.resolve()
    try:
        if out.exists(): raise Invalid('output already exists')
        if a.mode=='audit': return audit(genome,a.gff.resolve(),out)
        bam=a.bam.resolve(); proteins=a.proteins.resolve()
        if a.threads<1 or not re.fullmatch(r'[A-Za-z][A-Za-z0-9_]*',a.species): raise Invalid('invalid threads or species identifier')
        for p in (genome,bam,proteins):
            if not p.is_file() or p.stat().st_size==0: raise Invalid('missing or empty input: '+str(p))
        if any(p.name.endswith('.gz') for p in (genome,proteins)) or ',' in str(bam): raise Invalid('prediction requires plain FASTA and one BAM path without commas')
        seqs=fasta(genome); fasta(proteins,'protein')
        if not any(any(c in 'acgt' for c in s) for s in seqs.values()): raise Invalid('prediction requires a softmasked genome (lowercase bases)')
        del seqs
        cmd=braker_command(genome,bam,proteins,out/'braker',a.threads,a.species)
        if a.plan: print(json.dumps(cmd,indent=2)); return 0
        for tool in ('braker.pl','samtools'):
            if not shutil.which(tool): raise Invalid('missing dependency: '+tool)
        subprocess.run(['samtools','quickcheck','-v',str(bam)],check=True)
        out.mkdir(parents=True,exist_ok=False)
        (out/'prediction_manifest.json').write_text(json.dumps({'command':cmd,'inputs':{str(p):digest(p) for p in (genome,bam,proteins)},'version':VERSION},indent=2)+'\n')
        with (out/'braker.log').open('w') as log: subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
        gff=out/'braker'/'braker.gff3'
        return audit(genome,gff,out/'qc')
    except (Invalid,OSError,UnicodeError,ValueError,subprocess.CalledProcessError) as e:
        print('FAIL: '+str(e),file=sys.stderr); return 2
if __name__=='__main__': sys.exit(main())
