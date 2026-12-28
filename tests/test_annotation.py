import contextlib, gzip, io, json, tempfile, unittest
from pathlib import Path
from annotation import fasta, parse_gff, extract, attrs, translate, revcomp, audit, braker_command, Invalid
ROOT=Path(__file__).resolve().parents[1]
class Tests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(); self.addCleanup(self.tmp.cleanup); self.p=Path(self.tmp.name)
        self.genome=ROOT/'examples/demo/genome.fasta'; self.gff=ROOT/'examples/demo/annotation.gff3'
        self.seq=fasta(self.genome); self.text=self.gff.read_text()
    def g(self,s):
        p=self.p/'test.gff3'; p.write_text(s); return parse_gff(p,self.seq)
    def f(self,s):
        p=self.p/'test.fa'; p.write_text(s); return fasta(p)
    def test_truth(self):
        rows,_=parse_gff(self.gff,self.seq); self.assertEqual([(r[0],r[1],r[2],r[3]) for r in extract(self.seq,rows)],[('t1','ATGGAATAA','ME*',[]),('t2','ATGACCTAA','MT*',[])])
    def test_fasta_duplicate(self):
        with self.assertRaises(Invalid): self.f('>a\nAC\n>a\nTT\n')
    def test_fasta_empty(self):
        with self.assertRaises(Invalid): self.f('>a\n')
    def test_fasta_alphabet(self):
        with self.assertRaises(Invalid): self.f('>a\nAZ\n')
    def test_fasta_iupac(self): self.assertEqual(self.f('>a\nacgtryswkmbdhvn\n')['a'],'acgtryswkmbdhvn')
    def test_gzip(self):
        p=self.p/'a.fa.gz'
        with gzip.open(p,'wt') as f: f.write('>x\nACT\n')
        self.assertEqual(fasta(p),{'x':'ACT'})
    def test_columns(self):
        with self.assertRaises(Invalid): self.g(self.text+'toy\tgene\n')
    def test_contig(self):
        with self.assertRaises(Invalid): self.g(self.text.replace('toy\t','unknown\t',1))
    def test_bounds(self):
        with self.assertRaises(Invalid): self.g(self.text.replace('\t1\t15\t','\t0\t15\t',1))
    def test_parent(self):
        with self.assertRaises(Invalid): self.g(self.text.replace('Parent=g1','Parent=missing'))
    def test_parent_type(self):
        with self.assertRaises(Invalid): self.g(self.text.replace('Parent=t1','Parent=g1',1))
    def test_parent_bounds(self):
        with self.assertRaises(Invalid): self.g(self.text.replace('mRNA\t1\t15','mRNA\t1\t3'))
    def test_parent_strand(self):
        with self.assertRaises(Invalid): self.g(self.text.replace('mRNA\t1\t15\t.\t+','mRNA\t1\t15\t.\t-'))
    def test_phase_invalid(self):
        with self.assertRaises(Invalid): self.g(self.text.replace('\t2\tParent=t1','\t3\tParent=t1'))
    def test_phase_inconsistent(self):
        r,_=self.g(self.text.replace('\t2\tParent=t1','\t1\tParent=t1'))
        with self.assertRaises(Invalid): extract(self.seq,r)
    def test_overlapping(self):
        r,_=self.g(self.text.replace('CDS\t11\t15','CDS\t3\t15'))
        with self.assertRaises(Invalid): extract(self.seq,r)
    def test_duplicate_gene(self):
        with self.assertRaises(Invalid): self.g(self.text.replace('ID=g2','ID=g1'))
    def test_attrs(self): self.assertEqual(attrs('ID=a%2Cb;Parent=x,y'),{'ID':['a,b'],'Parent':['x','y']})
    def test_attrs_bad(self):
        with self.assertRaises(Invalid): attrs('ID=a%ZZ')
    def test_header(self):
        with self.assertRaises(Invalid): self.g(self.text.replace('##gff-version 3\n',''))
    def test_translation(self): self.assertEqual(translate('ATGNNNTAG'),'MX*')
    def test_revcomp(self): self.assertEqual(revcomp('ACGTRYN'),'NRYACGT')
    def test_audit(self):
        out=self.p/'output'
        with contextlib.redirect_stdout(io.StringIO()): self.assertEqual(audit(self.genome,self.gff,out),0)
        self.assertEqual(json.loads((out/'summary.json').read_text())['coding_transcripts'],2)
        self.assertTrue((out/'outputs.sha256').is_file())
        with self.assertRaises(FileExistsError): audit(self.genome,self.gff,out)
    def test_warn(self):
        p=self.p/'warn.fa'; p.write_text(self.genome.read_text().replace('ATGG','TTGG',1)); out=self.p/'out'
        with contextlib.redirect_stdout(io.StringIO()): self.assertEqual(audit(p,self.gff,out),1)
        self.assertIn('NO_CANONICAL_START',(out/'transcript_qc.tsv').read_text())
    def test_command(self): self.assertEqual(braker_command(Path('/a b'),Path('/bam'),Path('/p'),Path('/out'),4,'toy')[1],'--genome=/a b')
if __name__=='__main__': unittest.main()
