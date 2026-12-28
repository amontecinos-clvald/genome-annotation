import sys,json
from pathlib import Path
p=Path(sys.argv[1]); s=json.loads((p/'summary.json').read_text())
assert s['status']=='PASS' and s['coding_transcripts']==2 and s['flagged_transcripts']==0
assert (p/'cds.fasta').read_text()=='>t1\nATGGAATAA\n>t2\nATGACCTAA\n'
assert (p/'proteins.fasta').read_text()=='>t1\nME*\n>t2\nMT*\n'
print('DEMO PASS: both strands, split codons and translations match synthetic truth')
