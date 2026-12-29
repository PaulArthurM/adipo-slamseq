from pathlib import Path
import csv
from collections import defaultdict
from itertools import combinations
here=Path(__file__).resolve().parent
ids=(here/'priority.txt').read_text().split()
with open(here/'genes.tsv') as f:
    names={r['XF']:r['symbol'] for r in csv.DictReader(f,delimiter='\t')}
features=defaultdict(list)
with open('results/apa_features.tsv') as f:
    for r in csv.DictReader(f,delimiter='\t'):
        if r['XF'] in ids:
            features[r['XF']].append((int(r['start']),int(r['end']),r['keep'].lower()=='true',r['strand']))
with open('overlap.tsv','w') as f:
    print('XF','gene','retained','max_pair_overlap_bp','distal_overlap_bp','distal_vs_excluded_bp',sep='\t',file=f)
    for key in ids:
        kept=[x for x in features[key] if x[2]]
        distal=max(kept,key=lambda t:t[1] if t[3]=='+' else -t[0])
        def overlap(a,b):
            return max(0,min(a[1],b[1])-max(a[0],b[0])+1)
        print(key,names[key],len(kept),max(overlap(a,b) for a,b in combinations(kept,2)),max(overlap(distal,b) for b in kept if b!=distal),max([0]+[overlap(distal,b) for b in features[key] if not b[2]]),sep='\t',file=f)
