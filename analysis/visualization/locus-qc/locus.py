"""Plot forward-stranded QuantSeq coverage and native terminal usage."""
import argparse
import csv
import re
import tempfile
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import StrMethodFormatter, MaxNLocator
import numpy as np
import pysam

HERE = Path(__file__).resolve().parent
DAYS = [0, 1, 3, 5, 7]
LABELS = ['−2', '1', '3', '5', '7']
SAMPLES = [f'DMSO_d{day}_{rep}' for day in DAYS for rep in 'ABC']
COLORS = ['#21659a', '#bc5c1a', '#00816a']
INK = '#19334a'


def table(path):
    with path.open() as handle:
        yield from csv.DictReader(handle, delimiter='\t')


def select(results, requested, pad):
    names = {r['XF']: r['symbol'] or r['XF'] for r in table(HERE/'genes.tsv')}
    selected = {}
    for gene in requested:
        hits = [key for key, value in names.items() if gene in (key, value, key.split('.')[0])]
        if len(hits) != 1:
            raise SystemExit(f'{gene}: expected one tested gene. Check genes.tsv or specify versioned ID.')
        selected[hits[0]] = []
    usage = {r['region']: r for r in table(results/'terminal_usage.tsv')}
    for r in table(results/'apa_features.tsv'):
        key = r['XF']
        if key not in selected or r['keep'].lower() != 'true':
            continue
        # Convert GTF inclusive coordinates to zero-based half-open BAM intervals.
        r['left'], r['right'] = int(r['start'])-1, int(r['end'])
        r['lo'], r['hi'] = max(0, r['left']-pad), r['right']+pad
        values = usage[r['region']]
        r['usage'] = np.array([float(values[s]) if values[s] not in ('NA','') else np.nan
                               for s in SAMPLES]).reshape(5,3)*100
        r['depth'] = np.zeros((15, r['hi']-r['lo']+1), dtype=np.int32)
        selected[key].append(r)
    for key, rows in selected.items():
        if len(rows)<2:
            raise SystemExit(f'{key}: insufficient retained regions')
        rows.sort(key=lambda r: int(r['boundary']), reverse=rows[0]['strand']=='+')
        for i, r in enumerate(rows,1):
            r['label'] = f'R{i}' + (' distal' if i==1 else '')
            r['name'] = names[key]
    return selected


def collect(bam, regions, index, bed, tmp):
    # Extract all requested windows together, even on unsorted, unindexed BAMs.
    with pysam.AlignmentFile(str(bam),'rb') as src:
        indexed = src.has_index()
        missing = {r['chrom'] for r in regions} - set(src.references)
        if missing:
            raise ValueError(f'{bam}: missing chromosomes {missing}')
    target = tmp/'subset.bam'
    flags = ['-M'] if indexed else []
    pysam.view('-b', '-F', '2820', '-L', str(bed), *flags, '-o', str(target),
               str(bam), catch_stdout=False)
    by_strand = {}
    for r in regions:
        by_strand.setdefault((r['chrom'], r['strand']=='-'), []).append(r)
    with pysam.AlignmentFile(str(target),'rb') as reads:
        for read in reads:
            if not read.has_tag('NH'):
                raise ValueError('Expected STAR NH tags in the genomic BAM')
            if read.get_tag('NH') != 1:
                continue
            for r in by_strand.get((read.reference_name, read.is_reverse), []):
                if read.reference_start >= r['hi'] or read.reference_end <= r['lo']:
                    continue
                # Count only aligned bases. Introns and deletions contribute no depth.
                for start,end in read.get_blocks():
                    a,b = max(start,r['lo']),min(end,r['hi'])
                    if a<b:
                        r['depth'][index,a-r['lo']] += 1
                        r['depth'][index,b-r['lo']] -= 1
    target.unlink()


def annotations(ref, loci, bed):
    import gzip
    with open(ref/'gencode.vM25.annotation.gtf') as f:
        for line in f:
            if line.startswith('#'):
                continue
            c=line.rstrip().split('\t')
            if c[2]!='exon':
                continue
            key=c[8].split('"')[1]
            if key in loci:
                transcript=c[8].split('transcript_id "')[1].split('"')[0]
                loci[key]['tx'].setdefault(transcript,[]).append((int(c[3]),int(c[4])))
    if bed:
        with (gzip.open if bed.suffix=='.gz' else open)(bed,'rt') as f:
            for line in f:
                if line.startswith(('#','track','browser')) or not line.strip():
                    continue
                c=line.split()
                if len(c)<6 or c[5] not in ('+','-'):
                    raise ValueError('Use mm10 BED6 with strand')
                for r in loci.values():
                    if c[0].removeprefix('chr')==r['chrom'].removeprefix('chr') and c[5]==r['strand'] and int(c[1])<r['hi'] and int(c[2])>r['lo']:
                        r['sites'].append((int(c[1])+1,int(c[2])))
        if not any(r['sites'] for r in loci.values()):
            print('No atlas hits. Verify BED coordinates and chromosome names.')
    # Read one chromosome at a time without writing a FASTA index.
    with pysam.FastxFile(str(ref/'GRCm38.primary_assembly.genome.fa')) as fasta:
        for record in fasta:
            sequence=record.sequence
            for r in loci.values():
                if r['chrom']!=record.name:
                    continue
                seq=sequence[r['lo']:r['hi']].upper()
                if r['strand']=='-':
                    seq=seq.translate(str.maketrans('ACGT','TGCA'))[::-1]
                rich=np.convolve(np.frombuffer(seq.encode(),dtype='S1')==b'A',np.ones(10),'valid')>=8
                pos=np.flatnonzero(rich)
                r['rich']=r['lo']+1+pos if r['strand']=='+' else r['hi']-pos
    for r in loci.values():
        if not r['tx'] or 'rich' not in r:
            raise ValueError('Missing M25 or genome match for '+r['name'])


def draw(r, sizes, atlas):
    rows=r['rows']
    tx=sorted(r['tx'].items())
    tracks=[(x['label'],[(x['left']+1,x['right'])],'#007c70') for x in rows]
    tracks += [('Excluded', [span], '#b78345') for span in r['excluded']]
    tracks += [(name,exons,INK) for name,exons in tx]
    n=len(tracks)
    depth=np.cumsum(r['depth'][:,:-1],axis=1)*1e6/sizes[:,None]
    step=max(1,depth.shape[1]//4500)
    x=np.arange(r['lo']+1,r['hi']+1,step)
    y=np.add.reduceat(depth,np.arange(0,depth.shape[1],step),axis=1)/np.diff(np.r_[np.arange(0,depth.shape[1],step),depth.shape[1]])
    ymax=max(.01,y.max()*1.06)
    height=9+.23*n
    fig=plt.figure(figsize=(15,height))
    grid=fig.add_gridspec(6,1,left=.18,right=.96,top=1-1.22/height,bottom=1.15/height,
                          hspace=.14,height_ratios=[1]*5+[.24*(n+2)])
    label=f"{r['name']}    /    {r['chrom']}:{r['lo']+1:,}–{r['hi']:,}    /    {r['strand']} strand"
    fig.text(.035,1-.46/height,label,fontsize=18,weight='bold',color=INK)
    fig.text(.035,1-.84/height,'Depth per million uniquely mapped reads     •     Black line = mean     •     Dotted boundaries = retained regions',fontsize=11)
    for j,color in enumerate(COLORS):
        fig.text(.73+j*.085,1-.84/height,'Series '+'ABC'[j],color=color,weight='bold')
    for i,day in enumerate(LABELS):
        ax=fig.add_subplot(grid[i])
        for reg in rows:
            ax.axvspan(reg['left']+1,reg['right'],color='#007c70',alpha=.06)
            for edge in [reg['left']+1,reg['right']]:
                ax.axvline(edge,ls=':',color='#799797',lw=.7)
        z=y[i*3:i*3+3]
        for line,color in zip(z,COLORS):
            ax.plot(x,line,color=color,lw=.8,alpha=.85)
        ax.plot(x,z.mean(0),color='#10171c',lw=1.1)
        ax.set_xlim(x[0],r['hi'])
        ax.set_ylim(0,ymax)
        ax.set_xticks([])
        ax.yaxis.set_major_locator(MaxNLocator(3))
        ax.spines[['left','top','right']].set_visible(False)
        ax.tick_params(length=0,labelsize=8)
        ax.text(-.15,.48,'Day '+day,transform=ax.transAxes,weight='bold',color=INK)
    ax=fig.add_subplot(grid[5])
    for j,(name,segments,col) in enumerate(tracks):
        ax.hlines(j,min(t[0] for t in segments),max(t[1] for t in segments),colors=col,lw=.6)
        for a,b in segments:
            ax.plot([a,b],[j,j],lw=5,color=col,solid_capstyle='butt')
    for a,b in r['sites']:
        ax.plot([(a+b)/2],[n],'v',color='#713a9b',ms=5)
    ax.scatter(r['rich'],np.full(len(r['rich']),n+1),s=23,marker='|',color='#bf6436')
    ax.set_yticks(range(n+2),[t[0] for t in tracks]+['PAS clusters' if atlas else 'PAS atlas not loaded','A-rich windows'],fontsize=8)
    ax.set_xlim(x[0],r['hi'])
    ax.set_ylim(n+1.6,-.65)
    ax.xaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
    ax.tick_params(length=0,labelsize=8)
    ax.spines[:].set_visible(False)
    fig.text(.035,.53/height,f"mm10  •  M25 transcript exons clipped to the view  •  {step} bp bins  •  A-rich = ≥8 A in 10 bases on the transcript strand",color=INK)
    fig.text(.035,.23/height,'Same-strand coverage includes ambiguous feature assignments. Peaks and A-rich windows are QC flags, not cleavage-site calls.',color=INK)
    return fig


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path,default=Path.cwd())
    p.add_argument('--priority',action='store_true')
    p.add_argument('--pas',type=Path)
    p.add_argument('genes',nargs='*')
    a=p.parse_args()
    if a.priority and a.genes:
        p.error('Choose --priority or gene names')
    genes=(HERE/'priority.txt').read_text().split() if a.priority else a.genes or ['Nabp1','Mrpl15','Qsox1']
    results=a.root/'results'
    out=results/'qc'/'locus_qc'
    out.mkdir(parents=True,exist_ok=True)
    align=a.root/'work/upstream/results/align'
    sizes=[]
    for s in SAMPLES:
        log=(align/(s+'-Log.final.out')).read_text()
        sizes.append(int(re.search(r'Uniquely mapped reads number\s*[|]\s*(\d+)',log).group(1)))
    sizes=np.array(sizes)
    assert sizes.min()>0
    loci={}
    for key,rows in select(results,genes,0).items():
        for row in rows:
            del row['depth']
        loci[key]=dict(rows=rows,tx={},sites=[],excluded=[],chrom=rows[0]['chrom'],name=rows[0]['name'],
                       strand=rows[0]['strand'],lo=min(x['left'] for x in rows),hi=max(x['right'] for x in rows))
    for f in table(results/'apa_features.tsv'):
        if f['XF'] in loci and f['keep'].lower()=='false':
            r=loci[f['XF']]
            r['excluded'].append((int(f['start']),int(f['end'])))
            r['lo']=min(r['lo'],int(f['start'])-1)
            r['hi']=max(r['hi'],int(f['end']))
    regions=list(loci.values())
    for r in regions:
        r['lo']=max(0,r['lo']-500)
        r['hi']+=500
        r['depth']=np.zeros((15,r['hi']-r['lo']+1),dtype=np.int32)
    print('Reading reference annotations',flush=True)
    annotations(a.root/'work/refs',loci,a.pas)
    with tempfile.TemporaryDirectory(dir=out) as scratch:
        tmp=Path(scratch)
        bed=tmp/'windows.bed'
        with bed.open('w') as f:
            for r in sorted(regions,key=lambda r:(r['chrom'],r['lo'])):
                print(r['chrom'],r['lo'],r['hi'],sep='\t',file=f)
        for i,s in enumerate(SAMPLES):
            print(i+1,s,flush=True)
            collect(align/(s+'.bam'),regions,i,bed,tmp)
    for key,r in loci.items():
        name=re.sub('[^A-Za-z0-9_.-]','_',r['name'])+'_'+key
        print(name,flush=True)
        if not r['depth'].any():
            print('WARNING: no matching reads',name)
        fig=draw(r,sizes,a.pas)
        for ext in ['pdf','png']:
            fig.savefig(out/(name+'.'+ext),dpi=160)
        plt.close(fig)


if __name__=='__main__':
    main()
