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
        values = usage[r['region']]
        r['usage'] = np.array([float(values[s]) if values[s] not in ('NA','') else np.nan
                               for s in SAMPLES]).reshape(5,3)*100
        selected[key].append(r)
    for key, rows in selected.items():
        if len(rows)<2:
            raise SystemExit(f'{key}: insufficient retained regions')
        rows.sort(key=lambda r: int(r['boundary']), reverse=rows[0]['strand']=='+')
        lo = max(0, min(r['left'] for r in rows) - pad)
        hi = max(r['right'] for r in rows) + pad
        depth = np.zeros((len(SAMPLES), hi - lo + 1), dtype=np.int32)
        for i, r in enumerate(rows,1):
            r.update(lo=lo, hi=hi, depth=depth)
            r['label'] = f'R{i}' + (' distal' if i==1 else '')
            r['name'] = names[key]
    return selected


def annotate(ref, selected):
    loci = {key: rows[0] for key, rows in selected.items()}
    for locus in loci.values():
        locus.update(exons=set(), ends=set())
    with (ref / 'gencode.vM25.annotation.gtf').open() as gtf:
        for line in gtf:
            if line.startswith('#'):
                continue
            fields = line.split('\t')
            if fields[2] not in ('exon', 'transcript'):
                continue
            locus = loci.get(fields[8].split('"')[1])
            if locus is None:
                continue
            if (fields[0], fields[6]) != (locus['chrom'], locus['strand']):
                raise ValueError(f"Annotation mismatch for {locus['XF']}")
            start, end = map(int, fields[3:5])
            if fields[2] == 'exon':
                locus['exons'].add((start, end))
            else:
                locus['ends'].add(end if fields[6] == '+' else start)

    # Scan each chromosome once without creating a FASTA index.
    with pysam.FastxFile(str(ref / 'GRCm38.primary_assembly.genome.fa')) as fasta:
        for record in fasta:
            for locus in loci.values():
                if locus['chrom'] != record.name:
                    continue
                sequence = record.sequence[locus['lo']:locus['hi']].upper()
                motif = 'AATAAA' if locus['strand'] == '+' else 'TTTATT'
                locus['motifs'] = [locus['lo'] + match.start() + 3.5
                                   for match in re.finditer(motif, sequence)]
    for key, locus in loci.items():
        if not locus['exons'] or not locus['ends'] or 'motifs' not in locus:
            raise ValueError(f'Missing M25 annotation or reference sequence for {key}')


def annotation_track(ax, r):
    ax.set_xlim(r['lo'] + .5, r['hi'] + .5)
    ax.set_ylim(-.5, 2.5)
    ax.set_yticks([2, 1, 0], ['M25 exons', '3′ ends', 'AAUAAA'], fontsize=8)
    ax.tick_params(length=0)
    ax.set_xticks([])
    ax.spines[:].set_visible(False)
    ax.hlines(2, r['lo'], r['hi'], color='#aebbc5', lw=.6)
    for start, end in r['exons']:
        ax.fill_between([start - .5, end + .5], 1.75, 2.25, color=INK)
    ax.vlines(list(r['ends']), .65, 1.35, color='#8a3975', lw=1.6)
    ax.vlines(r['motifs'], -.35, .35, color='#b56600', lw=1.4)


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


def page(r, regions):
    depth = np.cumsum(r['depth'][:,:-1],axis=1,dtype=np.int32)
    peak = max(1,int(depth.max()))
    x = np.arange(r['lo']+1,r['hi']+1)
    fig = plt.figure(figsize=(16,10))
    grid = fig.add_gridspec(5,4,width_ratios=[1,1,1,1.15],left=.084,right=.97,
                            top=.68,bottom=.17,hspace=.18,wspace=.23)
    fig.text(.042,.926,f"{r['name']}    /    {r['label']}    /    3′ UTR coverage",
             size=21,weight='bold',color=INK)
    locus = f"{r['chrom']}:{int(r['start']):,}–{int(r['end']):,}"
    direction = '←' if r['strand']=='-' else '→'
    fig.text(.043,.873,f"mm10    {locus}    |    {r['strand']} strand  {direction}    |    {r['XF']}    |    Blue shading marks the selected region",color=INK,size=12)
    for j in range(3):
        position = grid[0,j].get_position(fig)
        annotation_track(fig.add_axes([position.x0, .735, position.width, .105]), regions[0])
    for i, y in enumerate(LABELS):
        for j,rep in enumerate('ABC'):
            ax=fig.add_subplot(grid[i,j])
            for region in regions:
                ax.axvspan(region['left']+.5, region['right']+.5, color='#edf0f2')
            ax.axvspan(r['left']+.5,r['right']+.5,color='#c7def0')
            for end in regions[0]['ends']:
                if r['lo'] < end <= r['hi']:
                    ax.axvline(end, color='#8a3975', lw=.7, ls='--', zorder=3)
            ax.fill_between(x,depth[3*i+j],step='mid',color=COLORS[j],lw=.35)
            ax.set_xlim(x[0]-.5,x[-1]+.5)
            ax.set_ylim(0,peak*1.08)
            ax.set_yticks([0,peak] if j==0 else [])
            if j==0:
                ax.set_ylabel('Day '+y,rotation=0,ha='right',va='center',labelpad=9,weight='bold')
            if i==0:
                ax.set_title('Series '+rep,weight='bold',color=COLORS[j])
            if i==4:
                ax.set_xticks([x[0],x[-1]])
                ax.xaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
                ax.tick_params(axis='x',labelsize=8)
                ax.get_xticklabels()[0].set_ha("left")
                ax.get_xticklabels()[1].set_ha("right")
            else:
                ax.set_xticks([])
            ax.spines[['left','right','top']].set_visible(False)
            ax.spines['bottom'].set_color('#b6c3ce')
            ax.tick_params(axis='y',length=0,labelsize=8)
    ax=fig.add_subplot(grid[:3,3])
    ax.set_title('Within-gene usage',weight='bold',color=INK)
    for j,rep in enumerate('ABC'):
        ax.plot([-2,1,3,5,7],r['usage'][:,j],marker='os^'[j],ms=5,color=COLORS[j],label=rep)
    ax.set_xticks([-2,1,3,5,7])
    ax.set_xlabel('Day')
    ax.set_ylim(0,100)
    ax.yaxis.set_major_formatter(StrMethodFormatter('{x:.0f}%'))
    ax.grid(axis='y',alpha=.23)
    ax.spines[['right','top']].set_visible(False)
    tab=fig.add_subplot(grid[3:,3])
    tab.axis('off')
    rows=[[y]+[f'{v:.1f}' if np.isfinite(v) else 'NA' for v in line] for y,line in zip(LABELS,r['usage'])]
    t=tab.table(cellText=rows,colLabels=['Day','A (%)','B (%)','C (%)'],cellLoc='center',bbox=[0,0,1,.82])
    for (i,j),cell in t.get_celld().items():
        cell.set_edgecolor('white')
        cell.set_facecolor('#dae6ee' if i==0 else '#f0f5f7')
    fig.text(.386,.12,'Genomic position (bp)    /    Raw aligned read depth',ha='center',color=INK)
    fig.text(.044,.09,'M25 exon union and transcript ends (purple). Gold ticks mark genomic AAUAAA matches on the gene strand, including introns and flanks.',color=INK)
    fig.text(.044,.065,'Coverage uses unique, same-strand primary alignments. The vertical scale is shared across the 15 tracks on this page.',color=INK)
    fig.text(.044,.03,'Usage comes from resolved terminal-region counts. Overlapping windows can show the same reads. Baseline d0 is displayed as day −2.',color=INK)
    return fig


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=Path.cwd())
    parser.add_argument('--flank',type=int,default=250)
    parser.add_argument('--priority',action='store_true')
    parser.add_argument('genes',nargs='*')
    args=parser.parse_args()
    if args.flank<0 or (args.priority and args.genes):
        parser.error('Use nonnegative flanks and either --priority or gene names')
    genes=(HERE/'priority.txt').read_text().split() if args.priority else args.genes or ['Nabp1','Mrpl15','Qsox1']
    results=args.root/'results'
    selected=select(results,genes,args.flank)
    annotate(args.root / 'work/refs', selected)
    regions = [rows[0] for rows in selected.values()]
    out=results/'qc'/'utr_pileups'
    out.mkdir(parents=True,exist_ok=True)
    align=args.root/'work/upstream/results/align'
    with tempfile.TemporaryDirectory(dir=out) as scratch:
        tmp=Path(scratch)
        bed=tmp/'windows.bed'
        with bed.open('w') as f:
            for r in sorted(regions,key=lambda r:(r['chrom'],r['lo'])):
                print(r['chrom'],r['lo'],r['hi'],sep='\t',file=f)
        for i,s in enumerate(SAMPLES):
            print(f'{i+1}/15  {s}',flush=True)
            collect(align/(s+'.bam'),regions,i,bed,tmp)
    if not any(r['depth'].any() for r in regions):
        raise ValueError('No overlapping unique same-strand reads. Check genome and strandedness.')
    for key,rows in selected.items():
        name=re.sub('[^A-Za-z0-9_.-]','_',rows[0]['name'])+'_'+key
        print(name,flush=True)
        with PdfPages(out/(name+'.pdf')) as pdf:
            for r in rows:
                if not r['depth'].any():
                    print('WARNING: no matching coverage',r['region'])
                fig=page(r, rows)
                pdf.savefig(fig)
                fig.savefig(out/(name+'_'+r['label'].split()[0]+'.png'),dpi=160)
                plt.close(fig)
    print(out)


if __name__=='__main__':
    main()
