# Rivulet CDS 0.1.0

Rivulet CDS predicts coding intervals from genomic DNA on the CPU. It builds its models afresh for each invocation. It uses no external sequence collection, saved genome model, annotation file, or other gene caller.

## Algorithm

### Sequence representation and pooling

Encode A, C, G and T as two bits each. Store a sliding triplet code at each position on both strands. A pair of consecutive in-frame triplets indexes one of 4,096 hexamers. An ambiguous base interrupts the open reading frame (ORF).

Usually one model covers the input, including any small plasmids. For collections of many contigs, the program checks dispersion of GC content. With at least 16 contigs, at least 320 kb, mean length at most 60 kb and a 10th-to-90th percentile GC spread of at least 0.065, it considers multiple models. It pools each tetranucleotide with its reverse complement, initializes groups by GC quantiles weighted by contig length, and reassigns contigs by multinomial log likelihood with add-one smoothing. It stops after convergence or nine rounds. Small groups lose their members to larger groups. The group budget scales with total bases and mean length, up to 16 groups for short pieces and nine otherwise. This lets short fragments share statistics despite arbitrary orientation. Group count is a tuning parameter and has no intended taxonomic meaning.

### Stop set

For each group, scan all six frames under three hypotheses. TAA always terminates. Either both TAG and TGA terminate, or exactly one does. Estimate the union of bases covered by long ORFs at a 30-base sampling interval, across both strands. Count the additional coverage outside the standard-code union under each alternative. Scale the long-ORF threshold down from 540 bases on short contigs and allow an open edge. This avoids giving full credit to long extensions over another strong reading frame.

The better alternative must add over a fraction `0.12 + 0.52 max(0, GC - 0.39)` of the group, exceed 1.65 times the other gain plus 0.016 of the group, and have enough internal occurrences of the candidate sense codon. Groups of at most 15 kb retain all three stops. The decision determines the stop set, so the two TGA reassignments in codes 4 and 25 have the same treatment. No translation or amino acid assignment is required.

### Coding score

Collect stop-delimited ORFs, including open ends. Train on long examples with a plausible start or a clipped 5′ end. The typical seed minimum is 505 bases of coding sequence, falling to 350 for small viral inputs and as low as 180 on fragments. To limit contamination in GC-rich sequence, screen seeds with a GC-dependent position-specific base model, including a comparison against the reverse complement above 50% GC. Estimate the background from both orientations at all offsets.

The model forms a coding-to-background frequency ratio for each codon, regularized toward the position-specific prior. Let A be the product of the two single-codon ratios for a pair. With observed training count O and background expectation E, the smoothed pair ratio is R = (O + 10 A)/(E + 10). Each adjacent pair contributes `0.53 log(A) + b log(R/A) + 0.022`, clipped to the interval from −1.1 to 1.0. The dependence coefficient b is 1 for large inputs and 0.53 for the viral model. The second term captures information beyond the individual codons.

Provisional start choices in high-scoring ORFs provide a second training sample. Large inputs refit the coding counts on that sample. The smaller viral model retains its initial counts. For the final pass, cumulative sums from each stop toward the 5′ end score every start without rescanning its suffix. The start and stop codons are excluded from the pair sum. Penalized alternatives use less weight on the pair score, ORF length, and, for longer nonviral candidates, a positional model with GC drawn halfway toward 50%. These allow some latitude for genes of unusual composition.

### Initiation and selection

The initial start estimate combines the coding sum, ATG/GTG/TTG preference and a local ungapped match to the Shine-Dalgarno consensus AGGAGG. The six-base window starts 8–18 bases before the candidate. A lookup table scores contiguous matches, with a spacing penalty. Strong provisional ORFs train three signals per group.

- Start-codon frequencies shrink toward fixed prior fractions of 0.816, 0.110 and 0.074, then receive a correction for background prevalence.
- A histogram compares upstream binding scores to control sites sampled inside the same ORFs. Nearby strength classes share counts.
- A positional base-frequency table covers offsets −32 through +12 relative to the first start base. It skips the start codon and downweights the region used by the binding score.

Complete candidates normally require 96 bases, or 81 under the viral model. Rare ATC, ATT, ATA and CTG starts are penalized and restricted to long nonviral candidates lacking a sufficiently long conventional alternative downstream. A 5′-open candidate must cover at least 90 bases. Sequence at an edge is trimmed to whole codons in the selected frame. Partial calls have a smaller initiation cost.

Dynamic programming selects a chain of intervals on each contig, taking both strands into account. A prefix maximum handles distant predecessors. Nearby pairs receive a score for orientation and gap length. Same-strand one- and four-base overlaps get particular support. The search permits overlaps up to 90 bases and at most half the shorter call. Strong strand continuity and shorter genes get more support on inputs below 210 kb, a heuristic for viral genomes. A separate search for embedded ATG-initiated ORFs in viral calls requires independent evidence from the start region. It allows more overlap in very small, single-orientation genomes. If the whole path is empty, the program tries the best available conventional or edge ORF of at least 75 bases.

The constants are hand-set heuristics refined by checking the supplied development items. The learned counts and weights at run time come only from the current FASTA.

## Workflow

Run these commands from the directory containing `genecaller/`. The build writes the executable beside the source. It uses the GCC runtime archives when available to reduce startup overhead. The output path is supplied by the caller.

```sh
genecaller/build.sh
genecaller/run.sh ../dev/mini/i01/genome.fna test.gff 8
```

1. `run.sh` takes a FASTA path, GFF3 output path and maximum thread count. It sets passive OpenMP waiting and executes `rivulet`.
2. `main.cpp` schedules work. `dna.hpp` reads the first word of each FASTA header, encodes the sequences and assigns model groups.
3. `stats.hpp` surveys the stop sets and background, enumerates ORFs and estimates coding scores. `start.hpp` selects training examples and fits initiation scores.
4. `path.hpp` scores starts, resolves overlaps across each entire contig, and checks for embedded viral genes. `main.cpp` writes one GFF3 CDS row per call with 1-based inclusive coordinates, including a terminal stop when present. A score is a model score, with no probability interpretation. Edge calls carry `partial=true`.
5. OpenMP workers schedule contigs or pieces of long contigs. The piece containing the stop owns the ORF and can look upstream past its boundary. Thread-local integer counts are merged before fitting. Small inputs use fewer workers than the requested limit. The sole execution profile is CPU DNA. There is no GPU step.

Setting `RIVULET_TRACE=1` prints timing and model diagnostics to standard error.

## References

No external research papers, software implementations, databases or web sources were used. The local specification `../TASK.md` supplied the biological and interface hints. I used the supplied `../score.py` and `../dev/mini/` for evaluation. Development labels were used for scoring, error analysis and parameter selection.

## Development results

I timed 21 separate end-to-end launches per item in the development environment, requesting eight threads. The table gives median wall time in milliseconds, including shell startup, FASTA input, training, prediction and output. Build and scoring time are excluded. The files were reused across launches, so these are warm-cache measurements. Peak resident memory in KiB comes from one additional launch per item using GNU time. The mean is the official unweighted mean across the five original items.

| Item | F1 | Precision | Recall | Start accuracy | Median ms | Peak KiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| i01 | 0.98619 | 0.98619 | 0.98619 | 0.95518 | 9.698 | 5748 |
| i02 | 0.99740 | 0.99826 | 0.99653 | 0.93391 | 9.974 | 5684 |
| i03 | 0.98712 | 0.98614 | 0.98810 | 0.94378 | 9.219 | 5372 |
| i04 | 0.98182 | 1.00000 | 0.96429 | 0.96296 | 3.911 | 3624 |
| i05 | 1.00000 | 1.00000 | 1.00000 | 1.00000 | 3.053 | 3604 |
| Mean | 0.99050 | 0.99412 | 0.98702 | 0.95917 | — | — |

Mean false-positive rates were 0.000396 wrong end, 0.001464 shadow and 0.004022 orphan. All rows passed the scorer's validity checks. The model selected TGA as sense for i03, where this added about 43.2% coverage. The other four retained all three stops. The scorer counted eight distinct reference stops for i05, so that item's perfect result has little statistical weight as a performance estimate.

### Fragment checks

I also cut, reverse-complemented and shuffled fragments from i01–i03, using the supplied labels only to construct local scoring intervals. Fragments with a clipped start and fewer than 90 retained bases or a clipped stop were marked ignored. The two mixtures reuse development DNA and are separate from the five-item mean.

| Check | Contigs | Bases | F1 | Precision | Recall | Start accuracy | Median ms | Peak KiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| multi, 300–1,500 bp | 2124 | 1904490 | 0.97522 | 0.98092 | 0.96959 | 0.92570 | 31.259 | 11616 |
| multilong, 1–30 kb target | 126 | 1904762 | 0.98882 | 0.99048 | 0.98717 | 0.93349 | 20.966 | 11000 |

### Tradeoffs and checks

The first length-based stop test falsely suppressed TGA on i04, yielding F1 0.63265 there. A conservative GC guard improved i04 to 0.91262, but the first detector missed TGA reassignment on short fragments of i03 (F1 0.60101). The union-coverage approach that includes open edges raised that fragment check to 0.97401 in an intermediate build. Initiation, overlap and coding refinements followed. In a development sweep on the three larger intact items, changing the per-pair offset from 0 to 0.048 raised mean recall from 98.57% to 99.15% and lowered precision from 99.05% to 98.56%. I kept an intermediate offset of 0.022.

On an intermediate build with eight workers the short three-genome mixture took a median 185.58 ms over four launches under the default OpenMP waiting policy. Passive waiting took 28.35 ms over seven launches with identical F1. These timings are sensitive to process scheduling. The final launcher uses passive waiting and also limits parallelism on small items.

One- and eight-thread requests produced identical GFF3 bytes on the five originals and two mixtures. Reverse-complementing each contig, lowercasing it, and appending text to each header produced identical coordinates after mapping back. The same checks passed under AddressSanitizer and UndefinedBehaviorSanitizer.

### Reproduction commands

These are development commands from the writable work directory. The Python checks below are temporary scripts outside the delivered program. `measure.py` can be used for the original items alone by keeping only `../dev/mini` in its data list.

```sh
genecaller/build.sh
python3 mixed.py
python3 measure.py | tee measured.txt
for f in ../dev/mini/*/genome.fna multi/mix/genome.fna multilong/mix/genome.fna; do
    /usr/bin/time -f "$f %M" genecaller/run.sh "$f" rss.gff3 8
done
for f in ../dev/mini/*/genome.fna; do
    RIVULET_TRACE=1 genecaller/run.sh "$f" test.gff 8
done
python3 check.py
g++ -std=c++17 -O3 -fopenmp -Wall -Wextra -Wpedantic -fsyntax-only genecaller/main.cpp
g++ -std=c++17 -fopenmp -O1 -g -fsanitize=undefined,address -fno-omit-frame-pointer -o testmain genecaller/main.cpp
RUN=./testmain OMP_WAIT_POLICY=PASSIVE python3 check.py
```

Earlier experiments used the following invocations with evolving source, including a temporary build with runtime parameter overrides for the sweep. The helper names in this block refer to scratch files. The final tool has no dependency on them. The figures for these earlier experiments describe intermediate versions.

```sh
python3 inspectdev.py
python3 details.py
genecaller/build.sh
TRACE=1 python3 bench.py
python3 errors.py
python3 fragment.py
TRACE=1 python3 bench.py 1 short
TRACE=1 python3 bench.py 1 long
python3 mixed.py
P=8 python3 bench.py 4 multi
OMP_WAIT_POLICY=PASSIVE python3 bench.py 7 multi
python3 tuning.py && genecaller/build.sh && python3 sweep.py | tee sweep.out
python3 trials.py
```

#### mixed.py

```python
from pathlib import Path
import sys,random
sys.path.insert(0,'..')
from score import *
d=Path('../dev/mini')
for mode,lo,hi in [('multi',300,1500),('multilong',1000,30000)]:
    rng=random.Random(2525)
    mixed=[]
    for inp in sorted(d.iterdir()):
        frags=[]
        seqs=read_genome(inp/'genome.fna')
        gs=read_genes(inp/'truth.tsv')
        for cid,dna in seqs.items():
            begin=0
            while begin<len(dna):
                end=min(len(dna),begin+rng.randint(lo,hi))
                if end-begin<lo:break
                frag=dna[begin:end]
                flip=rng.choice([0,1])
                if flip:frag=frag.translate(COMPLEMENT)[::-1]
                rows=[]
                for g in gs:
                    if g.contig!=cid or g.left>end or g.right<=begin:continue
                    k=g.kind
                    l=max(g.left,begin+1)-begin
                    r=min(g.right,end)-begin
                    s=g.strand
                    if k=='ignore' or not begin<g.stop<=end:k='ignore'
                    elif not begin<g.start<=end:k='cds5p' if r-l+1>=90 else 'ignore'
                    if flip:
                        l,r,s=end-begin+1-r,end-begin+1-l,'-' if s=='+' else '+'
                    rows.append((l,r,s,k))
                frags.append((frag,rows))
                begin=end
        if inp.name<='i03':mixed+=frags
        if inp.name>'i04':continue
        for item,fs in ([('mix',mixed)] if inp.name=='i04' else []):
            if not fs:continue
            p=Path(mode)/item
            p.mkdir(parents=True,exist_ok=True)
            rng.shuffle(fs)
            with (p/'genome.fna').open('w') as f,(p/'truth.tsv').open('w') as t:
                print('contig','left','right','strand','kind',sep='\t',file=t)
                for j,(frag,rows) in enumerate(fs):
                    print('>c%d test\n%s'%(j,frag),file=f)
                    for l,r,s,k in rows:print('c%d'%j,l,r,s,k,sep='\t',file=t)
```

#### measure.py

```python
from pathlib import Path
import statistics, subprocess, sys, time
sys.path.insert(0, '..')
import score

out = Path('release-results')
for data in map(Path, ['../dev/mini', 'multi', 'multilong']):
    folder = out / data.name
    items = sorted(p.name for p in data.iterdir() if p.is_dir())
    times = {i: [] for i in items}
    for i in items:
        (folder/i).mkdir(exist_ok=True, parents=True)
    for repeat in range(21):
        for i in items:
            cmd = ['genecaller/run.sh', data/i/'genome.fna', folder/i/'out.gff3', '8']
            t = time.perf_counter_ns()
            subprocess.run(cmd, check=True)
            times[i].append((time.perf_counter_ns()-t)/1e6)
    for i in items:
        s = score.score_one(data, folder, data, i)
        print(data, i, statistics.median(times[i]), s)
    print(score.score_run(data, folder, data, None))
```

#### check.py

```python
from pathlib import Path
import sys,subprocess,time,os
sys.path.insert(0,'..')
import score
for d in map(Path,['../dev/mini','multi','multilong']):
    for p in sorted(d.iterdir()):
        genome=score.read_genome(p/'genome.fna')
        L={k:len(v) for k,v in genome.items()}
        def rc(s):return s.translate(score.COMPLEMENT)[::-1]
        def invoke(rev,threads):
            f=Path('reverse.fna') if rev else p/'genome.fna'
            o=Path('check.gff3')
            if rev:
                with f.open('w') as dest:
                    for k,v in genome.items():print('>'+k+' additional description\n'+rc(v).lower(),file=dest)
            subprocess.run([os.environ.get('RUN','genecaller/run.sh'),f,o,str(threads)],check=True)
            genes=score.read_predictions(o,L)
            assert not genes.n_invalid
            assert len(genes.valid)>0
            got={}
            for g in genes.valid:
                k=g.contig
                s=g.strand
                x,y=g.left,g.right
                if rev:x,y=L[k]-y+1,L[k]-x+1;s='+' if s=='-' else '-'
                dna=genome[k][x-1:y]
                if s=='-':dna=rc(dna)
                stop={'TAA','TAG','TGA'}
                if p.name=='i03':stop.remove('TGA')
                if p.name!='mix':assert all(dna[j:j+3] not in stop for j in range(0,len(dna)-3,3))
                if (s=='+' and x>3) or (s=='-' and L[k]-y>2):assert dna[:3] in {'ATG','GTG','TTG','CTG','ATC','ATT','ATA'}
                if (s=='+' and L[k]-y>2) or (s=='-' and x>3):assert dna[-3:] in stop
                key=k,s,y if s=='+' else x
                assert key not in got
                got[key]=x if s=='+' else y
            return got, o.read_bytes()
        a,one=invoke(False,1)
        b,many=invoke(False,8)
        assert one==many
        r,_=invoke(True,8)
        print(p,len(a),len(r),len(set(a)^set(r)),sum(a[k]!=r[k] for k in set(a)&set(r)),flush=True)
```

## Limits

- These are development measurements on data used while tuning. Hidden-item accuracy, resource usage and speed relative to established tools were not measured. The hidden data are unavailable and calling the comparison programs is prohibited. Verified-start accuracy and recovery were not measured because the supplied mini set has no verified-start files. GPU utilization was not measured because this is a CPU program.
- The development genomes have limited GC diversity and no labeled TAG reassignment or code 25 example. Performance on high-GC organisms, those reassignments and large metagenomic mixtures remains unmeasured. The grouping model can combine similar genomes or split an atypical region into a separate group.
- Each group has a single stop set. Local readthrough, mixed reassignment within a genome, programmed frameshifts, introns, assembly errors and genes crossing a circular origin are outside the model. Ambiguous bases break candidate intervals.
- The viral mode is inferred from total input size. Short bacterial assemblies or large viral collections can be misclassified. Weakly initiated short genes, extensive overlaps and genes unlike the training sample can be missed. A strong internal initiation signal can yield a spurious nested call.
- The program expects a seekable FASTA with unique first-word contig names. Coordinates and sequence counts are sized for microbial inputs. An input without any usable ORF can produce only a header.
