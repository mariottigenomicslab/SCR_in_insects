#!/usr/bin/env python3
"""Make regions_r5.57.tsv.gz: positions of the CDS, the readthrough extension and the whole mRNA of the transcript
chosen for each gene (FlyBase r5.57 = dm3). You do not need to run it: the result is included.

usage: make_regions.py dmel-all-r5.57.gff.gz EXTENSION.gtf MAIN.gtf info_about_positions_second.tsv OUT.tsv.gz

EXTENSION.gtf = second_cds_ne_transcript_per_gene_6_5utr_0_3utr_with_selenoproteins.gtf   (starts 6 nt after the stop codon;
MAIN.gtf      = main_orf_18_5utr_15_3utr_CDS_appris_selected_one_transcript_per_gene_and_selenoproteins.gtf
                the 6 nt are added back here, and the CDS is taken complete, with its stop codon)
Extensions of 6 nt or less are not in the GTF. For them the published length is counted from the end of the CDS.
"""
import gzip,re,sys
from collections import defaultdict
gff,sec,main,info,out=sys.argv[1:]
LEN={l.split('\t')[0]:int(l.split('\t')[2]) for l in open(info) if l.startswith('FBgn')}
def gtf(p):
    d={}
    for l in open(p):
        f=l.rstrip("\n").split("\t")
        if len(f)<9: continue
        g=re.search(r'gene_id "([^"]+)"',f[8])[1]; t=re.search(r'transcript_id "([^"]+)"',f[8])[1]
        d.setdefault(g,[re.match(r"FBtr\d+",t)[0] if t.startswith("FBtr") else t,f[0],f[6],[]])[3].append((int(f[3]),int(f[4])))
    return d
S,M=gtf(sec),gtf(main)
want={v[0] for v in M.values()}|{v[0] for v in S.values()}
cds,ex=defaultdict(set),defaultdict(set)
with gzip.open(gff,"rt") as fh:
    for l in fh:
        if l.startswith("##FASTA"): break
        f=l.split("\t")
        if len(f)<9 or f[1]!="FlyBase" or f[2] not in("CDS","exon"): continue
        m=re.search(r"Parent=([^;\n]+)",f[8])
        for t in m[1].split(","):
            if t in want:(cds if f[2]=="CDS" else ex)[t].add((int(f[3]),int(f[4])))
def fmt(e): return ",".join(f"{a}-{b}" for a,b in sorted(e))
def spl(exons,strand):
    p=[x for a,b in sorted(exons) for x in range(a,b+1)]
    return p if strand=="+" else p[::-1]
def iv(pos):
    pos=sorted(pos); r=[]
    for x in pos:
        if r and x==r[-1][1]+1: r[-1][1]=x
        else: r.append([x,x])
    return r
miss=0
with gzip.open(out,"wt") as o:
    o.write("region\tgene_id\tchrom\tstrand\texons\ttranscript_id\n")
    for g,(t,c,st,_) in sorted(M.items()):
        if t in cds: o.write(f"main\t{g}\t{c}\t{st}\t{fmt(cds[t])}\t{t}\n")
        else: miss+=1
    for g,(t,c,st,e) in sorted(S.items()):
        if t not in ex: miss+=1; continue
        p=spl(ex[t],st); q=spl(e,st)
        try: i=p.index(q[0])
        except ValueError: miss+=1; continue
        o.write(f"extension\t{g}\t{c}\t{st}\t{fmt(iv(p[max(0,i-6):i]+q))}\t{t}\n")
    added=short=0
    for g,(t,c,st,_) in sorted(M.items()):
        # extensions of 6 nt or less are not in the GTF (it starts after 6 nt): first LEN nt after the CDS
        if g in S or g not in LEN or t not in cds: continue
        p=spl(ex[t],st); end=spl(cds[t],st)[-1]; q=p[p.index(end)+1:][:LEN[g]]
        if len(q)<LEN[g]: short+=1; continue
        o.write(f"extension\t{g}\t{c}\t{st}\t{fmt(iv(q))}\t{t}\n"); added+=1
    for g,(t,c,st,_) in sorted(M.items()):
        if t in ex: o.write(f"mrna\t{g}\t{c}\t{st}\t{fmt(ex[t])}\t{t}\n")
print('missing',miss,'extensions missing in the GTF, taken from the published length:',added,'no exon left:',short)
