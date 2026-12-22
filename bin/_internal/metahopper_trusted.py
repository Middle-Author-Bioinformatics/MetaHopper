"""Recruit raw templates before fastp, preserving both mates of a matching pair."""
import argparse
import json
from pathlib import Path
from bin._internal.metahopper_layout import run_path
from bin._internal.core import Pools,stream_mapping
from bin._internal.metahopper_state import atomic_json


def recruit(runner,args,out,ck):
    from bin._internal.metahopper_pipeline import load_sequences,write_fasta,note
    trusted=getattr(args,'trusted_contigs',None)
    if not trusted:return args
    directory=run_path(out, 'recruited_reads');directory.mkdir(exist_ok=True)
    suffixes=('R1','R2') if args.read2 else ('SE',)
    outputs=[directory/('trusted.'+s+'.fq.gz') for s in suffixes]
    manifest=directory/'recruitment.json'
    if not ck.get('trusted_reads',inputs=[trusted,args.read1,args.read2],required=[manifest,*outputs]):
        seqs=load_sequences(trusted)
        if not seqs:raise ValueError('Trusted-contig FASTA contains no sequences')
        reference=directory/'trusted_contigs.fasta';write_fasta(reference,seqs.items())
        for path in directory.glob('trusted.*.fq.gz'):path.unlink()
        pool=Pools(directory)
        note('1b   Recruit raw reads to trusted contigs; retain both mates when either maps')
        try:
            _,routing=stream_mapping(runner,reference,[args.read1]+([args.read2] if args.read2 else []),args.threads,
                                     'trusted_recruitment',contig_bins={cid:'trusted' for cid in seqs},pools=pool,
                                     recruit_mates=True,minimum_mapq=0)
        finally:pool.close()
        if not pool.counts.get('trusted'):raise ValueError('No raw reads mapped to --trusted-contigs; check the reference and reads')
        atomic_json(manifest,dict(schema='metahopper-trusted-reads-1',reference=str(Path(trusted).resolve()),
                    raw_read1=args.read1,raw_read2=args.read2,read_records=pool.counts['trusted'],routing=routing,
                    policy='BWA-MEM defaults; any mapped primary placement; keep both mates'))
        ck.done('trusted_reads',[manifest,*outputs])
    qc_args=argparse.Namespace(**vars(args))
    qc_args.read1=str(outputs[0]);qc_args.read2=str(outputs[1]) if args.read2 else None
    return qc_args
