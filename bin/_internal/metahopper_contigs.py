"""Assembler-reported circularity. Missing calls stay unknown."""
import csv
import gzip
from pathlib import Path
import re


def assembler_metrics(path, unicycler=False):
    result={}
    opener=gzip.open if str(path).endswith('.gz') else open
    with opener(path,'rt') as handle:
        for line in handle:
            if not line.startswith('>'):continue
            header=line[1:].strip();name=header.split()[0]
            match=re.search(r'\bcircular[=:](true|false|1|0)\b',header,re.I)
            circular=(match.group(1).lower() in ('true','1')) if match else False if unicycler else None
            depth=re.search(r'\bdepth[=:]([0-9.]+)x?\b',header,re.I)
            result[name]=dict(circular=circular,assembler_depth=float(depth.group(1)) if depth else None)
    return result


def write_metrics(path, rows):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=['contig','circular','assembler_depth'],delimiter='\t')
        writer.writeheader()
        for cid,row in rows.items():writer.writerow(dict(contig=cid,**row))


def load_metrics(path):
    path=Path(path)
    if not path.is_file():return {}
    result={}
    with path.open() as handle:
        for row in csv.DictReader(handle,delimiter='\t'):
            value=row.get('circular','').lower()
            result[row['contig']]=dict(circular=True if value in ('true','1') else False if value in ('false','0') else None,
                                      assembler_depth=float(row['assembler_depth']) if row.get('assembler_depth') else None)
    return result
