"""Audit published kinase summaries. Input is the paper's unmodified Word supplement.

Download from https://pmc.ncbi.nlm.nih.gov/articles/PMC13658129/#associated-data
or https://pmc-oa-opendata.s3.amazonaws.com/PMC13658129.1/44386_2026_86_MOESM1_ESM.docx
No model is loaded. These are secondary calculations using reported RMSD values.
"""
import argparse
import hashlib
import io
import json
from pathlib import Path
from statistics import median
from xml.etree import ElementTree
from zipfile import ZipFile

SHA = '7451cebde134e149c8288d1a845b47a7d5aa0c7b25a4a55f040ca884b041bf5f'


def summarize(raw):
    if hashlib.sha256(raw).hexdigest() != SHA:
        raise ValueError('Expected original 44386_2026_86_MOESM1_ESM.docx. Check for a revised supplement.')
    with ZipFile(io.BytesIO(raw)) as z:
        root = ElementTree.fromstring(z.read('word/document.xml'))
    tables = root.findall('.//{*}tbl')

    def records(i):
        for row in tables[i-1].findall('{*}tr')[1:]:
            yield [''.join(x.text or '' for x in col.findall('.//{*}t')).strip()
                   for col in row.findall('{*}tc')]

    exposures = {v[3]: v for v in records(13)}
    states = {}
    for v in records(10):
        if v[0]:
            kinase = v[0]
        if v[5] in exposures:
            states[kinase, v[1], v[5]] = v[4].split('DFG-')[-1]
    rows = []
    for v in records(12):
        k, drug, code = v[:3]
        e = exposures[code]
        if (e[1:4] != v[:3] or list(map(float, v[4:])) != list(map(float, e[9:])) or e[8] not in ('Yes', 'No')
                or states[k, drug, code] not in ('IN', 'OUT')):
            raise ValueError('Cannot establish a unique match between Tables S10, S12 and S13.')
        rows.append((code, states[k, drug, code], e[8] == 'Yes', float(v[4]), float(v[6])))
    if len(set(r[0] for r in rows)) != len(rows) or len(rows) != 12:
        raise ValueError('Unexpected published panel size.')

    def stats(group):
        out = dict(n=len(group), possibleBoltzTrainingOverlap=sum(r[2] for r in group))
        for idx, model in [(3, 'boltz2'), (4, 'chai1')]:
            out[model] = dict(within2A=sum(r[idx] <= 2 for r in group),
                              medianReportedRmsdA=round(median(r[idx] for r in group), 4))
        return out

    return dict(source='https://doi.org/10.1038/s44386-026-00086-x',
                supplementSha256=SHA, tables=[10, 12, 13], all=stats(rows),
                experimentalDfgOut=stats([r for r in rows if r[1]=='OUT']),
                experimentalDfgIn=stats([r for r in rows if r[1]=='IN']),
                notes='Published representative structures. Different sampling and selection rules. No TRKC or peptides.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('supplement', type=Path)
    print(json.dumps(summarize(parser.parse_args().supplement.read_bytes()), indent=2))
