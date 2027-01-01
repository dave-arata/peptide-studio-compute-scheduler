"""Recheck the five structures against the suite's prior small-molecule panels.

Run in the docking environment from the public Scheduler repository. This
audit does not test for overlap with the model developer's training data.
"""
import argparse
from pathlib import Path
import sys

import gemmi
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold

sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
import studio_boltz_panel as panel
import studio_context_study as context
import studio_flex_validation as flex
import studio_geometry_study as geometry
import studio_recovery as recovery
import studio_state_study as states


def review(source):
    seen, scaffolds, proteins = set(), set(), {}
    for p, load in [(recovery.plan(),recovery.dataset), (flex.protocol()[0],flex.material),
                    (geometry.protocol(),geometry.material), (context.protocol(),context.material),
                    (states.protocol(),states.material)]:
        archive = load(p)
        for row in p['cases']:
            if row['track'] != 'ligand':
                continue
            code = row['code']
            seen.update([code,*row['inputs']])
            scaffolds.add(row['group'])
            proteins[code] = tuple(i for i,xyz in recovery.trace(archive[code]['pdb'],'A'))
    print(len(proteins),'prior ligand receptor chains')
    for case in panel.protocol()['cases']:
        code = case['code']
        if code in seen or case['ligand'] in seen:
            raise ValueError('Repeated structure or ligand component.')
        seq = panel.input_bytes(code).decode().split('sequence: "')[1].split('"')[0]
        chain = tuple(gemmi.expand_one_letter_sequence(seq,gemmi.ResidueKind.AA))
        scores = {k:len(recovery.alignment(chain,s))/min(len(chain),len(s)) for k,s in proteins.items()}
        highest = max(scores,key=scores.get)
        key = case['ligand']+'_ideal.sdf'
        raw = (source/key).read_bytes()
        if recovery.sha(raw)!=panel.protocol()['sources'][key]:
            raise ValueError('Use the original ideal input for '+case['ligand'])
        mol = Chem.MolFromMolBlock(raw.decode('utf8'))
        scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol)
        if scores[highest]>=.90:
            raise ValueError('Close receptor match '+code+' and '+highest)
        print(code,highest,round(scores[highest],5),scaffold,scaffold in scaffolds)
        proteins[code] = chain
        seen.update([code,case['ligand']])
        scaffolds.add(scaffold)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path)
    review(parser.parse_args().source)
