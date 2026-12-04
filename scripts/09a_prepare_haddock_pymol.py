"""Run in PyMOL: run /path/to/prepare_haddock_pymol.py

Or Terminal: pymol -cq /path/to/prepare_haddock_pymol.py
Or python3 /path/to/prepare_haddock_pymol.py (requires importable PyMOL).
Default ACTION='prepare' runs full preparation, including anchor restraints.
Set HADDOCK_PREP_ACTION=unambig to generate only anchor restraints.
Set HADDOCK_PREP_OUT to choose a different output directory.
No docking or topology generation is performed by this script.
"""
import csv
import os
import json
import math
from pathlib import Path
try:
    from pymol import cmd
except ImportError as exc:
    raise SystemExit(
        'PyMOL is required. Run this file inside PyMOL with run /path/to/prepare_haddock_pymol.py, '
        'or from Terminal with pymol -cq /path/to/prepare_haddock_pymol.py. '
        'Plain python3 works only in an environment where import pymol succeeds.'
    ) from exc

BASE = Path('/Users/kimluong/Desktop/Practicum/Ewing_Sarcoma_nsSNVs')
FOLDS_DIR = BASE / 'processed_data/E_Structure_Based_Prediction/folds_2026_10_31_04_27'
OUT_DIR = Path(os.environ.get('HADDOCK_PREP_OUT', str(BASE / 'processed_data/E_Structure_Based_Prediction/HADDOCK/inputs'))).expanduser()
RECEPTOR_IN = BASE / 'source_data/1jf1.pdb'
RANKED_CSV = Path(os.environ.get(
    'HADDOCK_RANKED_CSV',
    str(BASE / 'processed_data/D_Sequence_Based_Prediction/ranked_candidates_ba.csv'),
)).expanduser()

EXPECTED_PEPTIDES = (
    ('YMCNSSCMGG', 'YMCNSSCMGV'),
    ('RRPILTIITL', 'RMPILTIITL'),
    ('AMRNINPST', 'AMWNINPST'),
    ('AMRNINPSTA', 'AMWNINPSTA'),
    ('GMNRRPILTII', 'GMNRMPILTII'),
    ('LLRQAMRNI', 'LLRQAMWNI'),
    ('ALNKMFCQLA', 'ALNKMFFQLA'),
    ('LLGRNSFEVRV', 'LLGRNSFEVCV'),
    ('VLAPIGLVLIV', 'VLAPTGLVLIV'),
)

# 'prepare' builds coordinates and candidate restraints.
# After review/editing active_residues_to_review.txt, change to 'finalize' and rerun.
ACTION = os.environ.get('HADDOCK_PREP_ACTION', 'prepare').strip().lower()
# FOLDS_DIR is retained for your project paths; this workflow builds fresh
# peptide conformations and does not extract AF3 structures.

AA3 = dict(zip(
    'ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR'.split(),
    'ACDEFGHIKLMNPQRSTVWY'))

def write_csv(path, rows, fields):
    with Path(path).open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)

def clean_pdb(path):
    """Blank SEGID; preserve PDB chain IDs; end with one END record."""
    lines = []
    for line in Path(path).read_text().splitlines():
        if line.startswith(('ATOM  ', 'HETATM')):
            line = line.ljust(80)
            line = line[:72] + '    ' + line[76:]
        if line.strip() not in ('END', 'ENDMDL'):
            lines.append(line)
    Path(path).write_text('\n'.join(lines) + '\nEND\n')

def seq_of(selection):
    return ''.join(AA3[a.resn] for a in cmd.get_model(
        f'({selection}) and name CA', state=1).atom)

def atom(obj, residue, name):
    return f'({obj} and resi {residue} and name {name})'

def angle_error(a, b):
    return abs((a - b + 180) % 360 - 180)

def build_peptide(sequence, name, shape, output):
    cmd.fab(sequence, name, resi=1, chain='B', ss=3 if shape == 'extended' else 1)
    if shape == 'ppii_like':
        # PPII-like: phi=-75, psi=145 degrees. Do not rotate cyclic Pro N-CA bonds.
        # Pro phi is retained from the builder and recorded in the geometry CSV.
        for i in range(1, len(sequence) + 1):
            if i > 1 and sequence[i-1] != 'P':
                cmd.set_dihedral(atom(name,i-1,'C'), atom(name,i,'N'),
                                 atom(name,i,'CA'), atom(name,i,'C'), -75)
            if i < len(sequence):
                cmd.set_dihedral(atom(name,i,'N'), atom(name,i,'CA'),
                                 atom(name,i,'C'), atom(name,i+1,'N'), 145)
    cmd.remove(f'{name} and hydro')
    cmd.alter(name, "chain='B'; segi=''")
    cmd.sort(name)
    assert seq_of(name) == sequence, f'Sequence mismatch: {name}'
    geometry = []
    for i, aa in enumerate(sequence, 1):
        phi = cmd.get_dihedral(atom(name,i-1,'C'),atom(name,i,'N'),
                               atom(name,i,'CA'),atom(name,i,'C')) if i > 1 else None
        psi = cmd.get_dihedral(atom(name,i,'N'),atom(name,i,'CA'),
                               atom(name,i,'C'),atom(name,i+1,'N')) if i < len(sequence) else None
        if shape == 'ppii_like':
            if phi is not None and aa != 'P':
                assert angle_error(phi,-75) < 1.0, f'Phi setting failed: {name}/{i}'
            if psi is not None:
                assert angle_error(psi,145) < 1.0, f'Psi setting failed: {name}/{i}'
        geometry.append(dict(conformation=shape,residue=i,amino_acid=aa,
                             phi_deg=phi,psi_deg=psi,
                             note='Pro phi retained from builder' if shape=='ppii_like' and aa=='P' else ''))
    cmd.save(str(output), name, state=1)
    clean_pdb(output)
    return geometry

def write_air(path, active_residues, peptide_length):
    # Molecule 1 (heavy-chain receptor) segid A; molecule 2 (peptide) segid B.
    target = ' or '.join(f'resid {i}' for i in range(1, peptide_length+1))
    lines = ['! Template-derived ambiguous interface restraints; not measured distances.',
             '! Same HLA active residues for WT and mutant; peptide residues are passive.',
             '! 2.0 2.0 0.0 gives an effective-distance interval 0-2 A under AIR averaging.']
    for residue in active_residues:
        lines += [f'assign (segid A and resid {residue})',
                  f'       (segid B and ({target})) 2.0 2.0 0.0']
    Path(path).write_text('\n'.join(lines)+'\n')

def prepare_haddock(csv_path, native_pdb, output_dir='haddock_inputs', cutoff='5.0'):
    """Build peptides + candidate restraints for a two-body HLA-heavy-chain pilot."""
    csv_path, native_pdb = Path(csv_path).expanduser(), Path(native_pdb).expanduser()
    out = Path(output_dir).expanduser().resolve()
    if out.exists() and any(out.iterdir()):
        raise ValueError('Use an empty output directory to avoid overwriting preparation files.')
    with csv_path.open(newline='') as handle:
        rows = list(csv.DictReader(handle))
    required = {'rank','mutant_peptide','wt_peptide','length'}
    if not rows or not required.issubset(rows[0]):
        raise ValueError('CSV needs rank, mutant_peptide, wt_peptide, length.')
    ranks = [int(r['rank']) for r in rows]
    if len(ranks) != len(set(ranks)):
        raise ValueError('Duplicate ranks in CSV.')
    rows.sort(key=lambda r:int(r['rank']))
    if sorted(ranks) != list(range(1, len(EXPECTED_PEPTIDES) + 1)):
        raise ValueError('Use the updated candidate CSV with ranks 1 through 9.')
    for row, (wt, mut) in zip(rows, EXPECTED_PEPTIDES):
        if (row['wt_peptide'], row['mutant_peptide'], int(row['length'])) != (wt, mut, len(wt)):
            raise ValueError(f"Rank {row['rank']} does not match the updated peptide list.")
    out.mkdir(parents=True, exist_ok=True)
    native = 'hdprep_native'
    cmd.load(str(native_pdb), native)
    if cmd.count_states(native) != 1:
        raise ValueError('Supply a single coordinate model for 1JF1.')
    cmd.remove(f'{native} and (not polymer.protein or hydro)')
    cmd.remove(f'{native} and not (alt ""+A)')
    cmd.alter(native, "alt=''; segi=''")
    native_seq = seq_of(f'{native} and chain C')
    if native_seq != 'ELAGIGILTV':
        raise ValueError('Expected experimental 1JF1 chain C sequence ELAGIGILTV.')
    if not cmd.count_atoms(f'{native} and chain A'):
        raise ValueError('HLA chain A missing.')
    receptor = 'hdprep_receptor'
    cmd.create(receptor, f'{native} and chain A', source_state=1)
    cmd.save(str(out/'receptor_HLA_A.pdb'), receptor)
    clean_pdb(out/'receptor_HLA_A.pdb')
    # Keep an untouched native peptide for later pose comparison, not an ensemble member.
    cmd.save(str(out/'native_peptide_bound_reference.pdb'), f'{native} and chain C')
    clean_pdb(out/'native_peptide_bound_reference.pdb')
    hla_atoms = cmd.get_model(f'{native} and chain A').atom
    pep_atoms = cmd.get_model(f'{native} and chain C').atom
    contacts = {}
    for a in hla_atoms:
        if a.symbol.upper() == 'H': continue
        key = (a.resi,a.resn)
        dist = min(math.dist(a.coord,b.coord) for b in pep_atoms if b.symbol.upper()!='H')
        contacts[key] = min(contacts.get(key,float('inf')),dist)
    candidates = []
    for (resi,resn),dist in contacts.items():
        if dist <= float(cutoff):
            if not resi.lstrip('-').isdigit():
                raise ValueError('Insertion code at groove residue; renumber and map before proceeding.')
            candidates.append(dict(chain='A',residue=int(resi),resname=resn,
                                   min_native_peptide_distance_A=round(dist,4)))
    candidates.sort(key=lambda r:r['residue'])
    if not candidates: raise ValueError('No native peptide contacts found.')
    write_csv(out/'groove_candidates.csv',candidates,
              ['chain','residue','resname','min_native_peptide_distance_A'])
    active = [r['residue'] for r in candidates]
    (out/'active_residues_to_review.txt').write_text(','.join(map(str,active))+'\n')
    manifest=[]
    jobs=[(f"rank{r['rank']}",typ,r[col],int(r['length']))
          for r in rows for typ,col in [('mut','mutant_peptide'),('wt','wt_peptide')]]
    jobs.append(('native','peptide',native_seq,len(native_seq)))
    for rank,typ,seq,length in jobs:
        seq=seq.strip().upper()
        if len(seq)!=length or any(aa not in AA3.values() for aa in seq):
            raise ValueError(f'Invalid sequence: {rank}/{typ}')
        name=f'{rank}_{typ}_{length}mer';folder=out/name;folder.mkdir()
        coords=[];geometry=[]
        for shape in ['extended','helix','ppii_like']:
            obj=f'hdprep_{name}_{shape}';p=folder/f'{shape}.pdb'
            geometry+=build_peptide(seq,obj,shape,p);coords.append(p.read_text());cmd.delete(obj)
        # A multi-MODEL PDB ensemble contains three models of ONE sequence.
        blocks=[]
        for i,text in enumerate(coords,1):
            atoms=[l for l in text.splitlines() if l.startswith(('ATOM  ','HETATM','TER'))]
            blocks += [f'MODEL     {i:4d}',*atoms,'ENDMDL']
        (folder/'peptide_ensemble.pdb').write_text('\n'.join(blocks)+'\nEND\n')
        write_csv(folder/'backbone_geometry.csv',geometry,
                  ['conformation','residue','amino_acid','phi_deg','psi_deg','note'])
        write_air(folder/'candidate_ambig.tbl',active,length)
        settings={'molecule1':'receptor_HLA_A.pdb','molecule1_segid':'A',
                  'molecule2':name+'/peptide_ensemble.pdb','molecule2_segid':'B',
                  'peptide_N_terminus':'NH3+','peptide_C_terminus':'COO-',
                  'peptide_cyclic':False,'peptide_fully_flexible_residues':[1,length],
                  'restraints_status':'candidate; inspect groove selection and native redocking first',
                  'receptor_scope':'HLA heavy chain only; beta-2-microglobulin not included',
                  'receptor_terminal_policy':'choose explicitly; truncated heavy-chain C terminus is not native'}
        (folder/'preparation_settings.json').write_text(json.dumps(settings,indent=2)+'\n')
        manifest.append(dict(job=name,sequence=seq,length=length,
                             ensemble=f'{name}/peptide_ensemble.pdb',
                             candidate_restraints=f'{name}/candidate_ambig.tbl'))
    write_csv(out/'manifest.csv',manifest,
              ['job','sequence','length','ensemble','candidate_restraints'])
    # Inspect the experimental groove with its native ligand.
    cmd.hide('everything',native);cmd.show('cartoon',f'{native} and chain A')
    cmd.show('sticks',f'{native} and chain C')
    cmd.select('hdprep_groove_candidates',f'{native} and chain A and resi '+ '+'.join(map(str,active)))
    cmd.show('sticks','hdprep_groove_candidates');cmd.color('cyan','hdprep_groove_candidates')
    cmd.zoom(f'{native} and chain C',8)
    cmd.delete(receptor)
    generate_anchor_restraints(str(native_pdb), str(out / 'anchor_restraints'))
    print(f'Prepared {len(jobs)} sequences, three conformations each, in {out}')
    print('Review active_residues_to_review.txt and groove_candidates.csv before using candidate_ambig.tbl.')
    print('Length-matched anchor restraints are in anchor_restraints/. Optional: add them to the matched second docking run.')
    print('Terminal chemistry must still be set in HADDOCK topology generation.')

def finalize_restraints(output_dir='haddock_inputs', active_file=''):
    """After review: finalize_restraints haddock_inputs, haddock_inputs/active_residues_to_review.txt"""
    out=Path(output_dir).expanduser().resolve()
    p=Path(active_file).expanduser() if active_file else out/'active_residues_to_review.txt'
    ids=[int(v) for v in p.read_text().replace('\n',',').split(',') if v.strip()]
    if not ids or len(ids)!=len(set(ids)):raise ValueError('Active IDs must be a nonempty unique list.')
    atoms=(out/'receptor_HLA_A.pdb').read_text().splitlines()
    present={int(l[22:26]) for l in atoms if l.startswith('ATOM  ')}
    if not set(ids).issubset(present):raise ValueError('Selected active residue not in receptor.')
    with (out/'manifest.csv').open() as handle:rows=list(csv.DictReader(handle))
    for row in rows:write_air(out/row['job']/'ambig.tbl',ids,int(row['length']))
    print('Wrote ambig.tbl for every sequence using the reviewed receptor list.')


def generate_anchor_restraints(native_pdb='', output_dir='', margin='1.0'):
    """Write template-derived P2/Pomega backbone-position restraints only.

    Three non-collinear HLA CA reference points locate each anchor CA.
    These are positional restraints, NOT side-chain insertion or hydrogen bonds.
    For non-10mers, native P10 maps to the target C-terminal position: an
    explicit canonical-anchor hypothesis, not a length-specific validation.
    """
    out = Path(output_dir or OUT_DIR / 'anchor_restraints').expanduser().resolve()
    tolerance = float(margin)
    if not 0 < tolerance <= 3:
        raise ValueError('Use a positive distance margin <= 3 A; default 1 A is exploratory.')
    source = Path(native_pdb or RECEPTOR_IN).expanduser()

    def read_atoms(path, chain):
        atoms = {}
        for line in Path(path).read_text().splitlines():
            if line.startswith('ENDMDL'): break
            if not line.startswith('ATOM  ') or line[21] != chain: continue
            if line[16] not in (' ', 'A'): continue
            if line[26] != ' ': raise ValueError('Insertion codes require an explicit residue mapping.')
            key = (int(line[22:26]), line[12:16].strip())
            atoms.setdefault(key, (line[17:20].strip(), tuple(float(line[i:i+8]) for i in (30,38,46))))
        return atoms

    if source.is_file():
        hla, peptide = read_atoms(source, 'A'), read_atoms(source, 'C')
        sources = [str(source)]
    else:
        # Previous prepare action saved these in the original coordinate frame.
        receptor = OUT_DIR / 'receptor_HLA_A.pdb'
        reference = OUT_DIR / 'native_peptide_bound_reference.pdb'
        if not receptor.is_file() or not reference.is_file():
            raise FileNotFoundError('Need original bound 1JF1 at ' + str(source) +
                ' or both saved receptor_HLA_A.pdb and native_peptide_bound_reference.pdb.')
        hla, peptide = read_atoms(receptor, 'A'), read_atoms(reference, 'C')
        sources = [str(receptor), str(reference)]
    peptide_ca = sorted((k[0], v) for k,v in peptide.items() if k[1]=='CA')
    seq = ''.join(AA3.get(v[0], '?') for _,v in peptide_ca)
    if seq != 'ELAGIGILTV':
        raise ValueError('Expected bound 1JF1 peptide ELAGIGILTV on chain C; got ' + seq)
    if len([k for k in hla if k[1]=='CA']) < 170:
        raise ValueError('Expected 1JF1 HLA heavy chain A with original numbering.')
    records=[]
    for anchor in (2,10):
        source_residue, source_atom = peptide_ca[anchor - 1]
        pos = source_atom[1]
        # Restrict reference atoms to the peptide-binding platform, residues 1-180.
        nearest = sorted((math.dist(pos,v[1]), k[0], v[1]) for k,v in hla.items()
                         if k[1]=='CA' and 1 <= k[0] <= 180)
        if not nearest or nearest[0][0] > 12:
            raise ValueError('Peptide and receptor do not appear to share a bound coordinate frame.')
        chosen = nearest[:2]
        for candidate in nearest[2:]:
            u=[chosen[1][2][i]-chosen[0][2][i] for i in range(3)]
            v=[candidate[2][i]-chosen[0][2][i] for i in range(3)]
            cross=(u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0])
            if math.sqrt(sum(x*x for x in cross)) > 2.0:
                chosen.append(candidate);break
        if len(chosen)!=3: raise ValueError('Could not find three non-collinear reference atoms.')
        for distance,residue,_ in chosen:
            records.append(dict(native_anchor=anchor,native_pdb_residue=source_residue,hla_residue=residue,hla_atom='CA',
                                peptide_atom='CA',distance_A=round(distance,3),margin_A=tolerance))
    out.mkdir(parents=True, exist_ok=True)
    paths=[out/f'unambig_{n}mer.tbl' for n in range(8,12)]
    paths += [out/'anchor_reference_distances.csv', out/'anchor_restraint_provenance.json']
    if any(p.exists() for p in paths):
        raise FileExistsError('Restraint output already exists; choose a new output directory.')
    for length,path in zip(range(8,12),paths[:4]):
        lines=['! Template-derived P2/Pomega CA positional restraints from bound 1JF1.',
               '! HLA segid A; target peptide segid B, numbered 1..length.',
               '! Six separate single-atom-pair restraints; no grouped OR selections.',
               '! Not side-chain insertion restraints; no central peptide restraints.',
               '! Non-10mer lengths assume the same canonical anchor backbone positions.']
        for r in records:
            target = 2 if r['native_anchor']==2 else length
            lines += [f"assign (segid A and resid {r['hla_residue']} and name CA)",
                      f"       (segid B and resid {target} and name CA) "
                      f"{r['distance_A']:.3f} {tolerance:.3f} {tolerance:.3f}"]
        path.write_text('\n'.join(lines)+'\n')
    write_csv(paths[4],records,['native_anchor','native_pdb_residue','hla_residue','hla_atom','peptide_atom','distance_A','margin_A'])
    paths[5].write_text(json.dumps(dict(reference='1JF1',sources=sources,
        native_peptide=seq,reference_chains=dict(HLA='A',peptide='C'),
        target_segids=dict(HLA='A',peptide='B'),margin_A=tolerance,
        strategy='Three nearby non-collinear HLA CA atoms per peptide anchor CA',
        caveat='Exploratory template-derived backbone placement; not validation of binding or side-chain anchoring.'),indent=2)+'\n')
    print('Created ONLY four unambig files and two provenance files in: ' + str(out))
    print('Upload the length-matched .tbl under Unambiguous distance restraints.')
    print('Keep existing AIRs/settings for the matched interface-only versus interface+anchors pilot.')

cmd.extend('generate_anchor_restraints',generate_anchor_restraints)
cmd.extend('prepare_haddock',prepare_haddock)
cmd.extend('finalize_restraints',finalize_restraints)

def main():
    if ACTION == 'prepare':
        for path in (RANKED_CSV, RECEPTOR_IN):
            if not path.is_file():
                raise FileNotFoundError(f'Required input not found: {path}')
        prepare_haddock(str(RANKED_CSV), str(RECEPTOR_IN), str(OUT_DIR))
    elif ACTION == 'unambig':
        generate_anchor_restraints()
    elif ACTION == 'finalize':
        finalize_restraints(str(OUT_DIR), str(OUT_DIR / 'active_residues_to_review.txt'))
    else:
        raise ValueError("ACTION must be 'prepare', 'finalize' or 'unambig'.")

# PyMOL's run command does not consistently use __name__ == '__main__'.
# This is intentionally a runnable workflow, so executing the file calls main.
if __name__ == '__main__':
    # Give plain Python a headless PyMOL session. PyMOL -cq already has one.
    import pymol
    pymol.finish_launching(['pymol', '-cq'])
main()
