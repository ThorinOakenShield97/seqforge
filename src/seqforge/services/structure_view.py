import json
import math
from html import escape
from pathlib import Path

import gemmi

from seqforge.models.alignment import global_alignment
from seqforge.models.molecule_type import MoleculeType
from seqforge.models.sequence import Sequence


def _reference_trace(reference: Path, chain: str | None, points: list, residues: dict) -> dict:
    structure = gemmi.read_structure(str(reference))
    if not len(structure):
        raise ValueError('Reference has no coordinate model')
    chains = {}
    for part in structure[0]:
        rows = []
        for residue in part.first_conformer():
            info = gemmi.find_tabulated_residue(residue.name)
            atom = residue.get_ca()
            if info.is_amino_acid() and atom and info.one_letter_code.isupper():
                rows.append((info.one_letter_code, atom.pos, residue.seqid.num))
        if rows:
            chains[part.name] = rows
    if chain is None and len(chains) == 1:
        chain = next(iter(chains))
    if chain not in chains:
        raise ValueError('Choose a reference protein chain with --chain: ' + ', '.join(chains))

    rows = chains[chain]
    predicted = ''.join(gemmi.find_tabulated_residue(residues[p[0]][0]).one_letter_code for p in points)
    observed = ''.join(row[0] for row in rows)
    first, second = global_alignment(Sequence('prediction', predicted, MoleculeType.PROTEIN),
                                     Sequence('reference', observed, MoleculeType.PROTEIN))
    fixed, moving = [], []
    i = j = 0
    for a, b in zip(first, second):
        if a == b and a != '-':
            fixed.append(gemmi.Position(*points[i][1:]))
            moving.append(rows[j][1])
        i += a != '-'
        j += b != '-'
    if len(fixed) < 3:
        raise ValueError('At least three matching alpha carbons are required for superposition')
    fit = gemmi.superpose_positions(fixed, moving)
    transformed = []
    for _, position, number in rows:
        p = fit.transform.apply(position)
        transformed.append([number, p.x, p.y, p.z])
    if not math.isfinite(fit.rmsd) or not all(math.isfinite(v) for row in transformed for v in row[1:]):
        raise ValueError('Cannot superpose these coordinates')
    return dict(points=transformed, chain=chain, matched=len(fixed), rmsd=fit.rmsd)


def _secondary_structure(block, chain_id, positions):
    """Read annotated intervals using the same label coordinates as the Cα trace."""
    labels = {}
    kinds = {'HELX_RH_AL_P': 'Alpha helix', 'HELX_LH_AL_P': 'Alpha helix',
             'STRN': 'Beta strand', 'TURN_TY1_P': 'Turn', 'TURN_P': 'Turn'}
    bounds = ['beg_label_asym_id', 'beg_label_seq_id', 'end_label_asym_id', 'end_label_seq_id']
    for category in ('_struct_conf.', '_struct_sheet_range.'):
        fields = bounds + ['conf_type_id'] if category == '_struct_conf.' else bounds
        for row in block.find(category, fields):
            if row[0] != chain_id or row[2] != chain_id:
                continue
            label = kinds.get(row[4]) if len(row) == 5 else 'Beta strand'
            if label and row[1].isdigit() and row[3].isdigit():
                for index in range(max(int(row[1]), min(positions)), min(int(row[3]), max(positions)) + 1):
                    if index in positions:
                        labels[index] = label
    return labels


def write_structure_view(model: Path, output: Path, reference: Path | None = None,
                         chain: str | None = None) -> None:
    """Write an offline alpha-carbon trace for an imported single-chain model."""
    if chain is not None and reference is None:
        raise ValueError('--chain requires --reference')
    try:
        block = gemmi.cif.read_file(str(model)).sole_block()
        metrics = block.find_values('_ma_qa_metric.type')
        has_plddt = any(value.lower() == 'plddt' for value in metrics)
        atoms = block.find('_atom_site.', ['label_asym_id', 'label_seq_id', 'label_atom_id',
                                           'Cartn_x', 'Cartn_y', 'Cartn_z', 'label_comp_id',
                                           '?B_iso_or_equiv'])
        positions = {}
        residues = {}
        chain_id = None
        for row in atoms:
            chain_name, index, atom, x, y, z, name = (row[k] for k in range(7))
            if gemmi.cif.as_string(atom) != 'CA':
                continue
            index = int(index)
            if chain_id is not None and chain_name != chain_id:
                raise ValueError('Expected one protein chain')
            if index in positions:
                raise ValueError(f'Multiple alpha-carbon positions for residue {index}')
            chain_id = chain_name
            point = [float(x), float(y), float(z)]
            if not all(math.isfinite(value) for value in point):
                raise ValueError('Invalid alpha-carbon coordinates')
            confidence = None
            if has_plddt and row.has(7):
                value = gemmi.cif.as_number(row[7])
                if 0 <= value <= 100:
                    confidence = value
            positions[index] = [index, *point]
            residues[index] = [gemmi.cif.as_string(name), confidence]
        if not positions:
            raise ValueError('No alpha-carbon coordinates in model')
        points = [positions[index] for index in sorted(positions)]
        comparison = _reference_trace(reference, chain, points, residues) if reference else None
    except RuntimeError as error:
        raise ValueError(f'Cannot read structure: {error}') from error

    template = Path(__file__).with_name('structure_view.html').read_text(encoding='utf-8')
    secondary = _secondary_structure(block, chain_id, positions)
    data = json.dumps(dict(residues=residues, reference=comparison, secondary=secondary)).replace('<', r'\u003c')
    page = template.replace('MODEL_POINTS', json.dumps(points)).replace('MODEL_DATA', data)
    with output.open('x', encoding='utf-8') as file:
        file.write(page.replace('MODEL_NAME', escape(model.name)))
