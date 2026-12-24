import json
import math
from html import escape
from pathlib import Path

import gemmi


def write_structure_view(model: Path, output: Path) -> None:
    """Write an offline alpha-carbon trace for an imported single-chain model."""
    try:
        block = gemmi.cif.read_file(str(model)).sole_block()
        atoms = block.find('_atom_site.', ['label_asym_id', 'label_seq_id', 'label_atom_id',
                                           'Cartn_x', 'Cartn_y', 'Cartn_z'])
        positions = {}
        chain_id = None
        for chain, index, atom, x, y, z in atoms:
            if gemmi.cif.as_string(atom) != 'CA':
                continue
            index = int(index)
            if chain_id is not None and chain != chain_id:
                raise ValueError('Expected one protein chain')
            if index in positions:
                raise ValueError(f'Multiple alpha-carbon positions for residue {index}')
            chain_id = chain
            point = [float(x), float(y), float(z)]
            if not all(math.isfinite(value) for value in point):
                raise ValueError('Invalid alpha-carbon coordinates')
            positions[index] = [index, *point]
    except RuntimeError as error:
        raise ValueError(f'Cannot read mmCIF model: {error}') from error
    if not positions:
        raise ValueError('No alpha-carbon coordinates in model')

    points = [positions[index] for index in sorted(positions)]
    template = Path(__file__).with_name('structure_view.html').read_text(encoding='utf-8')
    page = template.replace('MODEL_POINTS', json.dumps(points)).replace('MODEL_NAME', escape(model.name))
    with output.open('x', encoding='utf-8') as file:
        file.write(page)
