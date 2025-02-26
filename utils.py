from Bio import PDB
import pandas as pd
import numpy as np
from typing import Tuple, List, Dict
from itertools import combinations
import py3Dmol

def validate_pdb_file(file_content: bytes) -> bool:
    """Validate if the uploaded file is a valid PDB file."""
    try:
        content = file_content.decode('utf-8')
        has_atom_record = any(line.startswith('ATOM  ') for line in content.split('\n'))
        has_header = any(line.startswith('HEADER') for line in content.split('\n'))
        return has_atom_record or has_header
    except:
        return False

def extract_coordinates(file_content: bytes) -> Tuple[pd.DataFrame, str]:
    """Extract residue coordinates from PDB file content. Returns a tuple of (DataFrame, message)."""
    try:
        parser = PDB.PDBParser(QUIET=True)
        from io import StringIO
        pdb_text = StringIO(file_content.decode('utf-8'))
        structure = parser.get_structure('protein', pdb_text)
        data = []
        for model in structure:
            for chain in model:
                for residue in chain:
                    coords = np.array([atom.get_coord() for atom in residue])
                    center_of_mass = coords.mean(axis=0)
                    data.append({
                        'Model': model.id,
                        'Chain': chain.id,
                        'Residue': residue.resname,
                        'Residue_Number': residue.id[1],
                        'X': round(center_of_mass[0], 3),
                        'Y': round(center_of_mass[1], 3),
                        'Z': round(center_of_mass[2], 3)
                    })
        df = pd.DataFrame(data)
        return df, "Successfully extracted coordinates"
    except Exception as e:
        return pd.DataFrame(), f"Error processing PDB file: {str(e)}"

def create_3d_view(pdb_content: bytes, selected_residues: List[int], color: str = 'blue') -> str:
    """Create a 3D visualization of selected residues."""
    view = py3Dmol.view(width=800, height=400)
    view.addModel(pdb_content.decode('utf-8'), "pdb")
    view.setStyle({'cartoon': {'color': 'gray', 'opacity': 0.5}})

    for res_num in selected_residues:
        view.addStyle({
            'resi': str(res_num)
        }, {
            'stick': {'color': color},
            'cartoon': {'color': color},
            'label': {'text': str(res_num), 'fontSize': 14, 'color': color}
        })

    if len(selected_residues) >= 2:
        for i, j in combinations(selected_residues, 2):
            view.addLine({
                'start': {'resi': str(i)},
                'end': {'resi': str(j)},
                'color': color,
                'dashed': True
            })

    view.zoomTo()
    return view._make_html()

def parse_residue_input(input_str: str, available_residues: List[int]) -> List[int]:
    """Parse comma-separated residue input and validate against available residues."""
    try:
        # Split by comma and convert to integers while strictly preserving input order
        residues = [int(x.strip()) for x in input_str.split(',') if x.strip()]
        # Validate against available residues while maintaining input order
        valid_residues = [r for r in residues if r in available_residues]
        if len(valid_residues) != len(residues):
            invalid = set(residues) - set(available_residues)
            print(f"Warning: Invalid residues ignored: {invalid}")
        return valid_residues
    except:
        return []

def calculate_spatial_relationships(df: pd.DataFrame, selected_residues: List[int]) -> Dict:
    """Calculate spatial relationships between selected residues."""
    if len(selected_residues) < 2:
        return {
            'distances': {},
            'angles': {},
            'identities': {},
            'ordered_pairs': [],
            'input_order': []
        }

    coords = {}
    identities = {}
    ordered_pairs = []
    distances = {}
    angles = {}

    # Store coordinates and identities in input order
    for res_num in selected_residues:
        res_data = df[df['Residue_Number'] == res_num].iloc[0]
        coords[res_num] = np.array([res_data['X'], res_data['Y'], res_data['Z']])
        identities[res_num] = res_data['Residue']

    # Calculate distances between residues in input order
    # Important: Generate pairs maintaining the input sequence for proper comparison
    for i, res1 in enumerate(selected_residues[:-1]):  # Exclude last residue as first number
        for res2 in selected_residues[i+1:]:  # Only pair with subsequent residues
            dist = np.linalg.norm(coords[res1] - coords[res2])
            key = f"{res1}→{res2}"
            distances[key] = round(dist, 3)
            ordered_pairs.append((res1, res2))

    # Calculate angles for triplets if there are at least 3 residues
    if len(selected_residues) >= 3:
        for i in range(len(selected_residues) - 2):
            res1 = selected_residues[i]
            res2 = selected_residues[i + 1]
            res3 = selected_residues[i + 2]

            v1 = coords[res2] - coords[res1]
            v2 = coords[res3] - coords[res2]

            cos_angle = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
            angle = np.degrees(np.arccos(np.clip(cos_angle, -1.0, 1.0)))
            angles[f"{res1}→{res2}→{res3}"] = round(angle, 3)

    return {
        'distances': distances,
        'angles': angles,
        'identities': identities,
        'ordered_pairs': ordered_pairs,
        'input_order': selected_residues
    }

def compare_spatial_relationships(rel1: Dict, rel2: Dict) -> Dict:
    """Compare spatial relationships between two structures."""
    diffs = {
        'distances': {},
        'angles': {},
        'matches': {
            'distances': {},
            'angles': {}
        },
        'identity_match': False,
        'spatial_match': False,
        'max_distance_diff': 0.0,
        'max_angle_diff': 0.0,
        'percent_differences': {
            'distances': {},
            'angles': {}
        }
    }

    # Compare residue types in input order
    if len(rel1['input_order']) == len(rel2['input_order']):
        # Check residue type matches in sequence
        types1 = [rel1['identities'][r] for r in rel1['input_order']]
        types2 = [rel2['identities'][r] for r in rel2['input_order']]
        diffs['identity_match'] = types1 == types2

        # Compare distances while maintaining input order correspondence
        pairs1 = rel1['ordered_pairs']
        pairs2 = rel2['ordered_pairs']

        if len(pairs1) == len(pairs2):
            # Iterate through pairs in order
            for (r1_a, r1_b), (r2_a, r2_b) in zip(pairs1, pairs2):
                key1 = f"{r1_a}→{r1_b}"
                key2 = f"{r2_a}→{r2_b}"

                dist1 = rel1['distances'][key1]
                dist2 = rel2['distances'][key2]

                # Store difference using structure 1's key format
                diff = abs(dist1 - dist2)
                diffs['distances'][key1] = round(diff, 3)

                # Calculate percent difference
                avg_dist = (dist1 + dist2) / 2
                percent_diff = (diff / avg_dist) * 100 if avg_dist != 0 else 0
                diffs['percent_differences']['distances'][key1] = round(percent_diff, 1)

                # Check if within threshold (3.0 Å)
                diffs['matches']['distances'][key1] = diff <= 3.0

        # Compare angles if available
        angles1 = rel1['angles']
        angles2 = rel2['angles']

        if angles1 and angles2 and len(angles1) == len(angles2):
            for (key1, angle1), (key2, angle2) in zip(angles1.items(), angles2.items()):
                diff = abs(angle1 - angle2)
                diffs['angles'][key1] = round(diff, 3)

                # Calculate percent difference
                avg_angle = (angle1 + angle2) / 2
                percent_diff = (diff / avg_angle) * 100 if avg_angle != 0 else 0
                diffs['percent_differences']['angles'][key1] = round(percent_diff, 1)

                # Check if within threshold (10.0°)
                diffs['matches']['angles'][key1] = diff <= 10.0

    # Calculate maximum differences
    if diffs['distances']:
        diffs['max_distance_diff'] = round(max(diffs['distances'].values()), 3)
    if diffs['angles']:
        diffs['max_angle_diff'] = round(max(diffs['angles'].values()), 3)

    # Determine overall spatial match
    all_distances_match = all(diffs['matches']['distances'].values()) if diffs['matches']['distances'] else False
    all_angles_match = all(diffs['matches']['angles'].values()) if diffs['matches']['angles'] else True
    diffs['spatial_match'] = all_distances_match and all_angles_match

    return diffs

def calculate_similarity_score(diffs: Dict) -> Dict:
    """Calculate similarity score between two structures based on spatial relationships."""
    distance_score = 0.0
    angle_score = 0.0

    # Calculate distance-based similarity using exponential decay
    if diffs['distances']:
        distance_similarities = [np.exp(-diff/3.0) for diff in diffs['distances'].values()]
        distance_score = (sum(distance_similarities) / len(distance_similarities)) * 100

    # Calculate angle-based similarity using exponential decay
    if diffs['angles']:
        angle_similarities = [np.exp(-diff/10.0) for diff in diffs['angles'].values()]
        angle_score = (sum(angle_similarities) / len(angle_similarities)) * 100

    # Calculate overall similarity score with weighted average
    if diffs['distances'] and diffs['angles']:
        overall_score = (0.6 * distance_score + 0.4 * angle_score)
    elif diffs['distances']:
        overall_score = distance_score
    elif diffs['angles']:
        overall_score = angle_score
    else:
        overall_score = 0.0

    return {
        'overall_score': round(overall_score, 1),
        'distance_score': round(distance_score, 1),
        'angle_score': round(angle_score, 1)
    }