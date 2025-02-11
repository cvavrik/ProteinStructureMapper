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
        residues = [int(x.strip()) for x in input_str.split(',') if x.strip()]
        valid_residues = [r for r in residues if r in available_residues]
        return valid_residues
    except:
        return []

def calculate_spatial_relationships(df: pd.DataFrame, selected_residues: List[int]) -> Dict:
    """Calculate spatial relationships between selected residues."""
    if len(selected_residues) < 2:
        return {'distances': {}, 'angles': {}, 'identities': {}}

    coords = []
    identities = {}
    ordered_pairs = []  # Store pairs in order of selection

    # Get coordinates and residue identities in the order of selected residues
    for res_num in selected_residues:
        res_data = df[df['Residue_Number'] == res_num].iloc[0]
        coords.append(np.array([res_data['X'], res_data['Y'], res_data['Z']]))
        identities[res_num] = res_data['Residue']

    # Calculate distances preserving input order
    distances = {}
    for i in range(len(selected_residues) - 1):
        for j in range(i + 1, len(selected_residues)):
            res1, res2 = selected_residues[i], selected_residues[j]
            dist = np.linalg.norm(coords[i] - coords[j])
            pair_key = f"{res1}-{res2}"
            distances[pair_key] = round(dist, 3)
            ordered_pairs.append(pair_key)  # Store the pair order

    # Calculate angles between triplets of residues
    angles = {}
    if len(selected_residues) >= 3:
        for i in range(len(selected_residues) - 2):
            for j in range(i + 1, len(selected_residues) - 1):
                for k in range(j + 1, len(selected_residues)):
                    res1, res2, res3 = selected_residues[i], selected_residues[j], selected_residues[k]
                    v1 = coords[j] - coords[i]
                    v2 = coords[k] - coords[j]
                    cos_angle = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
                    angle = np.degrees(np.arccos(np.clip(cos_angle, -1.0, 1.0)))
                    angles[f"{res1}-{res2}-{res3}"] = round(angle, 3)

    return {
        'distances': distances,
        'angles': angles,
        'identities': identities,
        'ordered_pairs': ordered_pairs  # Include ordered pairs in output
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
        'distance_differences': [],
        'angle_differences': [],
        'max_distance_diff': 0.0,
        'max_angle_diff': 0.0,
        'percent_differences': {
            'distances': {},
            'angles': {}
        }
    }

    # Compare residue identities
    rel1_residues = list(rel1['identities'].values())
    rel2_residues = list(rel2['identities'].values())
    diffs['identity_match'] = (len(rel1_residues) == len(rel2_residues) and 
                              rel1_residues == rel2_residues)

    # Compare distances using ordered pairs
    ordered_pairs1 = rel1.get('ordered_pairs', sorted(rel1['distances'].keys()))
    ordered_pairs2 = rel2.get('ordered_pairs', sorted(rel2['distances'].keys()))

    # Only compare if we have the same number of pairs
    if len(ordered_pairs1) == len(ordered_pairs2):
        for pair1, pair2 in zip(ordered_pairs1, ordered_pairs2):
            dist1 = rel1['distances'][pair1]
            dist2 = rel2['distances'][pair2]

            # Store comparison using the first structure's pair naming
            diff = abs(dist1 - dist2)
            diffs['distances'][pair1] = round(diff, 3)
            diffs['distance_differences'].append(diff)

            avg_dist = (dist1 + dist2) / 2
            percent_diff = (diff / avg_dist) * 100 if avg_dist != 0 else 0
            diffs['percent_differences']['distances'][pair1] = round(percent_diff, 1)

            diffs['matches']['distances'][pair1] = diff <= 2.0  # 2.0 Å threshold

    # Compare angles
    if len(rel1['angles']) == len(rel2['angles']):
        angles1 = sorted(rel1['angles'].items())
        angles2 = sorted(rel2['angles'].items())

        for (triplet1, angle1), (_, angle2) in zip(angles1, angles2):
            diff = abs(angle1 - angle2)
            diffs['angles'][triplet1] = round(diff, 3)
            diffs['angle_differences'].append(diff)

            avg_angle = (angle1 + angle2) / 2
            percent_diff = (diff / avg_angle) * 100 if avg_angle != 0 else 0
            diffs['percent_differences']['angles'][triplet1] = round(percent_diff, 1)

            diffs['matches']['angles'][triplet1] = diff <= 5.0  # 5.0° threshold

    # Calculate max differences
    diffs['max_distance_diff'] = round(max(diffs['distance_differences'], default=0.0), 3)
    diffs['max_angle_diff'] = round(max(diffs['angle_differences'], default=0.0), 3)

    # Determine spatial match
    all_distances_match = all(diffs['matches']['distances'].values())
    all_angles_match = all(diffs['matches']['angles'].values())
    diffs['spatial_match'] = (all_distances_match and 
                             len(diffs['distance_differences']) > 0 and
                             (all_angles_match if diffs['angles'] else True))

    return diffs

def calculate_similarity_score(diffs: Dict) -> Dict:
    """Calculate a similarity score between two structures based on spatial relationships."""
    distance_score = 0.0
    angle_score = 0.0

    # Calculate distance-based similarity using exponential decay
    if diffs['distance_differences']:
        # Score = exp(-diff/threshold), where threshold is 2.0 Å
        distance_similarities = [np.exp(-diff/2.0) for diff in diffs['distance_differences']]
        distance_score = (sum(distance_similarities) / len(distance_similarities)) * 100

    # Calculate angle-based similarity using exponential decay
    if diffs['angle_differences']:
        # Score = exp(-diff/threshold), where threshold is 5.0°
        angle_similarities = [np.exp(-diff/5.0) for diff in diffs['angle_differences']]
        angle_score = (sum(angle_similarities) / len(angle_similarities)) * 100

    # Calculate overall similarity score with weighted average
    # Give slightly more weight to distances as they're more reliable indicators
    if diffs['distance_differences'] and diffs['angle_differences']:
        overall_score = (0.6 * distance_score + 0.4 * angle_score)
    elif diffs['distance_differences']:
        overall_score = distance_score
    elif diffs['angle_differences']:
        overall_score = angle_score
    else:
        overall_score = 0.0

    return {
        'overall_score': round(overall_score, 1),
        'distance_score': round(distance_score, 1),
        'angle_score': round(angle_score, 1)
    }