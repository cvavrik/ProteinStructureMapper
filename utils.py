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

    # Add PDB content
    view.addModel(pdb_content.decode('utf-8'), "pdb")

    # Style the whole protein as cartoon
    view.setStyle({'cartoon': {'color': 'gray', 'opacity': 0.5}})

    # Highlight selected residues
    for res_num in selected_residues:
        view.addStyle({
            'resi': str(res_num)
        }, {
            'stick': {'color': color},
            'cartoon': {'color': color},
            'label': {'text': str(res_num), 'fontSize': 14, 'color': color}
        })

    # Add distance measurements between residues
    if len(selected_residues) >= 2:
        for i, j in combinations(selected_residues, 2):
            view.addLine({
                'start': {'resi': str(i)},
                'end': {'resi': str(j)},
                'color': color,
                'dashed': True
            })

    # Set camera
    view.zoomTo()

    # Get the HTML representation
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
    for res_num in selected_residues:
        res_data = df[df['Residue_Number'] == res_num].iloc[0]
        coords.append(np.array([res_data['X'], res_data['Y'], res_data['Z']]))
        identities[res_num] = res_data['Residue']

    distances = {}
    for i, j in combinations(range(len(selected_residues)), 2):
        res1, res2 = selected_residues[i], selected_residues[j]
        dist = np.linalg.norm(coords[i] - coords[j])
        distances[f"{res1}-{res2}"] = round(dist, 3)

    angles = {}
    if len(selected_residues) >= 3:
        for i, j, k in combinations(range(len(selected_residues)), 3):
            res1, res2, res3 = selected_residues[i], selected_residues[j], selected_residues[k]
            v1 = coords[i] - coords[j]
            v2 = coords[k] - coords[j]
            cos_angle = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
            angle = np.degrees(np.arccos(np.clip(cos_angle, -1.0, 1.0)))
            angles[f"{res1}-{res2}-{res3}"] = round(angle, 3)

    return {
        'distances': distances,
        'angles': angles,
        'identities': identities
    }

def compare_spatial_relationships(rel1: Dict, rel2: Dict, distance_threshold: float = 0.5, angle_threshold: float = 1.0) -> Dict:
    """
    Compare spatial relationships between two structures with separate checks for:
    1. Residue identity matching
    2. Spatial arrangement matching (3D shape formed by the residues)
    """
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

    # Check 1: Residue Identity Match
    rel1_residues = list(rel1['identities'].values())
    rel2_residues = list(rel2['identities'].values())
    diffs['identity_match'] = (len(rel1_residues) == len(rel2_residues) and 
                              rel1_residues == rel2_residues)

    # Check 2: Spatial Relationship Match
    # Compare all distances
    all_distances_match = True
    max_distance_diff = 0.0

    # Get all possible distance pairs from both structures
    distance_pairs = set(rel1['distances'].keys()) | set(rel2['distances'].keys())

    for key in distance_pairs:
        dist1 = rel1['distances'].get(key, None)
        dist2 = rel2['distances'].get(key, None)

        if dist1 is not None and dist2 is not None:
            diff = abs(dist1 - dist2)
            diffs['distances'][key] = round(diff, 3)
            diffs['distance_differences'].append(diff)

            # Calculate percentage difference
            avg_dist = (dist1 + dist2) / 2
            percent_diff = (diff / avg_dist) * 100 if avg_dist != 0 else 0
            diffs['percent_differences']['distances'][key] = round(percent_diff, 2)

            max_distance_diff = max(max_distance_diff, diff)
            is_match = diff <= distance_threshold
            diffs['matches']['distances'][key] = is_match
            if not is_match:
                all_distances_match = False

    diffs['max_distance_diff'] = round(max_distance_diff, 3)

    # Compare all angles if we have enough residues
    all_angles_match = True
    max_angle_diff = 0.0

    # Get all possible angle triplets from both structures
    angle_triplets = set(rel1['angles'].keys()) | set(rel2['angles'].keys())

    for key in angle_triplets:
        angle1 = rel1['angles'].get(key, None)
        angle2 = rel2['angles'].get(key, None)

        if angle1 is not None and angle2 is not None:
            diff = abs(angle1 - angle2)
            diffs['angles'][key] = round(diff, 3)
            diffs['angle_differences'].append(diff)

            # Calculate percentage difference
            avg_angle = (angle1 + angle2) / 2
            percent_diff = (diff / avg_angle) * 100 if avg_angle != 0 else 0
            diffs['percent_differences']['angles'][key] = round(percent_diff, 2)

            max_angle_diff = max(max_angle_diff, diff)
            is_match = diff <= angle_threshold
            diffs['matches']['angles'][key] = is_match
            if not is_match:
                all_angles_match = False

    diffs['max_angle_diff'] = round(max_angle_diff, 3)

    # Spatial match requires:
    # 1. All distance differences to be within threshold
    # 2. All angle differences (if any) to be within threshold
    # 3. At least one valid comparison
    diffs['spatial_match'] = (
        all_distances_match and 
        len(diffs['distance_differences']) > 0 and
        (all_angles_match if angle_triplets else True)
    )

    return diffs

def calculate_similarity_score(diffs: Dict) -> Dict:
    """Calculate a similarity score between two structures based on spatial relationships."""

    # Initialize scores
    distance_score = 0.0
    angle_score = 0.0

    # Calculate distance-based similarity
    if diffs['distance_differences']:
        # Normalize differences using a 2.0Å threshold (increased from 0.5Å)
        normalized_diffs = [min(1.0, diff / 2.0) for diff in diffs['distance_differences']]
        # Convert to similarity (1 - normalized_diff)
        distance_similarities = [1 - diff for diff in normalized_diffs]
        distance_score = (sum(distance_similarities) / len(distance_similarities)) * 100

    # Calculate angle-based similarity
    if diffs['angle_differences']:
        # Normalize differences using a 5.0° threshold (increased from 1.0°)
        normalized_diffs = [min(1.0, diff / 5.0) for diff in diffs['angle_differences']]
        # Convert to similarity (1 - normalized_diff)
        angle_similarities = [1 - diff for diff in normalized_diffs]
        angle_score = (sum(angle_similarities) / len(angle_similarities)) * 100

    # Calculate overall similarity score
    if diffs['distance_differences'] and diffs['angle_differences']:
        # Equal weight to distances and angles
        overall_score = (distance_score + angle_score) / 2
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