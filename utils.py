from Bio import PDB
import pandas as pd
import numpy as np
from typing import Tuple, List, Dict
from itertools import combinations

def validate_pdb_file(file_content: bytes) -> bool:
    """
    Validate if the uploaded file is a valid PDB file
    """
    try:
        # Try to decode as text
        content = file_content.decode('utf-8')
        # Check for common PDB file markers
        has_atom_record = any(line.startswith('ATOM  ') for line in content.split('\n'))
        has_header = any(line.startswith('HEADER') for line in content.split('\n'))
        return has_atom_record or has_header
    except:
        return False

def extract_coordinates(file_content: bytes) -> Tuple[pd.DataFrame, str]:
    """
    Extract residue coordinates from PDB file content
    Returns a tuple of (DataFrame, message)
    """
    try:
        # Create a temporary parser
        parser = PDB.PDBParser(QUIET=True)

        # Write content to a temporary file-like object
        from io import StringIO
        pdb_text = StringIO(file_content.decode('utf-8'))

        # Parse structure
        structure = parser.get_structure('protein', pdb_text)

        # Initialize lists to store data
        data = []

        # Iterate through the structure
        for model in structure:
            for chain in model:
                for residue in chain:
                    # Calculate center of mass for the residue
                    coords = np.array([atom.get_coord() for atom in residue])
                    center_of_mass = coords.mean(axis=0)

                    # Get residue information
                    data.append({
                        'Model': model.id,
                        'Chain': chain.id,
                        'Residue': residue.resname,
                        'Residue_Number': residue.id[1],
                        'X': round(center_of_mass[0], 3),
                        'Y': round(center_of_mass[1], 3),
                        'Z': round(center_of_mass[2], 3)
                    })

        # Create DataFrame
        df = pd.DataFrame(data)
        return df, "Successfully extracted coordinates"

    except Exception as e:
        return pd.DataFrame(), f"Error processing PDB file: {str(e)}"

def parse_residue_input(input_str: str, available_residues: List[int]) -> List[int]:
    """
    Parse comma-separated residue input and validate against available residues
    """
    try:
        # Split input and convert to integers
        residues = [int(x.strip()) for x in input_str.split(',') if x.strip()]
        # Validate against available residues
        valid_residues = [r for r in residues if r in available_residues]
        return valid_residues
    except:
        return []

def calculate_spatial_relationships(df: pd.DataFrame, selected_residues: List[int]) -> Dict:
    """
    Calculate spatial relationships between selected residues
    Returns distances and angles between residues, including residue identities
    """
    if len(selected_residues) < 2:
        return {'distances': {}, 'angles': {}, 'identities': {}}

    # Get coordinates and identities of selected residues
    coords = []
    identities = {}
    for res_num in selected_residues:
        res_data = df[df['Residue_Number'] == res_num].iloc[0]
        coords.append(np.array([res_data['X'], res_data['Y'], res_data['Z']]))
        identities[res_num] = res_data['Residue']

    # Calculate distances between all pairs
    distances = {}
    for i, j in combinations(range(len(selected_residues)), 2):
        res1, res2 = selected_residues[i], selected_residues[j]
        dist = np.linalg.norm(coords[i] - coords[j])
        distances[f"{res1}-{res2}"] = round(dist, 3)

    # Calculate angles between all triplets
    angles = {}
    if len(selected_residues) >= 3:
        for i, j, k in combinations(range(len(selected_residues)), 3):
            res1, res2, res3 = selected_residues[i], selected_residues[j], selected_residues[k]
            # Calculate vectors
            v1 = coords[i] - coords[j]
            v2 = coords[k] - coords[j]
            # Calculate angle
            cos_angle = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
            angle = np.degrees(np.arccos(np.clip(cos_angle, -1.0, 1.0)))
            angles[f"{res1}-{res2}-{res3}"] = round(angle, 3)

    return {
        'distances': distances,
        'angles': angles,
        'identities': identities
    }

def compare_spatial_relationships(rel1: Dict, rel2: Dict, distance_threshold: float = 0.3, angle_threshold: float = 1.0) -> Dict:
    """
    Compare spatial relationships between two structures
    Returns differences and binary similarity assessment with strict thresholds:
    - Distance threshold: 0.3 Å
    - Angle threshold: 1.0 degrees
    """
    diffs = {
        'distances': {},
        'angles': {},
        'matches': {
            'distances': {},
            'angles': {}
        },
        'overall_match': True
    }

    # First check if residue types match
    if set(rel1['identities'].values()) != set(rel2['identities'].values()):
        diffs['overall_match'] = False
        diffs['identity_mismatch'] = True
    else:
        diffs['identity_mismatch'] = False

    # Compare distances
    for key in rel1['distances']:
        if key in rel2['distances']:
            diff = abs(rel1['distances'][key] - rel2['distances'][key])
            diffs['distances'][key] = round(diff, 3)
            # Check if within threshold
            is_match = diff <= distance_threshold
            diffs['matches']['distances'][key] = is_match
            if not is_match:
                diffs['overall_match'] = False

    # Compare angles
    for key in rel1['angles']:
        if key in rel2['angles']:
            diff = abs(rel1['angles'][key] - rel2['angles'][key])
            diffs['angles'][key] = round(diff, 3)
            # Check if within threshold
            is_match = diff <= angle_threshold
            diffs['matches']['angles'][key] = is_match
            if not is_match:
                diffs['overall_match'] = False

    return diffs