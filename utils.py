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

def calculate_spatial_relationships(df: pd.DataFrame, selected_residues: List[int]) -> Dict:
    """
    Calculate spatial relationships between selected residues
    Returns distances and angles between residues
    """
    if len(selected_residues) < 2:
        return {'distances': {}, 'angles': {}}

    # Get coordinates of selected residues
    coords = []
    for res_num in selected_residues:
        res_data = df[df['Residue_Number'] == res_num].iloc[0]
        coords.append(np.array([res_data['X'], res_data['Y'], res_data['Z']]))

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
        'angles': angles
    }

def compare_spatial_relationships(rel1: Dict, rel2: Dict) -> Dict:
    """
    Compare spatial relationships between two structures
    Returns differences in distances and angles
    """
    diffs = {
        'distances': {},
        'angles': {}
    }

    # Compare distances
    for key in rel1['distances']:
        if key in rel2['distances']:
            diff = abs(rel1['distances'][key] - rel2['distances'][key])
            diffs['distances'][key] = round(diff, 3)

    # Compare angles
    for key in rel1['angles']:
        if key in rel2['angles']:
            diff = abs(rel1['angles'][key] - rel2['angles'][key])
            diffs['angles'][key] = round(diff, 3)

    return diffs