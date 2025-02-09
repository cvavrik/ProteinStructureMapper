from Bio import PDB
import pandas as pd
import numpy as np
from typing import Tuple, List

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
