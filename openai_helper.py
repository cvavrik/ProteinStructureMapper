import json
import os
import logging
from typing import Dict, List, Tuple, Any, Optional
from openai import OpenAI
import base64
import io
from Bio.PDB import PDBParser, DSSP
from Bio.PDB.DSSP import dssp_dict_from_pdb_file
import numpy as np

# the newest OpenAI model is "gpt-4o" which was released May 13, 2024.
# do not change this unless explicitly requested by the user
MODEL = "gpt-4o"

# Configure logging
logger = logging.getLogger(__name__)

# Initialize OpenAI client
OPENAI_API_KEY = os.environ.get("OPENAI_API_KEY")
client = OpenAI(api_key=OPENAI_API_KEY)


def analyze_protein_structure(pdb_content: bytes, selected_residues: List[int] = None) -> Dict:
    """
    Analyze protein structure using OpenAI API, focusing on surface accessibility and epitope potential.
    
    Args:
        pdb_content: PDB file content as bytes
        selected_residues: Optional list of residues to focus on
    
    Returns:
        Dictionary containing analysis results
    """
    try:
        # Convert PDB content to string if needed
        if isinstance(pdb_content, bytes):
            pdb_str = pdb_content.decode('utf-8')
        else:
            pdb_str = pdb_content
            
        # Process PDB file to get structure information
        structure_info = extract_structure_info(pdb_str)
        
        # Create prompt for OpenAI
        prompt = create_protein_analysis_prompt(structure_info, selected_residues)
        
        # Call OpenAI API
        response = client.chat.completions.create(
            model=MODEL,
            messages=[
                {
                    "role": "system",
                    "content": "You are a protein structure analysis expert with specialized knowledge in discontinuous epitope prediction, similar to the IEDB ElliPro and DiscoTope tools. Analyze the given protein structure data to identify potential epitopes and provide detailed assessments."
                },
                {"role": "user", "content": prompt}
            ],
            response_format={"type": "json_object"},
            temperature=0.2,
            max_tokens=1500
        )
        
        # Parse and return the results
        result = json.loads(response.choices[0].message.content)
        return result
        
    except Exception as e:
        logger.error(f"Error in analyze_protein_structure: {str(e)}", exc_info=True)
        return {
            "error": str(e),
            "status": "failed"
        }


def extract_structure_info(pdb_content: str) -> Dict:
    """
    Extract important structural information from PDB content
    
    Args:
        pdb_content: PDB file content as string
    
    Returns:
        Dictionary with structure details including accessibility
    """
    try:
        # Save PDB content to a temporary file
        temp_pdb_file = "temp_protein.pdb"
        with open(temp_pdb_file, 'w') as f:
            f.write(pdb_content)
            
        # Parse PDB structure
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure("protein", temp_pdb_file)
        model = structure[0]  # Get first model
        
        # Get DSSP data for surface accessibility
        dssp = None
        try:
            dssp = DSSP(model, temp_pdb_file)
        except Exception as dssp_err:
            logger.warning(f"DSSP calculation failed: {str(dssp_err)}")
            
        # Extract structure information
        structure_info = {
            "chains": {},
            "residue_count": 0,
            "surface_residues": [],
            "buried_residues": [],
            "secondary_structure": {}
        }
        
        # Process each chain and residue
        for chain in model:
            chain_id = chain.get_id()
            structure_info["chains"][chain_id] = {
                "residues": []
            }
            
            for residue in chain:
                # Skip hetero atoms and water
                if residue.get_id()[0] != " ":
                    continue
                    
                res_id = residue.get_id()[1]
                res_name = residue.get_resname()
                
                # Calculate center of mass
                coords = np.array([atom.get_coord() for atom in residue])
                center = coords.mean(axis=0) if len(coords) > 0 else np.zeros(3)
                
                # Get accessibility from DSSP if available
                accessibility = "unknown"
                rel_asa = 0.0
                ss = "-"
                
                if dssp:
                    try:
                        dssp_key = (chain_id, residue.get_id())
                        if dssp_key in dssp:
                            # DSSP data format: (dssp index, aa, ss, rel_asa, ...)
                            rel_asa = dssp[dssp_key][3]
                            ss = dssp[dssp_key][2]
                            
                            # Classify as surface or buried (relative ASA > 25% is typically surface)
                            if rel_asa > 0.25:
                                accessibility = "surface"
                                structure_info["surface_residues"].append(res_id)
                            else:
                                accessibility = "buried"
                                structure_info["buried_residues"].append(res_id)
                    except Exception as e:
                        logger.debug(f"Could not get DSSP data for residue {res_id}: {str(e)}")
                
                # Store residue info
                structure_info["chains"][chain_id]["residues"].append({
                    "id": res_id,
                    "name": res_name,
                    "accessibility": accessibility,
                    "rel_asa": rel_asa,
                    "secondary_structure": ss,
                    "position": center.tolist()
                })
                
                # Update secondary structure counts
                if ss not in structure_info["secondary_structure"]:
                    structure_info["secondary_structure"][ss] = 0
                structure_info["secondary_structure"][ss] += 1
                
                structure_info["residue_count"] += 1
        
        # Clean up temporary file
        if os.path.exists(temp_pdb_file):
            os.remove(temp_pdb_file)
            
        return structure_info
        
    except Exception as e:
        logger.error(f"Error extracting structure info: {str(e)}", exc_info=True)
        if os.path.exists("temp_protein.pdb"):
            os.remove("temp_protein.pdb")
        return {"error": str(e)}


def create_protein_analysis_prompt(structure_info: Dict, selected_residues: List[int] = None) -> str:
    """
    Create a detailed prompt for OpenAI to analyze protein structure.
    
    Args:
        structure_info: Dictionary with structure details
        selected_residues: Optional list of residues to focus analysis on
    
    Returns:
        Formatted prompt string
    """
    prompt = "Analyze this protein structure for potential discontinuous epitopes:\n\n"
    
    # Add summary information
    prompt += f"Total residues: {structure_info['residue_count']}\n"
    prompt += f"Total chains: {len(structure_info['chains'])}\n"
    prompt += f"Surface residues: {len(structure_info['surface_residues'])}\n"
    prompt += f"Buried residues: {len(structure_info['buried_residues'])}\n\n"
    
    # Add secondary structure information
    prompt += "Secondary structure composition:\n"
    for ss_type, count in structure_info["secondary_structure"].items():
        percentage = (count / structure_info["residue_count"]) * 100
        prompt += f"- {ss_type}: {count} residues ({percentage:.1f}%)\n"
    prompt += "\n"
    
    # Add information about selected residues if provided
    if selected_residues and len(selected_residues) > 0:
        prompt += f"Focus on these specific residues: {', '.join(map(str, selected_residues))}\n\n"
        
        # Add details about selected residues
        prompt += "Selected residue details:\n"
        for chain_id, chain_data in structure_info["chains"].items():
            for residue in chain_data["residues"]:
                if residue["id"] in selected_residues:
                    prompt += f"- Chain {chain_id}, Residue {residue['id']} ({residue['name']}): "
                    prompt += f"Accessibility: {residue['accessibility']}, "
                    prompt += f"Secondary structure: {residue['secondary_structure']}\n"
        prompt += "\n"
    
    # Request specific analysis with JSON format
    prompt += """
Please analyze this protein structure and provide the following information in JSON format:

1. Identify potential discontinuous epitopes (clusters of surface residues that could form antibody binding sites)
2. For each epitope:
   - List the residues involved (by residue number)
   - Estimate immunogenicity score (0-1 scale)
   - Provide confidence level (0-1 scale)
   - List factors contributing to this prediction

3. If specific residues were provided, analyze their potential as part of discontinuous epitopes

Return your analysis in this JSON format:
{
  "discontinuous_epitopes": [
    {
      "id": 1,
      "residues": [list of residue numbers],
      "immunogenicity_score": float (0-1),
      "confidence": float (0-1),
      "contributing_factors": [list of factors]
    }
  ],
  "selected_residue_analysis": {
    "residue_number": {
      "epitope_potential": float (0-1),
      "surface_exposure": float (0-1),
      "notes": string
    }
  },
  "overall_assessment": string,
  "recommendations": [list of strings]
}
"""
    
    return prompt


def visualize_epitopes(pdb_content: bytes, epitopes: List[Dict]) -> str:
    """
    Generate enhanced 3D visualization with epitopes highlighted.
    
    Args:
        pdb_content: PDB file content as bytes
        epitopes: List of epitope dictionaries with residue lists and scores
        
    Returns:
        HTML string for visualization
    """
    import py3Dmol
    
    try:
        # Convert bytes to string if needed
        if isinstance(pdb_content, bytes):
            pdb_str = pdb_content.decode('utf-8')
        else:
            pdb_str = pdb_content
            
        # Create viewer with better default settings
        viewer = py3Dmol.view(width=600, height=400)
        
        # Add model with explicit format
        viewer.addModel(pdb_str, "pdb")
        
        # Set default representation
        viewer.setStyle({'cartoon': {'color': 'lightgray', 'opacity': 0.7}})
        
        # Color scheme based on epitope scores (red = high immunogenicity, blue = low)
        colors = ['#0000FF', '#3333FF', '#6666FF', '#9999FF', '#CCCCFF', 
                 '#FFCCCC', '#FF9999', '#FF6666', '#FF3333', '#FF0000']
                 
        # Track all epitope residues for overall visualization
        all_epitope_residues = set()
        
        # Highlight each epitope with color based on immunogenicity
        for i, epitope in enumerate(epitopes):
            residues = epitope.get('residues', [])
            score = epitope.get('immunogenicity_score', 0.5)
            
            # Add residues to tracking set
            all_epitope_residues.update(residues)
            
            # Map score to color (0 = blue, 1 = red)
            color_idx = min(9, max(0, int(score * 10)))
            color = colors[color_idx]
            
            # Highlight epitope residues
            viewer.addStyle(
                {'resi': residues},
                {
                    'stick': {'color': color, 'radius': 0.2},
                    'cartoon': {'color': color, 'opacity': 1.0},
                    'sphere': {'color': color, 'opacity': 0.8, 'radius': 0.5}
                }
            )
            
            # Add label for epitope
            if len(residues) > 0:
                center_res = residues[len(residues)//2]
                viewer.addLabel(
                    f"Epitope {i+1}",
                    {'resi': center_res, 'fontColor': color, 'backgroundColor': 'white', 'backgroundOpacity': 0.7}
                )
        
        # Add interactions between epitope residues
        if len(all_epitope_residues) > 1:
            for i, res1 in enumerate(list(all_epitope_residues)[:-1]):
                for res2 in list(all_epitope_residues)[i+1:]:
                    viewer.addCylinder({
                        'start': {'resi': str(res1)},
                        'end': {'resi': str(res2)},
                        'radius': 0.05,
                        'color': '#AAAAAA',
                        'opacity': 0.5
                    })
        
        # Zoom to epitope residues
        if all_epitope_residues:
            viewer.zoomTo({'resi': [str(r) for r in all_epitope_residues]})
        else:
            viewer.zoomTo()
            
        # Return the HTML content
        return viewer._make_html()
        
    except Exception as e:
        logger.error(f"Error in visualize_epitopes: {str(e)}", exc_info=True)
        return f"<div>Error creating visualization: {str(e)}</div>"
