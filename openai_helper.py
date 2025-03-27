import json
import os
import logging
import random
from typing import Dict, List, Tuple, Any, Optional
import base64
import io
import math
from Bio.PDB import PDBParser, DSSP, NeighborSearch, Selection
from Bio.PDB.DSSP import dssp_dict_from_pdb_file
import numpy as np
from scipy.spatial import distance
import pandas as pd

# Configure logging
logger = logging.getLogger(__name__)


def analyze_protein_structure(pdb_content: bytes, selected_residues: List[int] = None) -> Dict:
    """
    Analyze protein structure for discontinuous epitopes using local computation.
    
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
        
        if "error" in structure_info:
            return {
                "error": structure_info["error"],
                "status": "failed"
            }
        
        # Identify potential epitopes using rule-based approach
        epitopes = identify_potential_epitopes(structure_info, selected_residues)
        
        # Generate analysis results
        return format_epitope_results(epitopes, structure_info, selected_residues)
        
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


def identify_potential_epitopes(structure_info: Dict, selected_residues: List[int] = None) -> List[Dict]:
    """
    Identify potential discontinuous epitopes using a rule-based approach.
    
    Args:
        structure_info: Dictionary with structure details
        selected_residues: Optional list of residues to focus on
    
    Returns:
        List of epitope dictionaries
    """
    surface_residues = structure_info.get("surface_residues", [])
    if not surface_residues:
        logger.warning("No surface residues found to analyze")
        return []
    
    # If selected residues provided, focus only on those that are on the surface
    if selected_residues:
        focused_residues = [r for r in selected_residues if r in surface_residues]
        if not focused_residues:
            # If none of the selected residues are on the surface, still try to use them
            focused_residues = selected_residues
    else:
        focused_residues = surface_residues
    
    # Create a spatial network of residues
    residue_network = create_residue_network(structure_info, focused_residues)
    
    # Identify clusters of surface residues
    epitope_clusters = identify_residue_clusters(residue_network, structure_info)
    
    # Score each potential epitope
    scored_epitopes = score_epitopes(epitope_clusters, structure_info)
    
    return scored_epitopes


def create_residue_network(structure_info: Dict, residues: List[int]) -> Dict:
    """
    Create a network of spatially proximal residues.
    
    Args:
        structure_info: Dictionary with structure details
        residues: List of residue numbers to consider
    
    Returns:
        Dictionary with residue network information
    """
    network = {
        "nodes": {},
        "edges": []
    }
    
    # Extract residue positions
    positions = {}
    for chain_id, chain_data in structure_info["chains"].items():
        for res in chain_data["residues"]:
            if res["id"] in residues:
                positions[res["id"]] = {
                    "position": res["position"],
                    "chain": chain_id,
                    "name": res["name"],
                    "rel_asa": res["rel_asa"],
                    "secondary_structure": res["secondary_structure"]
                }
    
    # Define the cutoff distance for considering residues as neighbors (in Angstroms)
    distance_cutoff = 10.0
    
    # Add nodes
    for res_id, res_data in positions.items():
        # Calculate residue properties for scoring
        properties = {
            "id": res_id,
            "name": res_data["name"],
            "chain": res_data["chain"],
            "surface_exposure": res_data["rel_asa"],
            "secondary_structure": res_data["secondary_structure"],
            "neighbors": [],
            "centrality": 0.0
        }
        network["nodes"][res_id] = properties
    
    # Add edges between proximal residues
    for res1_id, res1_data in positions.items():
        for res2_id, res2_data in positions.items():
            if res1_id >= res2_id:  # Avoid duplicate edges and self-loops
                continue
                
            # Calculate Euclidean distance
            pos1 = np.array(res1_data["position"])
            pos2 = np.array(res2_data["position"])
            dist = np.linalg.norm(pos1 - pos2)
            
            if dist <= distance_cutoff:
                edge = {
                    "res1": res1_id,
                    "res2": res2_id,
                    "distance": dist
                }
                network["edges"].append(edge)
                
                # Update neighbor lists
                network["nodes"][res1_id]["neighbors"].append(res2_id)
                network["nodes"][res2_id]["neighbors"].append(res1_id)
    
    # Calculate a simple centrality measure (degree centrality)
    for res_id, res_data in network["nodes"].items():
        res_data["centrality"] = len(res_data["neighbors"]) / max(1, len(network["nodes"]) - 1)
    
    return network


def identify_residue_clusters(residue_network: Dict, structure_info: Dict) -> List[Dict]:
    """
    Identify clusters of residues that could form epitopes.
    
    Args:
        residue_network: Dictionary with residue network information
        structure_info: Dictionary with structure details
    
    Returns:
        List of cluster dictionaries
    """
    # Start with highly connected residues as cluster seeds
    nodes = residue_network["nodes"]
    
    # Sort nodes by centrality
    sorted_nodes = sorted(nodes.items(), key=lambda x: x[1]["centrality"], reverse=True)
    
    clusters = []
    assigned_residues = set()
    
    # Use top connected residues as cluster seeds
    for res_id, res_data in sorted_nodes:
        if res_id in assigned_residues:
            continue
            
        # Start a new cluster
        cluster = {
            "seed": res_id,
            "residues": [res_id],
            "properties": {
                "surface_residue_count": 1 if res_id in structure_info["surface_residues"] else 0,
                "avg_surface_exposure": res_data["surface_exposure"],
                "secondary_structures": [res_data["secondary_structure"]],
                "centrality": res_data["centrality"]
            }
        }
        assigned_residues.add(res_id)
        
        # Grow cluster by adding connected residues
        current_neighbors = set(res_data["neighbors"])
        while current_neighbors:
            next_neighbors = set()
            for neighbor_id in current_neighbors:
                if neighbor_id in assigned_residues:
                    continue
                    
                neighbor_data = nodes[neighbor_id]
                
                # Add to cluster
                cluster["residues"].append(neighbor_id)
                assigned_residues.add(neighbor_id)
                
                # Update cluster properties
                cluster["properties"]["surface_residue_count"] += (
                    1 if neighbor_id in structure_info["surface_residues"] else 0
                )
                cluster["properties"]["avg_surface_exposure"] = (
                    (cluster["properties"]["avg_surface_exposure"] * (len(cluster["residues"]) - 1) +
                     neighbor_data["surface_exposure"]) / len(cluster["residues"])
                )
                cluster["properties"]["secondary_structures"].append(neighbor_data["secondary_structure"])
                
                # Add neighbors of this residue for next iteration
                next_neighbors.update(neighbor_data["neighbors"])
            
            # Update current_neighbors for next iteration, but only consider unassigned residues
            current_neighbors = next_neighbors - assigned_residues
            
            # Limit cluster size
            if len(cluster["residues"]) >= 25:  # Maximum reasonable size for epitope
                break
        
        # If cluster has more than 3 residues, consider it as a potential epitope
        if len(cluster["residues"]) >= 3:
            clusters.append(cluster)
    
    return clusters


def score_epitopes(clusters: List[Dict], structure_info: Dict) -> List[Dict]:
    """
    Score potential epitopes based on various factors.
    
    Args:
        clusters: List of residue clusters
        structure_info: Dictionary with structure details
    
    Returns:
        List of scored epitope dictionaries
    """
    scored_epitopes = []
    
    # Residue propensity scores (based on frequency in known epitopes)
    # Values from DiscoTope and ElliPro literature
    residue_propensities = {
        "ARG": 0.7, "LYS": 0.7, "ASP": 0.7, "GLU": 0.7,  # Charged residues (high)
        "TYR": 0.8, "TRP": 0.8, "PHE": 0.7,  # Aromatics (very high)
        "ASN": 0.6, "GLN": 0.6, "SER": 0.5, "THR": 0.5,  # Polar (medium)
        "HIS": 0.6,  # Special case (high)
        "ALA": 0.3, "VAL": 0.3, "LEU": 0.3, "ILE": 0.3, "MET": 0.3,  # Hydrophobic (low)
        "PRO": 0.4, "GLY": 0.4, "CYS": 0.3  # Special cases
    }
    
    for i, cluster in enumerate(clusters):
        residues = cluster["residues"]
        properties = cluster["properties"]
        
        # Calculate scores based on various factors
        factors = []
        
        # Factor 1: Surface exposure
        surface_score = properties["avg_surface_exposure"]
        if surface_score > 0.5:
            factors.append("High average surface exposure")
        elif surface_score > 0.25:
            factors.append("Moderate surface exposure")
        
        # Factor 2: Secondary structure
        ss_types = properties["secondary_structures"]
        has_beta = any(ss == "E" for ss in ss_types)
        has_turn = any(ss == "T" or ss == "S" for ss in ss_types)
        
        if has_beta and has_turn:
            factors.append("Contains beta-strand and turn elements")
            ss_score = 0.7
        elif has_beta:
            factors.append("Contains beta-strand elements")
            ss_score = 0.6
        elif has_turn:
            factors.append("Contains turn elements")
            ss_score = 0.5
        else:
            ss_score = 0.3
            
        # Factor 3: Residue composition
        residue_types = []
        for res_id in residues:
            for chain_id, chain_data in structure_info["chains"].items():
                for res in chain_data["residues"]:
                    if res["id"] == res_id:
                        residue_types.append(res["name"])
        
        propensity_score = 0.0
        for res_type in residue_types:
            propensity_score += residue_propensities.get(res_type, 0.4)
        propensity_score /= max(1, len(residue_types))
        
        if propensity_score > 0.6:
            factors.append("High proportion of epitope-favored residues")
        elif propensity_score > 0.4:
            factors.append("Moderate proportion of epitope-favored residues")
        
        # Factor 4: Cluster size
        size_score = min(1.0, len(residues) / 15.0)  # Scale size, with 15+ residues being optimal
        if len(residues) >= 10:
            factors.append(f"Large patch size ({len(residues)} residues)")
        elif len(residues) >= 5:
            factors.append(f"Medium patch size ({len(residues)} residues)")
        
        # Factor 5: Spatial compactness
        centrality = properties["centrality"]
        if centrality > 0.5:
            factors.append("Highly connected residue network")
            compactness_score = 0.8
        elif centrality > 0.3:
            factors.append("Moderately connected residue network")
            compactness_score = 0.6
        else:
            compactness_score = 0.4
        
        # Combine scores for overall immunogenicity score
        immunogenicity_score = (
            0.3 * surface_score +
            0.2 * ss_score +
            0.25 * propensity_score +
            0.15 * size_score +
            0.1 * compactness_score
        )
        
        # Calculate confidence based on score variability and properties
        confidence = 0.5 + (0.5 * min(surface_score, propensity_score)) * (len(residues) / 20.0)
        confidence = min(0.9, max(0.3, confidence))  # Limit confidence range
        
        # Create the epitope dictionary
        epitope = {
            "id": i + 1,
            "residues": sorted(residues),
            "immunogenicity_score": round(immunogenicity_score, 2),
            "confidence": round(confidence, 2),
            "contributing_factors": factors
        }
        
        scored_epitopes.append(epitope)
    
    # Sort by immunogenicity score
    scored_epitopes.sort(key=lambda x: x["immunogenicity_score"], reverse=True)
    
    return scored_epitopes


def format_epitope_results(epitopes: List[Dict], structure_info: Dict, selected_residues: List[int] = None) -> Dict:
    """
    Format the epitope prediction results into the expected output format.
    
    Args:
        epitopes: List of epitope dictionaries
        structure_info: Dictionary with structure details
        selected_residues: Optional list of residues that were specifically selected for analysis
    
    Returns:
        Dictionary with formatted results
    """
    result = {
        "discontinuous_epitopes": epitopes,
        "overall_assessment": generate_overall_assessment(epitopes, structure_info),
        "recommendations": generate_recommendations(epitopes, structure_info)
    }
    
    # If specific residues were provided, analyze their epitope potential
    if selected_residues:
        selected_residue_analysis = {}
        
        for res_id in selected_residues:
            # Find all epitopes containing this residue
            containing_epitopes = [ep for ep in epitopes if res_id in ep["residues"]]
            
            # Get residue info
            res_info = None
            for chain_id, chain_data in structure_info["chains"].items():
                for res in chain_data["residues"]:
                    if res["id"] == res_id:
                        res_info = res
                        break
                if res_info:
                    break
            
            if res_info:
                # Calculate epitope potential based on surface exposure and presence in predicted epitopes
                surface_exposure = res_info["rel_asa"]
                
                if containing_epitopes:
                    # Average the immunogenicity scores of containing epitopes
                    epitope_potential = sum(ep["immunogenicity_score"] for ep in containing_epitopes) / len(containing_epitopes)
                    notes = f"Present in {len(containing_epitopes)} predicted epitope(s)"
                else:
                    # Base potential only on surface exposure if not in any epitope
                    epitope_potential = surface_exposure * 0.4  # Lower base potential
                    notes = "Not present in any predicted epitope"
                
                # Add surface exposure information
                if surface_exposure > 0.5:
                    notes += ", highly exposed"
                elif surface_exposure > 0.25:
                    notes += ", moderately exposed"
                else:
                    notes += ", minimally exposed"
                
                selected_residue_analysis[str(res_id)] = {
                    "epitope_potential": round(epitope_potential, 2),
                    "surface_exposure": round(surface_exposure, 2),
                    "notes": notes
                }
        
        result["selected_residue_analysis"] = selected_residue_analysis
    
    return result


def generate_overall_assessment(epitopes: List[Dict], structure_info: Dict) -> str:
    """
    Generate an overall assessment of the protein's epitope potential.
    
    Args:
        epitopes: List of epitope dictionaries
        structure_info: Dictionary with structure details
    
    Returns:
        Assessment string
    """
    if not epitopes:
        return "No potential discontinuous epitopes were identified in this structure."
    
    # Calculate overall metrics
    total_surface_residues = len(structure_info["surface_residues"])
    total_residues = structure_info["residue_count"]
    surface_percentage = (total_surface_residues / total_residues) * 100 if total_residues > 0 else 0
    
    # Count epitopes by score ranges
    high_scoring = sum(1 for ep in epitopes if ep["immunogenicity_score"] >= 0.7)
    medium_scoring = sum(1 for ep in epitopes if 0.4 <= ep["immunogenicity_score"] < 0.7)
    low_scoring = sum(1 for ep in epitopes if ep["immunogenicity_score"] < 0.4)
    
    assessment = f"Analysis identified {len(epitopes)} potential discontinuous epitopes. "
    
    if high_scoring > 0:
        assessment += f"There are {high_scoring} high-scoring epitope regions that show strong immunogenic potential. "
    
    if medium_scoring > 0:
        assessment += f"Additionally, {medium_scoring} regions show moderate immunogenic potential. "
    
    assessment += f"The protein has {surface_percentage:.1f}% of its residues exposed on the surface, "
    
    if surface_percentage > 60:
        assessment += "which is highly favorable for antibody accessibility."
    elif surface_percentage > 40:
        assessment += "providing a moderate level of antibody accessibility."
    else:
        assessment += "which may limit antibody accessibility in some regions."
    
    return assessment


def generate_recommendations(epitopes: List[Dict], structure_info: Dict) -> List[str]:
    """
    Generate recommendations based on epitope predictions.
    
    Args:
        epitopes: List of epitope dictionaries
        structure_info: Dictionary with structure details
    
    Returns:
        List of recommendation strings
    """
    recommendations = []
    
    if not epitopes:
        recommendations.append("Consider analyzing the protein in different conformations or complexes to identify potential epitopes.")
        return recommendations
    
    # Add recommendations based on epitope count and quality
    if len(epitopes) >= 3:
        recommendations.append(f"Prioritize the top {min(3, len(epitopes))} predicted epitopes for further experimental validation.")
    else:
        recommendations.append("Validate the predicted epitopes through experimental methods such as epitope mapping or structural analysis.")
    
    # Add specific recommendations based on top epitope properties
    if epitopes:
        top_epitope = epitopes[0]
        
        if top_epitope["immunogenicity_score"] >= 0.7:
            recommendations.append(f"Focus on Epitope {top_epitope['id']} as it shows the highest immunogenic potential with a score of {top_epitope['immunogenicity_score']}.")
        
        if len(top_epitope["residues"]) >= 10:
            recommendations.append(f"The large size of Epitope {top_epitope['id']} ({len(top_epitope['residues'])} residues) may allow for the design of multiple antibodies targeting different sub-regions.")
    
    # General recommendations
    recommendations.append("Consider examining the protein in complex with its binding partners to identify additional potential epitopes at interface regions.")
    
    if any("beta-strand" in factor for epitope in epitopes for factor in epitope["contributing_factors"]):
        recommendations.append("Beta-strand regions in the predicted epitopes may provide stable interaction surfaces for antibody binding.")
    
    return recommendations


def visualize_epitopes(pdb_content: bytes, epitopes: List[Dict]) -> str:
    """
    Generate enhanced 3D visualization with epitopes highlighted.
    
    Args:
        pdb_content: PDB file content as bytes
        epitopes: List of epitope dictionaries with residue lists and scores
        
    Returns:
        HTML string for visualization
    """
    # Ensure pdb_content is bytes
    if not isinstance(pdb_content, bytes):
        # Handle different types appropriately
        if isinstance(pdb_content, str):
            pdb_content_bytes = pdb_content.encode('utf-8')
        else:
            # For other types, just pass it through
            pdb_content_bytes = pdb_content
    else:
        pdb_content_bytes = pdb_content
    import py3Dmol
    
    try:
        # Convert bytes to string if needed
        if isinstance(pdb_content_bytes, bytes):
            pdb_str = pdb_content_bytes.decode('utf-8')
        else:
            pdb_str = pdb_content_bytes
            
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
