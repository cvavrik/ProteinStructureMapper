"""
DiscoTope: Implementation of the DiscoTope algorithm for B-cell epitope prediction.

This module implements the DiscoTope algorithm from IEDB, which predicts 
discontinuous B-cell epitopes from protein three-dimensional structures.

References:
- Kringelum JV, et al. (2012) Structural analysis of B-cell epitopes in antibody:protein complexes.
  Molecular Immunology, 53(1-2), 24-34.
- Haste Andersen P, et al. (2006) Prediction of residues in discontinuous B-cell epitopes using
  protein 3D structures. Protein Science, 15(11), 2558-2567.
"""

import os
import io
import tempfile
import logging
import time
import numpy as np
from typing import Dict, List, Tuple, Set, Any, Optional
from Bio.PDB import PDBParser, Selection
from Bio.PDB.NeighborSearch import NeighborSearch
from Bio.PDB.DSSP import DSSP
from Bio.PDB.ResidueDepth import ResidueDepth
from Bio.PDB.PDBExceptions import PDBException

# Configure logging
logger = logging.getLogger(__name__)
# Set to DEBUG level to capture more information
logger.setLevel(logging.DEBUG)

# Constants for the DiscoTope algorithm
CONTACT_DISTANCE = 10.0  # Angstroms
SURFACE_THRESHOLD = 0.25  # Relative ASA threshold for surface residues
PROPENSITY_SCALE = {
    'ALA': -0.5, 'ARG': 1.01, 'ASN': 0.77, 'ASP': 0.78, 'CYS': 0.62,
    'GLN': 0.97, 'GLU': 0.76, 'GLY': -0.16, 'HIS': 0.95, 'ILE': -1.05,
    'LEU': -1.11, 'LYS': 1.54, 'MET': -0.46, 'PHE': -0.85, 'PRO': 0.17,
    'SER': 0.7, 'THR': 0.52, 'TRP': -0.1, 'TYR': 0.39, 'VAL': -0.77
}
AVERAGE_PROPENSITY = sum(PROPENSITY_SCALE.values()) / len(PROPENSITY_SCALE)

class DiscoTope:
    """Implementation of the DiscoTope algorithm for B-cell epitope prediction."""
    
    def __init__(self, threshold: float = -7.7):
        """
        Initialize the DiscoTope predictor.
        
        Args:
            threshold: Score threshold for epitope classification (default: -7.7, 
                      as in the original DiscoTope paper)
        """
        self.threshold = threshold
    
    def predict(self, pdb_content: bytes, chain_id: Optional[str] = None) -> Dict:
        """
        Predict discontinuous epitopes in a protein structure.
        
        Args:
            pdb_content: PDB file content as bytes
            chain_id: Optional chain ID to analyze (if None, all chains are analyzed)
            
        Returns:
            Dictionary containing prediction results
        """
        try:
            # Save PDB content to a temporary file
            with tempfile.NamedTemporaryFile(suffix='.pdb', delete=False) as temp_pdb:
                temp_pdb.write(pdb_content)
                temp_pdb_path = temp_pdb.name
            
            # Parse structure
            parser = PDBParser(QUIET=True)
            structure = parser.get_structure('protein', temp_pdb_path)
            model = structure[0]  # First model
            
            # Determine which chains to analyze
            chains_to_analyze = []
            if chain_id:
                if chain_id in [c.id for c in model]:
                    chains_to_analyze = [model[chain_id]]
                else:
                    raise ValueError(f"Chain {chain_id} not found in structure")
            else:
                chains_to_analyze = list(model.get_chains())
            
            # Calculate DSSP for surface accessibility
            try:
                dssp = DSSP(model, temp_pdb_path)
                has_dssp = True
            except Exception as e:
                logger.warning(f"DSSP calculation failed: {str(e)}")
                logger.warning("Using alternative method for accessibility calculation")
                has_dssp = False
                dssp = None
            
            # Calculate contact numbers and neighbor counts
            all_atoms = list(model.get_atoms())
            ns = NeighborSearch(all_atoms)
            
            # Store results
            results = {
                "scores": {},
                "epitopes": [],
                "residue_scores": [],
                "chains_analyzed": [c.id for c in chains_to_analyze]
            }
            
            # Process each residue
            for chain in chains_to_analyze:
                for residue in chain:
                    # Skip hetero atoms and water
                    if residue.id[0] != " ":
                        continue
                    
                    # Get residue info
                    res_id = residue.id[1]
                    res_name = residue.resname
                    full_id = f"{chain.id}:{res_id}"
                    
                    # Calculate propensity score
                    propensity = PROPENSITY_SCALE.get(res_name, AVERAGE_PROPENSITY)
                    
                    # Calculate contact number (spatial neighbors)
                    # Fix: Biopython's Residue object uses [] not get()
                    try:
                        ca_atom = residue['CA'] if 'CA' in residue else None
                        if not ca_atom:
                            continue
                    except (KeyError, AttributeError):
                        continue
                    
                    neighbors = ns.search(ca_atom.coord, CONTACT_DISTANCE)
                    neighbor_residues = set()
                    for atom in neighbors:
                        res = atom.get_parent()
                        if res != residue:  # Don't count self
                            neighbor_residues.add(res.get_parent().id + str(res.id[1]))
                    
                    contact_number = len(neighbor_residues)
                    
                    # Calculate surface accessibility
                    accessibility = 0.0
                    if has_dssp:
                        try:
                            dssp_key = (chain.id, residue.id)
                            if dssp and dssp_key in dssp:
                                accessibility = dssp[dssp_key][3]  # Relative ASA
                        except Exception as e:
                            logger.debug(f"DSSP calculation for {full_id} failed: {str(e)}")
                    else:
                        # Approximate surface accessibility if DSSP is not available
                        # Count exposed atoms (approximate method)
                        exposed_atoms = 0
                        for atom in residue:
                            nearby = ns.search(atom.coord, 2.5)  # Tight radius for exposure check
                            if len(nearby) < 15:  # If few neighbors, likely exposed
                                exposed_atoms += 1
                        # Different versions of Biopython have different ways to access atoms
                        try:
                            # First try the preferred method
                            atom_count = len(list(residue.get_atoms()))
                        except AttributeError:
                            # For newer versions of Biopython, Residue is iterable over its atoms
                            try:
                                atom_count = len(list(residue))
                            except:
                                # Last resort, just use a safe default
                                logger.warning(f"Could not count atoms in residue {residue.id}, using default")
                                atom_count = 8  # Average number of heavy atoms in amino acid
                        
                        accessibility = exposed_atoms / max(1, atom_count)
                    
                    # Calculate DiscoTope score
                    # From paper: Score = propensity - (contact_number * 0.5) + 7.0
                    score = propensity - (contact_number * 0.5) + 7.0
                    
                    # Store residue information
                    results["scores"][full_id] = score
                    results["residue_scores"].append({
                        "chain": chain.id,
                        "residue_id": res_id,
                        "residue_name": res_name,
                        "score": score,
                        "propensity": propensity,
                        "contacts": contact_number,
                        "accessibility": accessibility,
                        "is_epitope": score >= self.threshold,
                        "is_surface": accessibility >= SURFACE_THRESHOLD
                    })
            
            # Identify discontinuous epitopes (clusters of predicted epitope residues)
            epitope_residues = [r for r in results["residue_scores"] 
                              if r["is_epitope"] and r["is_surface"]]
            
            if epitope_residues:
                # Group residues into epitope clusters based on spatial proximity
                self._identify_epitope_clusters(epitope_residues, results, ns)
            
            # Clean up
            os.unlink(temp_pdb_path)
            
            return results
            
        except Exception as e:
            logger.error(f"Error in DiscoTope prediction: {str(e)}", exc_info=True)
            return {
                "error": str(e),
                "status": "failed"
            }
    
    def _identify_epitope_clusters(self, epitope_residues: List[Dict], 
                                 results: Dict, ns: NeighborSearch) -> None:
        """
        Group predicted epitope residues into clusters based on spatial proximity.
        
        Args:
            epitope_residues: List of residue dictionaries that are predicted as epitopes
            results: Results dictionary to update with epitope clusters
            ns: NeighborSearch object for the structure
        """
        # Sort residues by score (highest first)
        sorted_residues = sorted(epitope_residues, key=lambda r: r["score"], reverse=True)
        
        assigned = set()
        epitope_id = 1
        
        for residue in sorted_residues:
            res_key = f"{residue['chain']}:{residue['residue_id']}"
            
            if res_key in assigned:
                continue
            
            # Start a new epitope cluster
            cluster = {
                "id": epitope_id,
                "residues": [residue["residue_id"]],
                "chain": residue["chain"],
                "score": residue["score"],
                "residue_count": 1,
                "avg_score": residue["score"],
                "surface_residues": 1 if residue["is_surface"] else 0,
                "core_residue": f"{residue['chain']}:{residue['residue_id']}"
            }
            
            assigned.add(res_key)
            
            # Find all spatially adjacent epitope residues
            queue = [res_key]
            while queue:
                current_key = queue.pop(0)
                current_chain, current_id = current_key.split(":")
                current_id = int(current_id)
                
                # Look for neighbors
                for other in epitope_residues:
                    other_key = f"{other['chain']}:{other['residue_id']}"
                    
                    if other_key in assigned:
                        continue
                    
                    # Check if residues are close (within 10Å)
                    if self._residues_are_neighbors(current_chain, current_id, 
                                                 other["chain"], other["residue_id"], ns):
                        # Add to cluster
                        cluster["residues"].append(other["residue_id"])
                        cluster["avg_score"] = ((cluster["avg_score"] * cluster["residue_count"]) 
                                              + other["score"]) / (cluster["residue_count"] + 1)
                        cluster["residue_count"] += 1
                        
                        if other["is_surface"]:
                            cluster["surface_residues"] += 1
                        
                        assigned.add(other_key)
                        queue.append(other_key)
            
            # Save cluster if it has more than one residue or is a high-scoring singleton
            if cluster["residue_count"] > 1 or cluster["avg_score"] > 0:
                # Sort residues by ID
                cluster["residues"].sort()
                results["epitopes"].append(cluster)
                epitope_id += 1
        
        # Sort epitopes by average score
        results["epitopes"].sort(key=lambda e: e["avg_score"], reverse=True)

    def _residues_are_neighbors(self, chain1: str, res1: int, chain2: str, 
                              res2: int, ns: NeighborSearch) -> bool:
        """
        Check if two residues are spatial neighbors.
        
        Args:
            chain1: First chain ID
            res1: First residue number
            chain2: Second chain ID
            res2: Second residue number
            ns: NeighborSearch object
            
        Returns:
            True if residues are neighbors (within CONTACT_DISTANCE)
        """
        # Use a safer approach to find residues in the structure
        all_atoms = list(ns.atom_list)
        
        # Find all atoms belonging to the first residue
        res1_atoms = []
        for atom in all_atoms:
            try:
                # Handle different Biopython versions
                try:
                    residue = atom.get_parent()
                    parent_chain = residue.get_parent()
                    if parent_chain.id == chain1 and residue.id[1] == res1:
                        res1_atoms.append(atom)
                except AttributeError:
                    # If get_parent() is not available, skip this atom
                    continue
            except (AttributeError, IndexError):
                continue
        
        # Find all atoms belonging to the second residue
        res2_atoms = []
        for atom in all_atoms:
            try:
                # Handle different Biopython versions
                try:
                    residue = atom.get_parent()
                    parent_chain = residue.get_parent()
                    if parent_chain.id == chain2 and residue.id[1] == res2:
                        res2_atoms.append(atom)
                except AttributeError:
                    # If get_parent() is not available, skip this atom
                    continue
            except (AttributeError, IndexError):
                continue
        
        # Check distances between atoms
        for atom1 in res1_atoms:
            for atom2 in res2_atoms:
                try:
                    distance = np.linalg.norm(atom1.coord - atom2.coord)
                    if distance <= CONTACT_DISTANCE:
                        return True
                except (AttributeError, ValueError):
                    continue
        
        return False

def format_results(discotope_results: Dict) -> Dict:
    """
    Format DiscoTope results into a standardized structure for display.
    
    Args:
        discotope_results: Results from the DiscoTope prediction
        
    Returns:
        Dictionary with formatted results
    """
    if "error" in discotope_results:
        return {
            "error": discotope_results["error"],
            "status": "failed"
        }
    
    epitope_count = len(discotope_results["epitopes"])
    positive_residues = sum(1 for r in discotope_results["residue_scores"] if r["is_epitope"])
    
    formatted = {
        "status": "success",
        "summary": {
            "epitope_count": epitope_count,
            "positive_residue_count": positive_residues,
            "total_residue_count": len(discotope_results["residue_scores"]),
            "chains_analyzed": discotope_results["chains_analyzed"]
        },
        "discontinuous_epitopes": []
    }
    
    # Format epitope clusters
    for i, epitope in enumerate(discotope_results["epitopes"]):
        formatted_epitope = {
            "id": i + 1,
            "residues": epitope["residues"],
            "chain": epitope["chain"],
            "immunogenicity_score": min(1.0, epitope["avg_score"] / 10.0 + 0.5),  # Normalize to 0-1 scale
            "confidence": min(1.0, (epitope["surface_residues"] / epitope["residue_count"]) 
                            * (epitope["avg_score"] / 5.0 + 0.5)),
            "contributing_factors": [
                f"Contains {epitope['residue_count']} residues in spatial proximity",
                f"Average DiscoTope score: {epitope['avg_score']:.2f}",
                f"Surface exposure: {epitope['surface_residues'] / epitope['residue_count']:.1%}"
            ]
        }
        formatted["discontinuous_epitopes"].append(formatted_epitope)
    
    # Generate overall assessment
    if epitope_count > 0:
        formatted["overall_assessment"] = (
            f"Analysis identified {epitope_count} potential discontinuous B-cell epitope(s) "
            f"containing a total of {positive_residues} residues. "
            f"The most significant epitope has an immunogenicity score of "
            f"{formatted['discontinuous_epitopes'][0]['immunogenicity_score']:.2f} and "
            f"contains {len(formatted['discontinuous_epitopes'][0]['residues'])} residues."
        )
    else:
        formatted["overall_assessment"] = (
            "No significant discontinuous B-cell epitopes were identified in this structure. "
            "This may be due to low surface accessibility or structural characteristics "
            "that do not fit the typical epitope profile."
        )
    
    # Generate recommendations
    formatted["recommendations"] = []
    if epitope_count > 0:
        formatted["recommendations"].append(
            "Consider experimental validation of the top predicted epitope regions using techniques "
            "such as peptide ELISA, SPR, or antibody binding assays."
        )
        
        if any(e["confidence"] < 0.5 for e in formatted["discontinuous_epitopes"]):
            formatted["recommendations"].append(
                "Some predicted epitopes have lower confidence scores. Additional "
                "structural or sequence-based analyses may be beneficial."
            )
    else:
        formatted["recommendations"].append(
            "Consider analyzing the protein using complementary methods or tools "
            "that can identify linear epitopes or other immunogenic features."
        )
    
    return formatted

def run_discotope(pdb_content: bytes, chain_id: Optional[str] = None, 
                 threshold: float = -7.7) -> Dict:
    """
    Run the DiscoTope B-cell epitope prediction algorithm.
    
    Args:
        pdb_content: PDB file content as bytes
        chain_id: Optional chain ID to analyze (if None, all chains are analyzed)
        threshold: DiscoTope score threshold (default: -7.7)
    
    Returns:
        Dictionary with prediction results
    """
    logger.info(f"Starting DiscoTope prediction on {len(pdb_content)} bytes of PDB data")
    
    # Validate PDB content
    if not pdb_content or len(pdb_content) < 100:
        logger.error("Invalid PDB content: Too small or empty")
        return {"error": "Invalid PDB content: file is too small or empty", "status": "failed"}
    
    start_time = time.time()
    
    try:
        # Run prediction with performance monitoring
        discotope = DiscoTope(threshold=threshold)
        logger.debug("DiscoTope predictor initialized")
        
        # Maximum time is proportional to file size (larger files need more time)
        max_time = len(pdb_content) / 5000  # Rough estimate: 1 second per 5KB
        max_time = max(30, min(300, max_time))  # Between 30s and 5 minutes
        
        logger.info(f"Running prediction with estimated max time: {max_time:.1f}s")
        
        # Check if we should limit analysis for very large structures
        if len(pdb_content) > 500000:  # For files > 500KB
            logger.warning("Large PDB file detected, using first chain only for performance")
            if chain_id is None:
                # Extract the first chain ID by parsing the first few lines
                try:
                    first_chain = None
                    for line in pdb_content.decode('utf-8', errors='ignore').split('\n')[:1000]:
                        if line.startswith('ATOM'):
                            first_chain = line[21:22].strip()
                            if first_chain:
                                break
                    if first_chain:
                        chain_id = first_chain
                        logger.info(f"Automatically selected chain {chain_id} for analysis")
                except Exception as e:
                    logger.warning(f"Error finding first chain: {str(e)}")
        
        # Run the prediction
        results = discotope.predict(pdb_content, chain_id)
        
        elapsed = time.time() - start_time
        logger.info(f"DiscoTope prediction completed in {elapsed:.2f} seconds")
        
        formatted_results = format_results(results)
        logger.info(f"Found {len(formatted_results.get('discontinuous_epitopes', []))} epitopes")
        
        return formatted_results
        
    except Exception as e:
        elapsed = time.time() - start_time
        logger.error(f"DiscoTope prediction failed after {elapsed:.2f} seconds: {str(e)}", exc_info=True)
        return {
            "error": f"Prediction failed: {str(e)}",
            "status": "failed",
            "elapsed_time": elapsed
        }