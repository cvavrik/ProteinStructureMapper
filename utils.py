import pandas as pd
import numpy as np
from Bio import PDB
from typing import Tuple, List, Dict
from itertools import combinations
import py3Dmol
import logging

logger = logging.getLogger(__name__)

def parse_residue_range(range_str: str, available_residues: List[int]) -> List[int]:
    """Parse a range string like '180-200' into a list of residue numbers."""
    try:
        residues = set()
        parts = range_str.replace(' ', '').split(',')

        for part in parts:
            if '-' in part:
                start, end = map(int, part.split('-'))
                residues.update(range(start, end + 1))
            else:
                residues.add(int(part))

        valid_residues = sorted(list(residues & set(available_residues)))
        if not valid_residues:
            raise ValueError("No valid residues found in the specified range")
        return valid_residues
    except Exception as e:
        raise ValueError(f"Invalid residue range format: {str(e)}")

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
    """Extract residue coordinates from PDB file content."""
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

def create_enhanced_3d_view(pdb_content, residues, color='blue', highlight_interactions=True):
    """Create an enhanced 3D visualization with better residue highlighting."""
    try:
        # Convert bytes to string if needed
        if isinstance(pdb_content, bytes):
            pdb_content = pdb_content.decode('utf-8')

        # Create viewer with better default settings
        viewer = py3Dmol.view(width=400, height=400)

        # Add model with explicit format
        viewer.addModel(pdb_content, format="pdb")

        # Set better default representation
        viewer.setStyle({'cartoon': {'color': 'lightgray', 'opacity': 0.8}})

        # Highlight selected residues
        for res in residues:
            viewer.addStyle(
                {'resi': str(res)}, 
                {
                    'stick': {'color': color, 'radius': 0.2},
                    'cartoon': {'color': color, 'opacity': 1.0},
                    'sphere': {'color': color, 'opacity': 0.8, 'radius': 0.5}
                }
            )

        # Add interactions if requested
        if highlight_interactions and len(residues) > 1:
            for i in range(len(residues)-1):
                for j in range(i+1, len(residues)):
                    viewer.addCylinder({
                        'start': {'resi': str(residues[i])},
                        'end': {'resi': str(residues[j])},
                        'radius': 0.1,
                        'color': color,
                        'opacity': 0.5
                    })

        # Set optimal view
        viewer.zoomTo({'resi': [str(r) for r in residues]})

        # Return the HTML content
        html_content = viewer._make_html()
        return html_content

    except Exception as e:
        logger.error(f"Error in create_enhanced_3d_view: {str(e)}", exc_info=True)
        raise ValueError(f"Failed to create 3D visualization: {str(e)}")

def create_comparison_table(residues1, matches, df1, df2):
    """Create a detailed comparison table between reference and matched residues."""
    comparison_data = []
    for i, (res1, res2) in enumerate(zip(residues1, matches['residues'])):
        try:
            res1_type = df1[df1['Residue_Number'] == res1]['Residue'].iloc[0]
            res2_type = df2[df2['Residue_Number'] == res2]['Residue'].iloc[0]
            comparison_data.append({
                'Position': i + 1,
                'Reference Residue': f"{res1} ({res1_type})",
                'Target Residue': f"{res2} ({res2_type})",
                'Distance Match': '✓' if matches['differences']['matches']['distances'].get(f"{res1}→{res2}", False) else '✗',
                'Angle Match': '✓' if matches['differences']['matches']['angles'].get(f"{res1}→{res2}→{res2+1}", False) else '-'
            })
        except Exception as e:
            logger.error(f"Error creating comparison entry: {str(e)}")
            continue
    return pd.DataFrame(comparison_data)

def create_distance_table(rel1, rel2, diffs):
    """Create a detailed distance comparison table."""
    data = []
    for (res1_1, res1_2), (res2_1, res2_2) in zip(rel1['ordered_pairs'], rel2['ordered_pairs']):
        try:
            key1 = f"{res1_1}→{res1_2}"
            key2 = f"{res2_1}→{res2_2}"

            dist1 = rel1['distances'][key1]
            dist2 = rel2['distances'][key2]
            diff = diffs['distances'][key1]
            percent = diffs['percent_differences']['distances'][key1]

            data.append({
                'Reference Pair': key1,
                'Reference Distance (Å)': f"{dist1:.2f}",
                'Target Pair': key2,
                'Target Distance (Å)': f"{dist2:.2f}",
                'Difference (Å)': f"{diff:.2f}",
                'Difference (%)': f"{percent:.1f}%"
            })
        except Exception as e:
            logger.error(f"Error creating distance comparison entry: {str(e)}")
            continue
    return pd.DataFrame(data)

def calculate_spatial_relationships(df: pd.DataFrame, selected_residues: List[int]) -> Dict:
    """Calculate spatial relationships between selected residues."""
    if len(selected_residues) < 2:
        return {
            'distances': {},
            'angles': {},
            'identities': {},
            'ordered_pairs': [],
            'input_order': selected_residues
        }

    coords = {}
    identities = {}
    ordered_pairs = []
    distances = {}
    angles = {}

    # Store coordinates and identities
    for res_num in selected_residues:
        res_data = df[df['Residue_Number'] == res_num].iloc[0]
        coords[res_num] = np.array([res_data['X'], res_data['Y'], res_data['Z']])
        identities[res_num] = res_data['Residue']

    # Calculate distances
    for i, res1 in enumerate(selected_residues[:-1]):
        for res2 in selected_residues[i+1:]:
            dist = np.linalg.norm(coords[res1] - coords[res2])
            key = f"{res1}→{res2}"
            distances[key] = round(dist, 3)
            ordered_pairs.append((res1, res2))

    # Calculate angles for triplets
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

def calculate_similarity_score(diffs: Dict) -> Dict:
    """Calculate similarity score between two structures."""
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

    # Calculate overall similarity score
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

    # Compare residue types
    if len(rel1['input_order']) == len(rel2['input_order']):
        types1 = [rel1['identities'][r] for r in rel1['input_order']]
        types2 = [rel2['identities'][r] for r in rel2['input_order']]
        diffs['identity_match'] = types1 == types2

        # Compare distances
        pairs1 = rel1['ordered_pairs']
        pairs2 = rel2['ordered_pairs']

        if len(pairs1) == len(pairs2):
            for (r1_a, r1_b), (r2_a, r2_b) in zip(pairs1, pairs2):
                key1 = f"{r1_a}→{r1_b}"
                key2 = f"{r2_a}→{r2_b}"

                dist1 = rel1['distances'][key1]
                dist2 = rel2['distances'][key2]

                diff = abs(dist1 - dist2)
                diffs['distances'][key1] = round(diff, 3)

                # Calculate percent difference
                avg_dist = (dist1 + dist2) / 2
                percent_diff = (diff / avg_dist) * 100 if avg_dist != 0 else 0
                diffs['percent_differences']['distances'][key1] = round(percent_diff, 1)

                # Check if within threshold (3.0 Å)
                diffs['matches']['distances'][key1] = diff <= 3.0

        # Compare angles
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

def batch_find_matching_residues(reference_df, reference_residues, target_dfs):
    """Find matching residues in multiple target structures."""
    batch_results = {}

    for target_name, target_df in target_dfs:
        try:
            logger.info(f"Processing {target_name}")
            # Calculate reference relationships once
            rel1 = calculate_spatial_relationships(reference_df, reference_residues)
            if not rel1['distances']:
                logger.warning(f"Could not calculate relationships for reference structure")
                continue

            # Get reference residue types
            residue_types1 = {
                res: reference_df[reference_df['Residue_Number'] == res]['Residue'].iloc[0]
                for res in reference_residues
            }

            # Find matching residues in target
            candidate_sets = []
            for res1, target_type in residue_types1.items():
                matching_residues = target_df[target_df['Residue'] == target_type]['Residue_Number'].tolist()
                if not matching_residues:
                    logger.warning(f"No matching residues found for type {target_type} in {target_name}")
                    break
                candidate_sets.append(matching_residues)

            if len(candidate_sets) != len(reference_residues):
                logger.warning(f"Incomplete residue matches in {target_name}")
                continue

            # Find best matching combination
            best_similarity = 0
            best_matches = None

            for candidate_set in generate_ordered_combinations(candidate_sets):
                rel2 = calculate_spatial_relationships(target_df, list(candidate_set))
                if not rel2['distances']:
                    continue

                diffs = compare_spatial_relationships(rel1, rel2)
                similarity = calculate_similarity_score(diffs)

                if similarity['overall_score'] > best_similarity:
                    best_similarity = similarity['overall_score']
                    best_matches = {
                        'residues': candidate_set,
                        'similarity': similarity,
                        'relationships': rel2,
                        'differences': diffs,
                        'rel1': rel1,
                        'types': {res: target_df[target_df['Residue_Number'] == res]['Residue'].iloc[0]
                                for res in candidate_set}
                    }

            if best_matches and best_matches['similarity']['overall_score'] > 40:  # More relaxed threshold
                logger.info(f"Found matches for {target_name} with score {best_similarity}")
                best_matches['comparison_table'] = create_comparison_table(
                    reference_residues, 
                    best_matches, 
                    reference_df, 
                    target_df
                )
                best_matches['distance_table'] = create_distance_table(
                    best_matches['rel1'],
                    best_matches['relationships'],
                    best_matches['differences']
                )
                batch_results[target_name] = best_matches
            else:
                logger.warning(f"No suitable matches found for {target_name}")

        except Exception as e:
            logger.error(f"Error processing {target_name}: {str(e)}", exc_info=True)
            continue

    return batch_results

def generate_ordered_combinations(candidates_list):
    """Generate combinations that maintain sequential order."""
    def backtrack(pos, prev_res, current):
        if pos == len(candidates_list):
            yield current[:]
            return

        for res in candidates_list[pos]:
            if prev_res is None or res > prev_res:
                current.append(res)
                yield from backtrack(pos + 1, res, current)
                current.pop()

    yield from backtrack(0, None, [])

def parse_residue_input(input_str: str, available_residues: List[int]) -> List[int]:
    """Parse comma-separated residue input and validate against available residues."""
    try:
        residues = [int(x.strip()) for x in input_str.split(',') if x.strip()]
        valid_residues = [r for r in residues if r in available_residues]
        if len(valid_residues) != len(residues):
            invalid = set(residues) - set(available_residues)
            logger.warning(f"Invalid residues ignored: {invalid}")
        return valid_residues
    except:
        return []

def calculate_similarity_score(diffs: Dict) -> Dict:
    """Calculate similarity score between two structures."""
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

def create_enhanced_3d_view(pdb_content, residues, color='blue', highlight_interactions=True):
    """Create an enhanced 3D visualization with better residue highlighting."""
    try:
        # Convert bytes to string if needed
        if isinstance(pdb_content, bytes):
            pdb_content = pdb_content.decode('utf-8')

        # Create viewer with better default settings
        viewer = py3Dmol.view(width=400, height=400)

        # Add model with explicit format
        viewer.addModel(pdb_content, format="pdb")

        # Set better default representation
        viewer.setStyle({'cartoon': {'color': 'lightgray', 'opacity': 0.8}})

        # Highlight selected residues
        for res in residues:
            viewer.addStyle(
                {'resi': str(res)}, 
                {
                    'stick': {'color': color, 'radius': 0.2},
                    'cartoon': {'color': color, 'opacity': 1.0},
                    'sphere': {'color': color, 'opacity': 0.8, 'radius': 0.5}
                }
            )

        # Add interactions if requested
        if highlight_interactions and len(residues) > 1:
            for i in range(len(residues)-1):
                for j in range(i+1, len(residues)):
                    viewer.addCylinder({
                        'start': {'resi': str(residues[i])},
                        'end': {'resi': str(residues[j])},
                        'radius': 0.1,
                        'color': color,
                        'opacity': 0.5
                    })

        # Set optimal view
        viewer.zoomTo({'resi': [str(r) for r in residues]})

        # Return the HTML content
        html_content = viewer._make_html()
        return html_content

    except Exception as e:
        logger.error(f"Error in create_enhanced_3d_view: {str(e)}", exc_info=True)
        raise ValueError(f"Failed to create 3D visualization: {str(e)}")

def find_best_matching_residues(df1, residues1, df2):
    """Find the best matching residues while maintaining sequential order."""
    try:
        # Calculate relationships for the first structure
        rel1 = calculate_spatial_relationships(df1, residues1)
        if not rel1['distances']:
            return None

        # Get residue types for first structure
        residue_types1 = {
            res: df1[df1['Residue_Number'] == res]['Residue'].iloc[0]
            for res in residues1
        }

        # Find all matching residues in structure 2 with same type
        candidate_sets = []
        for res1, target_type in residue_types1.items():
            matching_residues = df2[df2['Residue'] == target_type]['Residue_Number'].tolist()
            if not matching_residues:
                logger.warning(f"No matching residues found for type {target_type}")
                return None
            candidate_sets.append(matching_residues)

        def generate_ordered_combinations(candidates_list):
            """Generate combinations that maintain sequential order."""
            def backtrack(pos, prev_res, current):
                if pos == len(candidates_list):
                    yield current[:]
                    return

                for res in candidates_list[pos]:
                    if prev_res is None or res > prev_res:
                        current.append(res)
                        yield from backtrack(pos + 1, res, current)
                        current.pop()

            yield from backtrack(0, None, [])

        # Find best matching combination
        best_matches = None
        best_similarity = 0

        for candidate_set in generate_ordered_combinations(candidate_sets):
            rel2 = calculate_spatial_relationships(df2, list(candidate_set))
            if not rel2['distances']:
                continue

            diffs = compare_spatial_relationships(rel1, rel2)
            similarity = calculate_similarity_score(diffs)

            # Relaxed matching criteria
            if similarity['overall_score'] > best_similarity:
                best_similarity = similarity['overall_score']
                best_matches = {
                    'residues': candidate_set,
                    'similarity': similarity,
                    'relationships': rel2,
                    'differences': diffs,
                    'rel1': rel1,
                    'types': {res: df2[df2['Residue_Number'] == res]['Residue'].iloc[0]
                             for res in candidate_set}
                }

        if best_matches and best_matches['similarity']['overall_score'] > 50:  # Relaxed threshold
            return best_matches
        return None

    except Exception as e:
        logger.error(f"Error in find_best_matching_residues: {str(e)}", exc_info=True)
        return None

def batch_find_matching_residues(reference_df, reference_residues, target_dfs):
    """Find matching residues in multiple target structures compared to a reference."""
    batch_results = {}

    for target_name, target_df in target_dfs:
        try:
            # Find best matching residues in current target
            matches = find_best_matching_residues(reference_df, reference_residues, target_df)
            if matches:
                matches['comparison_table'] = create_comparison_table(
                    reference_residues, 
                    matches, 
                    reference_df, 
                    target_df
                )
                matches['distance_table'] = create_distance_table(
                    matches['rel1'],
                    matches['relationships'],
                    matches['differences']
                )
                batch_results[target_name] = matches
            else:
                logger.warning(f"No matches found for {target_name}")

        except Exception as e:
            logger.error(f"Error processing {target_name}: {str(e)}", exc_info=True)
            continue

    return batch_results

def calculate_spatial_relationships(df: pd.DataFrame, selected_residues: List[int]) -> Dict:
    """Calculate spatial relationships between selected residues."""
    if len(selected_residues) < 2:
        return {
            'distances': {},
            'angles': {},
            'identities': {},
            'ordered_pairs': [],
            'input_order': selected_residues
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
    for i, res1 in enumerate(selected_residues[:-1]):
        for res2 in selected_residues[i+1:]:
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