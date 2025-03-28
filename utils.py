import pandas as pd
import numpy as np
from Bio import PDB
from typing import Tuple, List, Dict
from itertools import combinations
import py3Dmol
import logging
import io

logger = logging.getLogger(__name__)
# Add basic configuration for the logger (e.g., to the console)
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')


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
            for i in range(len(residues) - 1):
                for j in range(i + 1, len(residues)):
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
                'Angle Match': '✓' if matches['differences']['matches']['angles'].get(f"{res1}→{res2}→{res2 + 1}", False) else '-'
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
        for res2 in selected_residues[i + 1:]:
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

    # Calculate distance-based similarity using exponential decay (relaxed characteristic length)
    if diffs['distances']:
        distance_similarities = [np.exp(-diff / 5.0) for diff in diffs['distances'].values()]
        distance_score = (sum(distance_similarities) / len(distance_similarities)) * 100

    # Calculate angle-based similarity using exponential decay (relaxed characteristic angle)
    if diffs['angles']:
        angle_similarities = [np.exp(-diff / 15.0) for diff in diffs['angles'].values()]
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

        # Compare distances with more relaxed threshold (5.0 Å)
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

                # Relaxed threshold (5.0 Å)
                diffs['matches']['distances'][key1] = diff <= 5.0

        # Compare angles with more relaxed threshold (15°)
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

                # Relaxed threshold (15°)
                diffs['matches']['angles'][key1] = diff <= 15.0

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


def find_best_matching_residues(df1, residues1, df2):
    """Find the best matching residues while maintaining sequential order."""
    try:
        logger.info(f"Finding best matching residues for {len(residues1)} reference residues")
        
        # Validate input dataframes and residues
        if df1 is None or df1.empty:
            logger.error("Reference structure dataframe is empty")
            return None
            
        if df2 is None or df2.empty:
            logger.error("Target structure dataframe is empty")
            return None
            
        if not residues1:
            logger.error("No reference residues provided")
            return None
        
        # Check required columns exist in both dataframes
        required_columns = ['Residue_Number', 'X', 'Y', 'Z', 'Residue']
        for df_name, df in [("Reference", df1), ("Target", df2)]:
            missing_columns = [col for col in required_columns if col not in df.columns]
            if missing_columns:
                logger.error(f"{df_name} dataframe missing required columns: {missing_columns}")
                return None
        
        # Verify all residues exist in the reference dataframe
        valid_residues = [r for r in residues1 if r in df1['Residue_Number'].values]
        if len(valid_residues) != len(residues1):
            missing = set(residues1) - set(valid_residues)
            logger.warning(f"Some reference residues not found in reference structure: {missing}")
            if not valid_residues:
                logger.error("No valid residues remain after filtering")
                return None
            residues1 = valid_residues
            logger.info(f"Proceeding with {len(residues1)} valid residues")
        
        # Calculate relationships for the first structure
        logger.info("Calculating spatial relationships for reference residues")
        rel1 = calculate_spatial_relationships(df1, residues1)
        if not rel1 or not rel1.get('distances'):
            logger.warning("Could not calculate relationships for reference structure")
            return None

        # Get residue types for first structure
        residue_types1 = {}
        try:
            for res in residues1:
                rows = df1[df1['Residue_Number'] == res]
                if rows.empty:
                    logger.warning(f"Reference residue {res} not found in dataframe")
                    return None
                residue_types1[res] = rows['Residue'].iloc[0]
        except Exception as e:
            logger.error(f"Error getting residue types from reference structure: {e}")
            return None

        # Find all matching residues in structure 2 with same type
        candidate_sets = []
        for res1, target_type in residue_types1.items():
            try:
                matching_rows = df2[df2['Residue'] == target_type]
                matching_residues = matching_rows['Residue_Number'].tolist()
                
                if not matching_residues:
                    logger.warning(f"No matching residues found for type {target_type} (residue {res1})")
                    return None
                    
                logger.info(f"Found {len(matching_residues)} candidates for residue {res1} ({target_type})")
                candidate_sets.append(matching_residues)
            except Exception as e:
                logger.error(f"Error finding matches for residue {res1}: {e}")
                return None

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
        processed_combinations = 0
        
        # Calculate total possible combinations
        total_combinations = 1
        for candidate in candidate_sets:
            total_combinations *= len(candidate)
            
        # Limit combinations for performance
        if total_combinations > 10000:
            logger.warning(f"Too many combinations: {total_combinations}, limiting search space")
            # Reduce candidates to max 5 options per position
            original_count = sum(len(c) for c in candidate_sets)
            candidate_sets = [c[:5] if len(c) > 5 else c for c in candidate_sets]
            new_count = sum(len(c) for c in candidate_sets)
            
            # Recalculate total combinations
            total_combinations = 1
            for candidate in candidate_sets:
                total_combinations *= len(candidate)
                
            logger.info(f"Reduced candidate space from {original_count} to {new_count} options")
            logger.info(f"New total combinations: {total_combinations}")
        
        # Set maximum combinations to process
        max_combinations = min(total_combinations, 5000)
        logger.info(f"Will process up to {max_combinations} combinations")
        
        combination_generator = generate_ordered_combinations(candidate_sets)
        
        for candidate_set in combination_generator:
            # Safety check for max combinations
            if processed_combinations >= max_combinations:
                logger.warning(f"Reached maximum combinations ({max_combinations}), stopping search")
                break
                
            # Validate candidate set
            if len(candidate_set) != len(residues1):
                logger.debug(f"Candidate set length mismatch: {len(candidate_set)} != {len(residues1)}")
                continue
                
            try:
                # Calculate spatial relationships for this candidate set
                rel2 = calculate_spatial_relationships(df2, list(candidate_set))
                
                # Skip if there are missing relationships
                if not rel2 or not rel2.get('distances'):
                    logger.debug(f"Skipping candidate set - missing relationships")
                    continue

                # Compare spatial relationships and calculate similarity
                diffs = compare_spatial_relationships(rel1, rel2)
                similarity = calculate_similarity_score(diffs)
                processed_combinations += 1
                
                # Progress logging
                if processed_combinations % 500 == 0:
                    logger.info(f"Processed {processed_combinations} combinations...")

                # Update best match if this one is better
                if similarity['overall_score'] > best_similarity:
                    best_similarity = similarity['overall_score']
                    
                    # Safely get residue types dictionary
                    types_dict = {}
                    for res in candidate_set:
                        matching_rows = df2[df2['Residue_Number'] == res]
                        if not matching_rows.empty:
                            types_dict[res] = matching_rows['Residue'].iloc[0]
                    
                    best_matches = {
                        'residues': candidate_set,
                        'similarity': similarity,
                        'relationships': rel2,
                        'differences': diffs,
                        'rel1': rel1,
                        'types': types_dict
                    }
                    logger.info(f"Found better match with similarity score: {best_similarity:.1f}%")
            except Exception as e:
                logger.debug(f"Error processing candidate set: {e}")
                continue

        logger.info(f"Processed {processed_combinations} of {total_combinations} combinations")
        logger.info(f"Best similarity score found: {best_similarity:.1f}%")

        # Return best match regardless of score
        return best_matches

    except Exception as e:
        logger.error(f"Error in find_best_matching_residues: {str(e)}", exc_info=True)
        return None


def batch_find_matching_residues(reference_df, reference_residues, target_dfs):
    """Find matching residues in multiple target structures compared to a reference."""
    batch_results = {}
    
    logger.info(f"Starting batch comparison with {len(target_dfs)} target structures")
    logger.info(f"Reference residues: {reference_residues}")
    
    if not target_dfs:
        logger.warning("No target structures provided for batch comparison")
        return {}
        
    if not reference_residues:
        logger.warning("No reference residues provided for batch comparison")
        return {}
        
    for idx, (target_name, target_df) in enumerate(target_dfs):
        try:
            logger.info(f"Processing target {idx+1}/{len(target_dfs)}: {target_name}")
            
            if target_df is None or target_df.empty:
                logger.warning(f"Empty dataframe for target {target_name}, skipping")
                continue
                
            # Verify target dataframe has expected columns
            required_columns = ['Residue_Number', 'X', 'Y', 'Z', 'Residue']
            missing_columns = [col for col in required_columns if col not in target_df.columns]
            if missing_columns:
                logger.error(f"Target {target_name} missing required columns: {missing_columns}")
                continue
                
            logger.info(f"Finding best matching residues for {target_name}")
            # Find best matching residues in current target
            matches = find_best_matching_residues(reference_df, reference_residues, target_df)
            
            if matches:
                logger.info(f"Matches found for {target_name}, creating comparison tables")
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
                logger.info(f"Successfully processed {target_name} with similarity score: {matches['similarity']['overall_score']:.1f}%")
            else:
                logger.warning(f"No matches found for {target_name}")

        except Exception as e:
            logger.error(f"Error processing {target_name}: {str(e)}", exc_info=True)
            continue
    
    logger.info(f"Batch comparison completed. Processed {len(batch_results)}/{len(target_dfs)} structures successfully")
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

def prepare_comparison_tables_for_download(batch_results):
    """Prepare labeled comparison tables for batch download."""
    import io
    import pandas as pd

    # Create a buffer to store CSV data
    buffer = io.StringIO()

    for target_name, matches in batch_results.items():
        # Write header for this structure
        buffer.write(f"\nResults for {target_name}\n")
        buffer.write("="* 50 + "\n\n")

        # Write similarity scores
        buffer.write("Similarity Scores:\n")
        buffer.write(f"Overall Similarity: {matches['similarity']['overall_score']:.1f}%\n")
        buffer.write(f"Distance Similarity: {matches['similarity']['distance_score']:.1f}%\n")
        buffer.write(f"Angle Similarity: {matches['similarity']['angle_score']:.1f}%\n\n")

        # Write residue comparison table
        buffer.write("Residue Comparison Table:\n")
        matches['comparison_table'].to_csv(buffer, index=False)
        buffer.write("\n")

        # Write distance comparison table
        buffer.write("Distance Comparison Table:\n")
        matches['distance_table'].to_csv(buffer, index=False)
        buffer.write("\n")
        buffer.write("-"* 50 + "\n")

    return buffer.getvalue()