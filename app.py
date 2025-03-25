import streamlit as st
import pandas as pd
import numpy as np
import py3Dmol
import streamlit.components.v1 as components
import logging
import os
import sys
from pathlib import Path
from itertools import product
from utils import (
    validate_pdb_file, 
    extract_coordinates, 
    calculate_spatial_relationships, 
    compare_spatial_relationships, 
    parse_residue_input,
    create_enhanced_3d_view,
    calculate_similarity_score,
    parse_residue_range
)

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
    handlers=[
        logging.StreamHandler(sys.stdout),
        logging.FileHandler('streamlit_app.log')
    ]
)
logger = logging.getLogger(__name__)


def find_best_matching_residues(df1, residues1, df2):
    """Find the best matching residues while maintaining sequential order."""
    best_matches = {}
    best_similarity = 0

    try:
        # Calculate relationships for the first structure once
        rel1 = calculate_spatial_relationships(df1, residues1)
        if not rel1['distances']:
            raise ValueError("Could not calculate spatial relationships for the first structure")

        # Get residue types for first structure
        residue_types1 = {
            res: df1[df1['Residue_Number'] == res]['Residue'].iloc[0]
            for res in residues1
        }

        # For each position, find all residues in structure 2 with matching type
        candidate_sets = []
        progress_text = "Finding matching residues..."
        progress_bar = st.progress(0)

        for i, (res1, target_type) in enumerate(residue_types1.items()):
            # Find all residues in structure 2 with matching type
            matching_residues = df2[df2['Residue'] == target_type]['Residue_Number'].tolist()

            if not matching_residues:
                st.warning(f"No matching residues found for position {i+1} (type {target_type})")
                progress_bar.empty()
                return None

            candidate_sets.append(matching_residues)
            progress_bar.progress((i + 1) / len(residues1))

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

        # Generate ordered combinations
        total_combinations = np.prod([len(candidates) for candidates in candidate_sets])
        if total_combinations > 10000:
            st.warning(f"Large search space detected ({total_combinations:,} combinations). This may take a while.")

        progress_text = "Comparing spatial arrangements..."
        progress_bar = st.progress(0)
        processed = 0

        # Iterate through ordered combinations
        for candidate_set in generate_ordered_combinations(candidate_sets):
            # Calculate spatial relationships for candidate set
            rel2 = calculate_spatial_relationships(df2, list(candidate_set))
            if not rel2['distances']:
                continue

            # Compare the relationships
            diffs = compare_spatial_relationships(rel1, rel2)
            similarity = calculate_similarity_score(diffs)

            # Update best match if current similarity is higher
            if similarity['overall_score'] > best_similarity:
                best_similarity = similarity['overall_score']
                best_matches = {
                    'residues': candidate_set,
                    'similarity': similarity,
                    'relationships': rel2,
                    'differences': diffs,
                    'rel1': rel1,  # Store rel1 for later use
                    'types': {res: df2[df2['Residue_Number'] == res]['Residue'].iloc[0]
                             for res in candidate_set}
                }

            # Update progress
            processed += 1
            if processed % max(1, total_combinations // 100) == 0:
                progress_bar.progress(processed / total_combinations)

        progress_bar.empty()

        if not best_matches:
            raise ValueError("No valid matches found after comparing all combinations")

        return best_matches

    except Exception as e:
        logger.error(f"Error in find_best_matching_residues: {str(e)}", exc_info=True)
        raise ValueError(f"Failed to find matching residues: {str(e)}")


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


def create_comparison_table(residues1, best_matches, df1, candidate_sets):
    """Helper function to create the comparison table with correct column names"""
    comparison_data = []
    for i, (res1, res2) in enumerate(zip(residues1, best_matches['residues'])):
        comparison_data.append({
            'Position': i + 1,
            'Structure 1 Residue': f"{res1} ({df1[df1['Residue_Number'] == res1]['Residue'].iloc[0]})",
            'Structure 2 Residue': f"{res2} ({best_matches['types'][res2]})",
            'Candidate Options': ', '.join(map(str, candidate_sets[i]))
        })
    return comparison_data


def create_distance_comparison_table(rel1, rel2, diffs):
    """Create a detailed distance comparison table showing differences between structures"""
    try:
        data = []

        # Validate inputs
        if not rel1['distances'] or not rel2['distances']:
            raise ValueError("Missing distance information in relationships")

        if not rel1['ordered_pairs'] or not rel2['ordered_pairs']:
            raise ValueError("Missing ordered pairs in relationships")

        for key1, key2 in zip(rel1['ordered_pairs'], rel2['ordered_pairs']):
            res1_1, res1_2 = key1
            res2_1, res2_2 = key2

            dist1_key = f"{res1_1}→{res1_2}"
            dist2_key = f"{res2_1}→{res2_2}"

            if dist1_key not in rel1['distances'] or dist2_key not in rel2['distances']:
                continue

            dist1 = rel1['distances'][dist1_key]
            dist2 = rel2['distances'][dist2_key]
            diff = diffs['distances'][dist1_key]
            percent = diffs['percent_differences']['distances'][dist1_key]

            data.append({
                'Structure 1 Pair': f"{res1_1}→{res1_2}",
                'Distance 1 (Å)': f"{dist1:.2f}",
                'Structure 2 Pair': f"{res2_1}→{res2_2}",
                'Distance 2 (Å)': f"{dist2:.2f}",
                'Difference (Å)': f"{diff:.2f}",
                'Difference (%)': f"{percent:.1f}%"
            })

        if not data:
            raise ValueError("No valid distance comparisons could be generated")

        return pd.DataFrame(data)

    except Exception as e:
        logger.error(f"Error creating distance comparison table: {str(e)}", exc_info=True)
        raise ValueError(f"Failed to create distance comparison table: {str(e)}")



def batch_find_matching_residues(reference_df, reference_residues, target_dfs):
    """
    Find matching residues in multiple target structures compared to a reference.

    Args:
        reference_df: DataFrame for reference protein
        reference_residues: List of residues from reference protein
        target_dfs: List of (name, DataFrame) tuples for target proteins

    Returns:
        dict: Matching results for each target structure
    """
    batch_results = {}

    progress_text = "Processing target structures..."
    progress_bar = st.progress(0)

    for idx, (target_name, target_df) in enumerate(target_dfs):
        try:
            with st.spinner(f"Processing {target_name}..."):
                matches = find_best_matching_residues(reference_df, reference_residues, target_df)
                if matches:
                    batch_results[target_name] = matches
                else:
                    st.warning(f"No valid matches found in {target_name}")

            # Update progress
            progress_bar.progress((idx + 1) / len(target_dfs))

        except Exception as e:
            logger.error(f"Error processing {target_name}: {str(e)}", exc_info=True)
            st.error(f"Failed to process {target_name}: {str(e)}")

    progress_bar.empty()
    return batch_results


def main():
    try:
        # Set page config for better appearance and accessibility
        st.set_page_config(
            page_title="PDB Coordinate Extractor",
            page_icon="🧬",
            layout="wide",
            initial_sidebar_state="expanded",
            menu_items={
                'About': "A tool for analyzing protein structure spatial relationships"
            }
        )

        # Application header with proper semantic structure
        st.markdown("""
        <h1 role="heading" aria-level="1" style="display: flex; align-items: center;">
            <span role="img" aria-label="DNA helix emoji">🧬</span> 
            PDB Coordinate Extractor
        </h1>
        """, unsafe_allow_html=True)

        st.markdown("""
        <div role="contentinfo" aria-label="Quick Start Guide">
        <h2>Quick Start Guide</h2>
        <ol>
            <li><strong>Upload PDB Files:</strong> Use the file uploaders below to add your PDB structures</li>
            <li><strong>Select Residues:</strong> Enter residue numbers separated by commas (e.g., "1,5,10")</li>
            <li><strong>Analyze:</strong> View 3D visualizations and spatial relationships automatically</li>
            <li><strong>Export:</strong> Download coordinate data as CSV for further analysis</li>
        </ol>
        <p><em>Need help? Look for the ? icons next to each input for detailed instructions.</em></p>
        </div>
        """, unsafe_allow_html=True)

        # Add tabs for different modes
        tab1, tab2, tab3 = st.tabs([
            "Single Structure Analysis", 
            "Pairwise Comparison", 
            "Batch Comparison"
        ])

        with tab1:
            # File upload section with improved layout and accessibility
            col1, col2 = st.columns(2)

            with col1:
                st.markdown('<h2 role="heading" aria-level="2">📄 First Structure</h2>', unsafe_allow_html=True)
                file1 = st.file_uploader(
                    "Upload first PDB file",
                    type=['pdb'],
                    key="file1",
                    help="Upload a valid PDB file containing the first structure to analyze",
                    label_visibility="visible"
                )

            with col2:
                st.markdown('<h2 role="heading" aria-level="2">📄 Second Structure</h2>', unsafe_allow_html=True)
                file2 = st.file_uploader(
                    "Upload second PDB file (optional)",
                    type=['pdb'],
                    key="file2",
                    help="Upload another PDB file to compare with the first structure",
                    label_visibility="visible"
                )

            # Process files with better error handling and user feedback
            if file1 is not None or file2 is not None:
                col1, col2 = st.columns(2)

                df1 = pd.DataFrame()
                df2 = pd.DataFrame()
                selected_residues1 = []
                selected_residues2 = []

                # Process first file
                if file1 is not None:
                    with col1:
                        try:
                            with st.spinner("📊 Processing first structure..."):
                                file1_content = file1.read()
                                if not validate_pdb_file(file1_content):
                                    st.error("⚠️ Invalid PDB file format. Please check your file and try again.")
                                else:
                                    df1, message1 = extract_coordinates(file1_content)
                                    if not df1.empty:
                                        st.success("✅ " + message1)

                                        # Display statistics in a clean format with ARIA labels
                                        st.markdown('<h3 role="heading" aria-level="3">📊 Structure Info</h3>', unsafe_allow_html=True)
                                        col1a, col1b, col1c = st.columns(3)
                                        with col1a:
                                            st.metric(
                                                "Total Residues",
                                                len(df1),
                                                help="Total number of residues in the structure",
                                                label_visibility="visible"
                                            )
                                        with col1b:
                                            st.metric(
                                                "Chains",
                                                df1['Chain'].nunique(),
                                                help="Number of unique chains in the structure",
                                                label_visibility="visible"
                                            )
                                        with col1c:
                                            st.metric(
                                                "Models",
                                                df1['Model'].nunique(),
                                                help="Number of models in the structure",
                                                label_visibility="visible"
                                            )

                                        # Residue selection with improved guidance
                                        st.markdown('<h3 role="heading" aria-level="3">🎯 Select Residues</h3>', unsafe_allow_html=True)
                                        available_residues1 = sorted(df1['Residue_Number'].unique())
                                        st.info(f"Available residues: {min(available_residues1)} to {max(available_residues1)}")
                                        residue_input1 = st.text_input(
                                            "Enter residue numbers",
                                            key="residues1",
                                            help="Type residue numbers separated by commas (e.g., 4,80,90)"
                                        )

                                        selected_residues1 = parse_residue_input(residue_input1, available_residues1)
                                        if selected_residues1:
                                            st.write("🔍 Selected residues:", ", ".join(map(str, selected_residues1)))

                                            # 3D visualization with loading indicator
                                            st.markdown('<h3 role="heading" aria-level="3">🔮 3D View</h3>', unsafe_allow_html=True)
                                            with st.spinner("Loading 3D visualization..."):
                                                viz_html1 = create_enhanced_3d_view(file1_content, selected_residues1, color='blue')
                                                components.html(viz_html1, height=450)

                                            # Data display and export
                                            with st.expander("📋 View Coordinate Data"):
                                                st.dataframe(df1)
                                                csv1 = df1.to_csv(index=False)
                                                st.download_button(
                                                    label="⬇️ Download coordinates as CSV",
                                                    data=csv1,
                                                    file_name=f"{file1.name}_coordinates.csv",
                                                    mime="text/csv"
                                                )
                                    else:
                                        st.error(f"⚠️ {message1}")
                                        logger.error(message1)

                        except Exception as e:
                            logger.error(f"Error processing first file: {str(e)}", exc_info=True)
                            st.error(f"⚠️ Error: {str(e)}")
                            st.info("💡 Tip: Make sure your PDB file is properly formatted and try again.")

                # Process second file with similar improvements
                if file2 is not None:
                    with col2:
                        try:
                            with st.spinner("📊 Processing second structure..."):
                                file2_content = file2.read()
                                if not validate_pdb_file(file2_content):
                                    st.error("⚠️ Invalid PDB file format. Please check your file and try again.")
                                else:
                                    df2, message2 = extract_coordinates(file2_content)
                                    if not df2.empty:
                                        st.success("✅ " + message2)

                                        # Display statistics with ARIA labels
                                        st.markdown('<h3 role="heading" aria-level="3">📊 Structure Info</h3>', unsafe_allow_html=True)
                                        col2a, col2b, col2c = st.columns(3)
                                        with col2a:
                                            st.metric(
                                                "Total Residues",
                                                len(df2),
                                                help="Total number of residues in the structure",
                                                label_visibility="visible"
                                            )
                                        with col2b:
                                            st.metric(
                                                "Chains",
                                                df2['Chain'].nunique(),
                                                help="Number of unique chains in the structure",
                                                label_visibility="visible"
                                            )
                                        with col2c:
                                            st.metric(
                                                "Models",
                                                df2['Model'].nunique(),
                                                help="Number of models in the structure",
                                                label_visibility="visible"
                                            )

                                        # Residue selection
                                        st.markdown('<h3 role="heading" aria-level="3">🎯 Select Residues</h3>', unsafe_allow_html=True)
                                        available_residues2 = sorted(df2['Residue_Number'].unique())
                                        st.info(f"Available residues: {min(available_residues2)} to {max(available_residues2)}")
                                        residue_input2 = st.text_input(
                                            "Enter residue numbers",
                                            key="residues2",
                                            help="Type residue numbers separated by commas (e.g., 3,9,45)"
                                        )

                                        selected_residues2 = parse_residue_input(residue_input2, available_residues2)
                                        if selected_residues2:
                                            st.write("🔍 Selected residues:", ", ".join(map(str, selected_residues2)))

                                            # 3D visualization
                                            st.markdown('<h3 role="heading" aria-level="3">🔮 3D View</h3>', unsafe_allow_html=True)
                                            with st.spinner("Loading 3D visualization..."):
                                                viz_html2 = create_enhanced_3d_view(file2_content, selected_residues2, color='red')
                                                components.html(viz_html2, height=450)

                                            # Data display and export
                                            with st.expander("📋 View Coordinate Data"):
                                                st.dataframe(df2)
                                                csv2 = df2.to_csv(index=False)
                                                st.download_button(
                                                    label="⬇️ Download coordinates as CSV",
                                                    data=csv2,
                                                    file_name=f"{file2.name}_coordinates.csv",
                                                    mime="text/csv"
                                                )
                                    else:
                                        st.error(f"⚠️ {message2}")
                                        logger.error(message2)

                        except Exception as e:
                            logger.error(f"Error processing second file: {str(e)}", exc_info=True)
                            st.error(f"⚠️ Error: {str(e)}")
                            st.info("💡 Tip: Make sure your PDB file is properly formatted and try again.")

                # Compare structures if both have selected residues
                if selected_residues1 and selected_residues2:
                    try:
                        st.markdown("---")
                        st.header("🔄 Structure Comparison")

                        with st.spinner("Analyzing spatial relationships..."):
                            # Calculate and compare
                            rel1 = calculate_spatial_relationships(df1, selected_residues1)
                            rel2 = calculate_spatial_relationships(df2, selected_residues2)
                            diffs = compare_spatial_relationships(rel1, rel2)

                            # Display results in a clean layout
                            st.markdown('<h2 role="heading" aria-level="2">📊 Comparison Results</h2>', unsafe_allow_html=True)

                            # Match status with clear visual indicators
                            match_col1, match_col2 = st.columns(2)

                            with match_col1:
                                st.markdown("### Residue Types")
                                if diffs['identity_match']:
                                    st.success("✅ MATCH: Residue types are identical")
                                else:
                                    st.error("❌ NO MATCH: Different residue types")
                                    st.info("💡 Tip: Ensure you're comparing equivalent residues")

                            with match_col2:
                                st.markdown("### Spatial Arrangement")
                                if diffs['spatial_match']:
                                    st.success("✅ MATCH: Spatial arrangements match")
                                else:
                                    st.error("❌ NO MATCH: Spatial arrangements differ")

                            # Display detailed comparisons in table format
                            st.markdown('<h3 role="heading" aria-level="3">📏 Distance Comparisons</h3>', unsafe_allow_html=True)

                            # Create comparison table data
                            table_data = []
                            for pair1, pair2 in zip(rel1['ordered_pairs'], rel2['ordered_pairs']):
                                key1 = f"{pair1[0]}→{pair1[1]}"
                                key2 = f"{pair2[0]}→{pair2[1]}"
                                dist1 = rel1['distances'][key1]
                                dist2 = rel2['distances'][key2]
                                diff = diffs['distances'][key1]
                                percent = diffs['percent_differences']['distances'][key1]

                                table_data.append({
                                    'Structure 1 Pair': key1,
                                    'Distance 1 (Å)': f"{dist1:.3f}",
                                    'Structure 2 Pair': key2,
                                    'Distance 2 (Å)': f"{dist2:.3f}",
                                    'Difference (Å)': f"{diff:.3f}",
                                    'Difference (%)': f"{percent:.1f}%"
                                })

                            # Convert to DataFrame for better display
                            comparison_df = pd.DataFrame(table_data)
                            st.dataframe(
                                comparison_df,
                                hide_index=True,
                                column_config={
                                    "Structure 1 Pair": st.column_config.TextColumn("Structure 1 Pair", help="Residue pair from first structure"),
                                    "Distance 1 (Å)": st.column_config.TextColumn("Distance 1 (Å)", help="Distance in first structure"),
                                    "Structure 2 Pair": st.column_config.TextColumn("Structure 2 Pair", help="Corresponding residue pair from second structure"),
                                    "Distance 2 (Å)": st.column_config.TextColumn("Distance 2 (Å)", help="Distance in second structure"),
                                    "Difference (Å)": st.column_config.TextColumn("Difference (Å)", help="Absolute difference in distances"),
                                    "Difference (%)": st.column_config.TextColumn("Difference (%)", help="Percentage difference")
                                }
                            )

                            # Show angles section if needed
                            if rel1['angles'] or rel2['angles']:
                                st.markdown('<h3 role="heading" aria-level="3">📐 Angle Comparisons</h3>', unsafe_allow_html=True)
                                acol1, acol2, acol3 = st.columns(3)

                                with acol1:
                                    st.markdown("**Structure 1:**")
                                    for triplet, angle in sorted(rel1['angles'].items()):
                                        st.write(f"{triplet}: {angle:.3f}°")

                                with acol2:
                                    st.markdown("**Structure 2:**")
                                    for triplet, angle in sorted(rel2['angles'].items()):
                                        st.write(f"{triplet}: {angle:.3f}°")

                                with acol3:
                                    st.markdown("**Differences:**")
                                    for i, (triplet, diff) in enumerate(sorted(diffs['angles'].items()), 1):
                                        percent_diff = diffs['percent_differences']['angles'][triplet]
                                        st.write(f"Angle {i}:")
                                        st.write(f"  {diff:.3f}° ({percent_diff:.1f}%)")

                            st.markdown("**Maximum differences:**")
                            st.markdown(f"- Distance: {diffs['max_distance_diff']:.3f} Å")
                            if diffs['angles']:
                                st.markdown(f"- Angle: {diffs['max_angle_diff']:.3f}°")

                            # Calculate and display similarity scores
                            similarity = calculate_similarity_score(diffs)
                            st.markdown('<h3 role="heading" aria-level="3">🎯 Similarity Scores</h3>', unsafe_allow_html=True)
                            score_col1, score_col2, score_col3 = st.columns(3)

                            with score_col1:
                                st.metric(
                                    "Overall Similarity",
                                    f"{similarity['overall_score']}%",
                                    help="Combined score based on distances and angles (60% distance, 40% angle weight)",
                                    label_visibility="visible"
                                )

                            with score_col2:
                                st.metric(
                                    "Distance Similarity",
                                    f"{similarity['distance_score']}%",
                                    help="Score based on distances using exponential decay (characteristic length 3.0 Å)",
                                    label_visibility="visible"
                                )

                            with score_col3:
                                st.metric(
                                    "Angle Similarity",
                                    f"{similarity['angle_score']}%",
                                    help="Score based on angles using exponential decay (characteristic angle 10.0°)",
                                    label_visibility="visible"
                                )

                            # Add residue identity comparison
                            with st.expander("🔍 View Residue Identity Comparison"):
                                st.markdown("### Residue Types")
                                id_col1, id_col2 = st.columns(2)

                                with id_col1:
                                    st.markdown("**Structure 1:**")
                                    for res_num, res_type in sorted(rel1['identities'].items()):
                                        st.write(f"Residue {res_num}: {res_type}")

                                with id_col2:
                                    st.markdown("**Structure 2:**")
                                    for res_num, res_type in sorted(rel2['identities'].items()):
                                        st.write(f"Residue {res_num}: {res_type}")

                    except Exception as e:
                        logger.error(f"Error comparing structures: {str(e)}", exc_info=True)
                        st.error(f"⚠️ Comparison error: {str(e)}")
                        st.info("💡 Tip: Make sure you've selected valid residues for comparison")

            # Flexible residue comparison section
            st.markdown("---")
            st.header("🔄 Automatic Flexible Residue Comparison")
            st.markdown("""
            Compare residues from the first structure with the second structure.
            The tool will automatically find the best matching residues in the second structure
            based on residue type and spatial arrangement.

            **Features:**
            - Automatically finds matching residues with identical amino acid types
            - Supports range input (e.g., '180-200' or '1-5,8,10-12')
            - Shows 3D visualization with interaction highlighting
            - Compares distances and angles between structures
            """)

            if file1 is not None and file2 is not None:
                # Input for first structure residues only
                st.subheader("Select Residues to Match")
                residues_input1 = st.text_input(
                    "Enter residue numbers from first structure",
                    key="flex_residues1",
                    help="Enter residue numbers or ranges (e.g., '1,2,3,4' or '1-4,6,8-10')"
                )

                if st.button("Find Best Matches", key="find_matches"):
                    try:
                        # Parse inputs using the range parser
                        residues1 = parse_residue_range(residues_input1, df1['Residue_Number'].unique())
                        if not residues1:
                            st.error("Please enter valid residue numbers for the first structure")
                            return

                        with st.spinner("Finding best matching residues..."):
                            best_matches = find_best_matching_residues(df1, residues1, df2)

                            if best_matches is None:
                                st.error("No valid matches found with matching residue types")
                            else:
                                # Display results
                                st.success("Best matching residues found!")

                                # Create enhanced comparison table using helper function
                                comparison_data = []
                                for i, (res1, res2) in enumerate(zip(residues1, best_matches['residues'])):
                                    comparison_data.append({
                                        'Position': i + 1,
                                        'Structure 1 Residue': f"{res1} ({df1[df1['Residue_Number'] == res1]['Residue'].iloc[0]})",
                                        'Structure 2 Residue': f"{res2} ({best_matches['types'][res2]})",
                                        'Candidate Options': "Automatically matched"
                                    })

                                st.markdown("### 📊 Best Matching Residues")
                                st.dataframe(
                                    pd.DataFrame(comparison_data),
                                    hide_index=True
                                )

                                # Show detailed distance comparison
                                try:
                                    st.markdown("### 📏 Distance Comparison")
                                    st.info("This table shows the distances between pairs of residues in both structures and their differences")

                                    distance_comparison = create_distance_comparison_table(
                                        best_matches['rel1'],  # Use stored rel1 from best_matches
                                        best_matches['relationships'],
                                        best_matches['differences']
                                    )
                                    st.dataframe(
                                        distance_comparison,
                                        hide_index=True,
                                        use_container_width=True
                                    )
                                except Exception as e:
                                    st.error(f"Error displaying distance comparison: {str(e)}")
                                    logger.error(f"Distance comparison error: {str(e)}", exc_info=True)

                                # Display similarity scores
                                st.markdown("### 🎯 Similarity Scores")
                                col1, col2, col3 = st.columns(3)

                                with col1:
                                    st.metric(
                                        "Overall Similarity",
                                        f"{best_matches['similarity']['overall_score']:.1f}%",
                                        delta="Match found" if best_matches['similarity']['overall_score'] > 80 else None,
                                        help="Combined score based on distances and angles"
                                    )

                                with col2:
                                    st.metric(
                                        "Distance Similarity",
                                        f"{best_matches['similarity']['distance_score']:.1f}%",
                                        help="Score based on spatial distances"
                                    )

                                with col3:
                                    st.metric(
                                        "Angle Similarity",
                                        f"{best_matches['similarity']['angle_score']:.1f}%",
                                        help="Score based on angular relationships"
                                    )

                                # Show enhanced 3D visualization of the match
                                st.markdown("### 🔮 3D Visualization")
                                st.info("""
                                - Blue: Structure 1 residues
                                - Red: Structure 2 matching residues
                                - Dashed lines: Inter-residue distances
                                - Spheres: Selected residues
                                """)

                                col1, col2 = st.columns(2)

                                with col1:
                                    st.markdown("**Structure 1 Selected Residues**")
                                    try:
                                        viz_html1 = create_enhanced_3d_view(
                                            file1.read(),
                                            residues1,
                                            color='blue',
                                            highlight_interactions=True
                                        )
                                        components.html(viz_html1, height=450)
                                    except Exception as e:
                                        st.error(f"Error generating 3D view for structure 1: {str(e)}")
                                        logger.error(f"3D visualization error (structure 1): {str(e)}", exc_info=True)

                                        st.markdown("**Structure 2 Best Matching Residues**")
                                        try:
                                            viz_html2 = create_enhanced_3d_view(
                                                file2.read(),
                                                best_matches['residues'],
                                                color='red',
                                                highlight_interactions=True
                                            )
                                            components.html(viz_html2, height=450)
                                        except Exception as e:
                                            st.error(f"Error generating 3D view for structure 2: {str(e)}")
                                            logger.error(f"3D visualization error (structure 2): {str(e)}", exc_info=True)

                    except Exception as e:
                        st.error(f"Error during comparison: {str(e)}")
                        st.info("Please check your input format and try again")
                        logger.error(f"Flexible comparison error: {str(e)}", exc_info=True)

        with tab3:
            # Batch comparison interface
            st.markdown("""
            # 🔄 Batch Structure Comparison
            Compare multiple protein structures against a reference structure.

            ## How it works:
            1. Upload a reference structure and select residues of interest
            2. Upload multiple target structures for comparison
            3. The tool will automatically find matching residues in each target structure
            """)

            # Reference structure section
            st.header("📌 Reference Structure")
            reference_file = st.file_uploader(
                "Upload reference PDB file",
                type=['pdb'],
                key="ref_file",
                help="Upload the reference PDB file to compare against"
            )

            if reference_file is not None:
                try:
                    with st.spinner("Processing reference structure..."):
                        ref_content = reference_file.read()
                        if not validate_pdb_file(ref_content):
                            st.error("⚠️ Invalid reference PDB file format")
                        else:
                            ref_df, ref_message = extract_coordinates(ref_content)
                            if not ref_df.empty:
                                st.success("✅ Reference structure loaded")

                                # Reference structure residue selection
                                available_residues = sorted(ref_df['Residue_Number'].unique())
                                st.info(f"Available residues: {min(available_residues)} to {max(available_residues)}")
                                residue_input = st.text_input(
                                    "Enter reference residue numbers or ranges",
                                    key="ref_residues",
                                    help="Example: '180-200' or '1,2,3' or '1-5,8,10-12'"
                                )

                                ref_residues = None
                                if residue_input:
                                    try:
                                        ref_residues = parse_residue_range(residue_input, available_residues)
                                        st.write("🔍 Selected residues:", ", ".join(map(str, ref_residues)))

                                        # Show reference structure visualization
                                        st.markdown("### 🔮 Reference Structure View")
                                        with st.spinner("Loading 3D visualization..."):
                                            viz_html = create_enhanced_3d_view(ref_content, ref_residues, color='blue')
                                            components.html(viz_html, height=400)

                                        # Target structures section
                                        st.header("🎯 Target Structures")
                                        target_files = st.file_uploader(
                                            "Upload target PDB files",
                                            type=['pdb'],
                                            accept_multiple_files=True,
                                            key="target_files",
                                            help="Upload one or more PDB files to compare with the reference"
                                        )

                                        if target_files:
                                            if st.button("Start Batch Comparison"):
                                                # Process target structures
                                                target_dfs = []
                                                for target_file in target_files:
                                                    try:
                                                        target_content = target_file.read()
                                                        if validate_pdb_file(target_content):
                                                            target_df, _ = extract_coordinates(target_content)
                                                            if not target_df.empty:
                                                                target_dfs.append((target_file.name, target_df))
                                                    except Exception as e:
                                                        st.error(f"Error processing {target_file.name}: {str(e)}")

                                                if target_dfs:
                                                    # Perform batch comparison
                                                    batch_results = batch_find_matching_residues(ref_df, ref_residues, target_dfs)

                                                    # Display results for each target
                                                    st.markdown("## 📊 Comparison Results")
                                                    for target_name, matches in batch_results.items():
                                                        with st.expander(f"Results for {target_name}"):
                                                            if matches:
                                                                st.success("✅ Matching residues found!")

                                                                # Show similarity scores
                                                                col1, col2, col3 = st.columns(3)
                                                                with col1:
                                                                    st.metric(
                                                                        "Overall Similarity",
                                                                        f"{matches['similarity']['overall_score']:.1f}%",
                                                                        delta="Match found" if matches['similarity']['overall_score'] > 80 else None
                                                                    )
                                                                with col2:
                                                                    st.metric(
                                                                        "Distance Similarity",
                                                                        f"{matches['similarity']['distance_score']:.1f}%"
                                                                    )
                                                                with col3:
                                                                    st.metric(
                                                                        "Angle Similarity",
                                                                        f"{matches['similarity']['angle_score']:.1f}%"
                                                                    )

                                                                # Show matched residues
                                                                st.markdown("### Matched Residues")
                                                                matching_data = []
                                                                for ref_res, target_res in zip(ref_residues, matches['residues']):
                                                                    matching_data.append({
                                                                        'Reference Residue': f"{ref_res} ({ref_df[ref_df['Residue_Number'] == ref_res]['Residue'].iloc[0]})",
                                                                        'Target Residue': f"{target_res} ({matches['types'][target_res]})"
                                                                    })
                                                                st.dataframe(pd.DataFrame(matching_data))

                                                                # Show distance comparison
                                                                st.markdown("### Distance Comparison")
                                                                distance_comparison = create_distance_comparison_table(
                                                                    matches['rel1'],
                                                                    matches['relationships'],
                                                                    matches['differences']
                                                                )
                                                                st.dataframe(distance_comparison, use_container_width=True)

                                                                # 3D visualization
                                                                st.markdown("### 3D Visualization")
                                                                target_file.seek(0)  # Reset file pointer
                                                                target_content = target_file.read()
                                                                col1, col2 = st.columns(2)
                                                                with col1:
                                                                    st.markdown("**Reference Structure**")
                                                                    viz_ref = create_enhanced_3d_view(ref_content, ref_residues, color='blue')
                                                                    components.html(viz_ref, height=400)
                                                                with col2:
                                                                    st.markdown("**Target Structure**")
                                                                    viz_target = create_enhanced_3d_view(target_content, matches['residues'], color='red')
                                                                    components.html(viz_target, height=400)
                                                            else:
                                                                st.error("❌ No valid matches found")

                                    except Exception as e:
                                        st.error(f"Error parsing residue input: {str(e)}")
                            else:
                                st.error(f"⚠️ {ref_message}")

                except Exception as e:
                    st.error(f"⚠️ Error processing reference structure: {str(e)}")

    except Exception as e:
        logger.error(f"Critical error in main: {str(e)}", exc_info=True)
        st.error(f"⚠️ An unexpected error occurred: {str(e)}")
        st.info("💡 If the error persists, please check your input data and try again")

if __name__ == "__main__":
    main()