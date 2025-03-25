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
    parse_residue_range,
    batch_find_matching_residues
)

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
    handlers=[
        logging.StreamHandler(sys.stdout),
        logging.FileHandler('app.log')
    ]
)
logger = logging.getLogger(__name__)

def process_uploaded_file(uploaded_file, file_label="Structure"):
    """Process an uploaded PDB file with improved error handling."""
    try:
        if uploaded_file is None:
            return None, None, f"No {file_label} file uploaded"

        # Read file content
        st.write(f"Processing {file_label}...")
        file_content = uploaded_file.getvalue()
        if not file_content:
            return None, None, f"Empty file content for {file_label}"

        # Validate file format
        if not validate_pdb_file(file_content):
            return None, None, f"Invalid PDB file format for {file_label}"

        # Extract coordinates
        df, message = extract_coordinates(file_content)
        if df.empty:
            return None, None, f"Failed to extract coordinates from {file_label}: {message}"

        return df, file_content, f"Successfully processed {file_label}"

    except Exception as e:
        logger.error(f"Error processing {file_label}: {str(e)}", exc_info=True)
        return None, None, f"Error processing {file_label}: {str(e)}"

def prepare_comparison_tables_for_download(batch_results):
    """Prepares comparison tables for download."""
    all_comparison_data = []
    for target_name, matches in batch_results.items():
        comparison_data = {
            "Target Structure": target_name,
            "Overall Similarity": matches['similarity']['overall_score'],
            "Distance Similarity": matches['similarity']['distance_score'],
            "Angle Similarity": matches['similarity']['angle_score'],
            "Residue Comparison": matches['comparison_table'].to_csv(index=False),
            "Distance Comparison": matches['distance_table'].to_csv(index=False)
        }
        all_comparison_data.append(comparison_data)
    return pd.DataFrame(all_comparison_data).to_csv(index=False)

def main():
    try:
        # Set page config
        st.set_page_config(
            page_title="PDB Coordinate Extractor",
            page_icon="🧬",
            layout="wide"
        )

        # Application header
        st.title("🧬 PDB Coordinate Extractor")
        st.info("""
        This tool helps you analyze protein structures and find matching residues.
        1. Upload PDB files
        2. Select residues of interest
        3. View 3D visualizations and comparisons
        """)

        # Add tabs
        tab1, tab2, tab3 = st.tabs([
            "Single Structure Analysis", 
            "Pairwise Comparison", 
            "Batch Comparison"
        ])

        with tab1:
            st.header("📊 Single Structure Analysis")

            # Clear file upload instructions
            st.write("Upload a PDB file to analyze its structure")
            uploaded_file = st.file_uploader(
                "Choose a PDB file",
                type=['pdb'],
                key="single_file",
                help="Select a PDB format file from your computer"
            )

            if uploaded_file:
                df, file_content, message = process_uploaded_file(uploaded_file)

                if df is not None:
                    st.success(message)

                    # Display structure info
                    col1, col2, col3 = st.columns(3)
                    with col1:
                        st.metric("Total Residues", len(df))
                    with col2:
                        st.metric("Chains", df['Chain'].nunique())
                    with col3:
                        st.metric("Models", df['Model'].nunique())

                    # Residue selection
                    available_residues = sorted(df['Residue_Number'].unique())
                    st.info(f"Available residues: {min(available_residues)} to {max(available_residues)}")

                    residue_input = st.text_input(
                        "Enter residue numbers",
                        help="Enter numbers separated by commas (e.g., 1,2,3) or ranges (e.g., 1-10)"
                    )

                    if residue_input:
                        try:
                            selected_residues = parse_residue_range(residue_input, available_residues)
                            if selected_residues:
                                st.success(f"Selected residues: {', '.join(map(str, selected_residues))}")

                                # Create 3D visualization
                                st.subheader("3D Visualization")
                                with st.spinner("Loading 3D view..."):
                                    viz_html = create_enhanced_3d_view(
                                        file_content,
                                        selected_residues,
                                        color='blue'
                                    )
                                    components.html(viz_html, height=400)

                                # Show data
                                with st.expander("View Data"):
                                    st.dataframe(df)
                                    csv = df.to_csv(index=False)
                                    st.download_button(
                                        "Download CSV",
                                        csv,
                                        "structure_data.csv",
                                        "text/csv"
                                    )
                            else:
                                st.error("No valid residues selected")
                        except Exception as e:
                            st.error(f"Error processing residue selection: {str(e)}")
                else:
                    st.error(message)

        with tab2:
            st.header("🔄 Pairwise Structure Comparison")
            col1, col2 = st.columns(2)

            with col1:
                st.write("Upload first structure")
                file1 = st.file_uploader(
                    "Choose first PDB file",
                    type=['pdb'],
                    key="first_file"
                )

            with col2:
                st.write("Upload second structure")
                file2 = st.file_uploader(
                    "Choose second PDB file",
                    type=['pdb'],
                    key="second_file"
                )

            if file1 and file2:
                df1, content1, msg1 = process_uploaded_file(file1, "First structure")
                df2, content2, msg2 = process_uploaded_file(file2, "Second structure")

                if df1 is not None and df2 is not None:
                    st.success("Both structures loaded successfully")

                    # Get residue inputs
                    col1, col2 = st.columns(2)
                    with col1:
                        available_res1 = sorted(df1['Residue_Number'].unique())
                        st.info(f"Available residues: {min(available_res1)} to {max(available_res1)}")
                        input1 = st.text_input("Enter residues for first structure")

                    with col2:
                        available_res2 = sorted(df2['Residue_Number'].unique())
                        st.info(f"Available residues: {min(available_res2)} to {max(available_res2)}")
                        input2 = st.text_input("Enter residues for second structure")

                    if input1 and input2:
                        try:
                            residues1 = parse_residue_range(input1, available_res1)
                            residues2 = parse_residue_range(input2, available_res2)

                            if residues1 and residues2:
                                # Calculate relationships
                                rel1 = calculate_spatial_relationships(df1, residues1)
                                rel2 = calculate_spatial_relationships(df2, residues2)
                                diffs = compare_spatial_relationships(rel1, rel2)
                                similarity = calculate_similarity_score(diffs)

                                # Show results
                                st.header("Comparison Results")
                                col1, col2, col3 = st.columns(3)
                                with col1:
                                    st.metric("Overall Similarity", f"{similarity['overall_score']}%")
                                with col2:
                                    st.metric("Distance Similarity", f"{similarity['distance_score']}%")
                                with col3:
                                    st.metric("Angle Similarity", f"{similarity['angle_score']}%")

                                # Show 3D views
                                col1, col2 = st.columns(2)
                                with col1:
                                    st.subheader("Structure 1")
                                    viz1 = create_enhanced_3d_view(content1, residues1, color='blue')
                                    components.html(viz1, height=400)

                                with col2:
                                    st.subheader("Structure 2")
                                    viz2 = create_enhanced_3d_view(content2, residues2, color='red')
                                    components.html(viz2, height=400)

                        except Exception as e:
                            st.error(f"Error during comparison: {str(e)}")
                else:
                    if df1 is None:
                        st.error(msg1)
                    if df2 is None:
                        st.error(msg2)

        with tab3:
            st.header("📊 Batch Structure Comparison")
            st.info("""
            Compare multiple structures against a reference structure:
            1. Upload a reference structure and select residues
            2. Upload multiple target structures
            3. The tool will find matching residues in each target
            """)

            # Reference structure upload
            reference_file = st.file_uploader(
                "Upload reference PDB file",
                type=['pdb'],
                key="ref_file",
                help="Upload the reference PDB file to compare against"
            )

            if reference_file:
                df, content, message = process_uploaded_file(reference_file, "Reference structure")

                if df is not None:
                    st.success(message)

                    # Reference structure residue selection
                    available_residues = sorted(df['Residue_Number'].unique())
                    st.info(f"Available residues: {min(available_residues)} to {max(available_residues)}")
                    residue_input = st.text_input(
                        "Enter reference residue numbers",
                        help="Example: '180-200' or '1,2,3' or '1-5,8,10-12'"
                    )

                    if residue_input:
                        try:
                            ref_residues = parse_residue_range(residue_input, available_residues)
                            if ref_residues:
                                st.success(f"Selected residues: {', '.join(map(str, ref_residues))}")

                                # Show reference structure visualization
                                st.markdown("### 🔮 Reference Structure View")
                                with st.spinner("Loading 3D visualization..."):
                                    viz_html = create_enhanced_3d_view(content, ref_residues, color='blue')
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

                                if target_files and st.button("Start Batch Comparison"):
                                    progress_text = "Processing target structures..."
                                    my_bar = st.progress(0)

                                    # Process target structures
                                    target_dfs = []
                                    target_contents = {}  # Cache file contents for visualization

                                    for idx, target_file in enumerate(target_files):
                                        with st.spinner(f"Processing {target_file.name}..."):
                                            target_content = target_file.getvalue()
                                            target_df, target_msg = extract_coordinates(target_content)

                                            if target_df is not None and not target_df.empty:
                                                target_dfs.append((target_file.name, target_df))
                                                target_contents[target_file.name] = target_content
                                                st.success(f"✓ Processed {target_file.name}")
                                            else:
                                                st.warning(f"⚠️ Skipping {target_file.name}: {target_msg}")

                                        my_bar.progress((idx + 1) / len(target_files))

                                    if target_dfs:
                                        # Perform batch comparison
                                        with st.spinner("Comparing structures..."):
                                            st.info("""
                                            Finding the most similar matches based on:
                                            - Residue type matching
                                            - Spatial arrangement similarity
                                            - Distance and angle relationships

                                            Results will be sorted by overall similarity score.
                                            """)

                                            progress_bar = st.progress(0)
                                            status_text = st.empty()

                                            total_files = len(target_dfs)
                                            for idx, (target_name, target_df) in enumerate(target_dfs):
                                                status_text.text(f"Processing {target_name}...")
                                                progress_bar.progress((idx + 1) / total_files)

                                            batch_results = batch_find_matching_residues(df, ref_residues, target_dfs)
                                            progress_bar.empty()
                                            status_text.empty()

                                            if batch_results:
                                                st.success("✅ Batch comparison completed!")

                                                # Add download button for all comparison tables
                                                comparison_data = prepare_comparison_tables_for_download(batch_results)
                                                st.download_button(
                                                    label="⬇️ Download All Comparison Tables",
                                                    data=comparison_data,
                                                    file_name="batch_comparison_results.csv",
                                                    mime="text/csv",
                                                    help="Download detailed comparison tables for all processed structures"
                                                )

                                                # Sort results by similarity score
                                                sorted_results = sorted(
                                                    batch_results.items(),
                                                    key=lambda x: x[1]['similarity']['overall_score'],
                                                    reverse=True
                                                )

                                                # Display results for each target
                                                for target_name, matches in sorted_results:
                                                    with st.expander(f"Results for {target_name} (Similarity: {matches['similarity']['overall_score']:.1f}%)"):
                                                        # Show similarity scores
                                                        col1, col2, col3 = st.columns(3)
                                                        with col1:
                                                            st.metric(
                                                                "Overall Similarity",
                                                                f"{matches['similarity']['overall_score']:.1f}%",
                                                                delta="Best match" if matches == sorted_results[0][1] else None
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

                                                        # Individual structure download buttons
                                                        col1, col2 = st.columns(2)
                                                        with col1:
                                                            st.download_button(
                                                                label=f"Download Residue Comparison - {target_name}",
                                                                data=matches['comparison_table'].to_csv(index=False),
                                                                file_name=f"{target_name}_residue_comparison.csv",
                                                                mime="text/csv"
                                                            )
                                                        with col2:
                                                            st.download_button(
                                                                label=f"Download Distance Comparison - {target_name}",
                                                                data=matches['distance_table'].to_csv(index=False),
                                                                file_name=f"{target_name}_distance_comparison.csv",
                                                                mime="text/csv"
                                                            )

                                                        # Show distance details
                                                        st.markdown("### Distance Details")
                                                        max_dist_diff = matches['differences']['max_distance_diff']
                                                        st.info(f"Maximum distance difference: {max_dist_diff:.2f} Å")

                                                        # Show matched residues
                                                        st.markdown("### Matched Residues")
                                                        st.dataframe(matches['comparison_table'])

                                                        # Show distance comparison
                                                        st.markdown("### Distance Comparison")
                                                        st.dataframe(matches['distance_table'])

                                                        # Show 3D visualization comparison
                                                        st.markdown("### 3D Visualization")
                                                        col1, col2 = st.columns(2)
                                                        with col1:
                                                            st.markdown("**Reference Structure**")
                                                            viz_ref = create_enhanced_3d_view(content, ref_residues, color='blue')
                                                            components.html(viz_ref, height=400)
                                                        with col2:
                                                            st.markdown("**Target Structure**")
                                                            target_content = target_contents.get(target_name)
                                                            if target_content:
                                                                viz_target = create_enhanced_3d_view(
                                                                    target_content,
                                                                    matches['residues'],
                                                                    color='red'
                                                                )
                                                                components.html(viz_target, height=400)
                                                            else:
                                                                st.error("Could not load 3D visualization for target structure")
                                            else:
                                                st.error("❌ Could not process any structures")
                                                st.info("""
                                                💡 Troubleshooting tips:
                                                1. Check if the reference residues exist in target structures
                                                2. Verify that residue types match between structures
                                                3. Ensure the PDB files contain valid coordinate data
                                                """)
                                    else:
                                        st.error("No valid target structures to compare")
                                        st.info("Please ensure your PDB files are in the correct format")

                        except Exception as e:
                            st.error(f"Error during batch comparison: {str(e)}")
                else:
                    st.error(message)

    except Exception as e:
        logger.error(f"Application error: {str(e)}", exc_info=True)
        st.error(f"An unexpected error occurred: {str(e)}")

if __name__ == "__main__":
    main()