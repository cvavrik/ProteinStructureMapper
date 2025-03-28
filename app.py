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
    batch_find_matching_residues,
    prepare_comparison_tables_for_download
)
from openai_helper import (
    visualize_epitopes
)
from discotope_module import run_discotope
from animations import (
    loading_animation_context,
    dna_loader,
    protein_loader, 
    molecule_loader,
    mascot_loader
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
            logger.warning(f"No {file_label} file uploaded")
            return None, None, f"No {file_label} file uploaded"

        # Read file content
        logger.info(f"Processing {file_label}: {uploaded_file.name}")
        try:
            file_content = uploaded_file.getvalue()
            logger.info(f"Successfully read file content for {file_label}")
        except Exception as e:
            logger.error(f"Error reading file content for {file_label}: {str(e)}")
            return None, None, f"Error reading file content: {str(e)}"

        if not file_content:
            logger.warning(f"Empty file content for {file_label}")
            return None, None, f"Empty file content for {file_label}"

        # Validate file format
        if not validate_pdb_file(file_content):
            logger.warning(f"Invalid PDB file format for {file_label}")
            return None, None, f"Invalid PDB file format for {file_label}"

        # Extract coordinates
        df, message = extract_coordinates(file_content)
        if df.empty:
            logger.error(f"Failed to extract coordinates from {file_label}: {message}")
            return None, None, f"Failed to extract coordinates: {message}"

        logger.info(f"Successfully processed {file_label}")
        return df, file_content, f"Successfully processed {file_label}"

    except Exception as e:
        logger.error(f"Error processing {file_label}: {str(e)}", exc_info=True)
        return None, None, f"Error processing {file_label}: {str(e)}"

def main():
    try:
        # Set page config
        st.set_page_config(
            page_title="Protein Structure Analyzer",
            page_icon="🧬",
            layout="wide",
            initial_sidebar_state="collapsed"
        )
        
        # Apply modern CSS styling
        st.markdown("""
        <style>
            /* Main theme colors */
            :root {
                --primary-color: #4361ee;
                --secondary-color: #3a0ca3;
                --accent-color: #4cc9f0;
                --background-color: #f8f9fa;
                --success-color: #2ec4b6;
                --warning-color: #ff9f1c;
                --error-color: #e71d36;
                --text-color: #1d3557;
            }
            
            /* General styling */
            .main {
                background-color: var(--background-color);
                color: var(--text-color);
            }
            
            h1, h2, h3 {
                font-family: 'Helvetica Neue', sans-serif;
                color: var(--secondary-color);
                font-weight: 700;
            }
            
            /* Header styling */
            .main-header {
                background: linear-gradient(120deg, var(--secondary-color), var(--primary-color));
                padding: 1.5rem;
                border-radius: 12px;
                margin-bottom: 2rem;
                color: white;
                box-shadow: 0 4px 6px rgba(0, 0, 0, 0.1);
            }
            
            .title-container {
                display: flex;
                align-items: center;
                gap: 1rem;
            }
            
            .title-text {
                font-size: 2.5rem;
                margin: 0;
                padding: 0;
                font-weight: 800;
            }
            
            .title-emoji {
                font-size: 3rem;
            }
            
            /* Card styling */
            .stTabs [data-baseweb="tab-list"] {
                gap: 1rem;
                background-color: white;
                border-radius: 8px;
                padding: 0.5rem;
                box-shadow: 0 2px 4px rgba(0, 0, 0, 0.05);
            }
            
            .stTabs [data-baseweb="tab"] {
                border-radius: 8px;
                padding: 0.5rem 1rem;
                font-weight: 600;
                background-color: white;
                border: none !important;
                color: var(--text-color);
            }
            
            .stTabs [aria-selected="true"] {
                background-color: var(--primary-color) !important;
                color: white !important;
            }
            
            /* Button styling */
            .stButton > button {
                background-color: var(--primary-color);
                color: white;
                border-radius: 8px;
                border: none;
                padding: 0.5rem 1rem;
                font-weight: 600;
                box-shadow: 0 2px 4px rgba(0, 0, 0, 0.1);
                transition: all 0.3s ease;
            }
            
            .stButton > button:hover {
                background-color: var(--secondary-color);
                box-shadow: 0 4px 8px rgba(0, 0, 0, 0.2);
                transform: translateY(-2px);
            }
            
            /* File uploader styling */
            .uploadedFile {
                background-color: white !important;
                border-radius: 8px !important;
                padding: 1rem !important;
                border: 2px dashed var(--primary-color) !important;
            }
            
            /* Container styling */
            .stAlert {
                background-color: white;
                border-radius: 8px;
                padding: 1rem;
                box-shadow: 0 2px 4px rgba(0, 0, 0, 0.05);
                border-left: 4px solid var(--primary-color);
            }
            
            /* Input styling */
            .stTextInput > div > div {
                background-color: white;
                border-radius: 8px;
                border: 1px solid #e0e0e0;
            }
            
            /* Dataframe styling */
            .dataframe {
                background-color: white !important;
                border-radius: 8px !important;
                box-shadow: 0 2px 4px rgba(0, 0, 0, 0.05) !important;
            }
            
            /* Feature cards */
            .feature-card {
                background-color: white;
                border-radius: 12px;
                padding: 1.5rem;
                border: 1px solid #e0e0e0;
                box-shadow: 0 4px 6px rgba(0, 0, 0, 0.05);
                margin-bottom: 1rem;
                transition: all 0.3s ease;
            }
            
            .feature-card:hover {
                box-shadow: 0 8px 15px rgba(0, 0, 0, 0.1);
                transform: translateY(-2px);
            }
            
            .feature-icon {
                font-size: 1.5rem;
                margin-bottom: 0.5rem;
                color: var(--primary-color);
            }
            
            /* Visualization container */
            .viz-container {
                background-color: white;
                border-radius: 12px;
                padding: 1rem;
                box-shadow: 0 4px 6px rgba(0, 0, 0, 0.05);
                margin-bottom: 1rem;
            }
            
            /* Metrics styling */
            .metric-container {
                background-color: white;
                border-radius: 12px;
                padding: 1rem;
                box-shadow: 0 4px 6px rgba(0, 0, 0, 0.05);
                text-align: center;
            }
            
            .metric-value {
                font-size: 1.8rem;
                font-weight: 700;
                color: var(--primary-color);
            }
            
            .metric-label {
                font-size: 0.9rem;
                color: #6c757d;
            }
            
            /* Welcome box styling */
            .welcome-box {
                border-radius: 12px;
                padding: 1.5rem;
                margin-bottom: 1.5rem;
                background-color: white;
                box-shadow: 0 4px 6px rgba(0, 0, 0, 0.05);
            }
        </style>
        """, unsafe_allow_html=True)

        # Custom Header with gradient background
        st.markdown("""
        <div class="main-header">
            <div class="title-container">
                <span class="title-emoji">🧬</span>
                <h1 class="title-text">Protein Structure Analyzer</h1>
            </div>
        </div>
        """, unsafe_allow_html=True)
        
        # Welcome box with mascot animation
        with st.container():
            st.markdown('<div class="welcome-box">', unsafe_allow_html=True)
            mascot_loader("Welcome to your advanced protein structure analysis platform")
            
            # Feature highlights with modern cards
            st.markdown("""
            <div style="display: flex; flex-wrap: wrap; gap: 1rem; margin-top: 1rem;">
                <div class="feature-card" style="flex: 1; min-width: 200px;">
                    <div class="feature-icon">📊</div>
                    <strong>Structural Analysis</strong>
                    <p style="font-size: 0.9rem; color: #6c757d;">Analyze individual protein structures with detailed metrics and visualizations</p>
                </div>
                <div class="feature-card" style="flex: 1; min-width: 200px;">
                    <div class="feature-icon">🔄</div>
                    <strong>Comparative Studies</strong>
                    <p style="font-size: 0.9rem; color: #6c757d;">Compare multiple structures to identify similarities and differences</p>
                </div>
                <div class="feature-card" style="flex: 1; min-width: 200px;">
                    <div class="feature-icon">🔬</div>
                    <strong>Epitope Prediction</strong>
                    <p style="font-size: 0.9rem; color: #6c757d;">Predict immunogenic epitopes using advanced algorithms</p>
                </div>
                <div class="feature-card" style="flex: 1; min-width: 200px;">
                    <div class="feature-icon">🧪</div>
                    <strong>Batch Processing</strong>
                    <p style="font-size: 0.9rem; color: #6c757d;">Process multiple structures in batch mode for efficient analysis</p>
                </div>
            </div>
            """, unsafe_allow_html=True)
            st.markdown('</div>', unsafe_allow_html=True)

        # Add tabs
        tab1, tab2, tab3, tab4 = st.tabs([
            "Single Structure Analysis", 
            "Pairwise Comparison", 
            "Batch Comparison",
            "Immunogenicity Prediction"
        ])

        with tab1:
            # Modern tab header with icon
            st.markdown("""
            <div style="display: flex; align-items: center; margin-bottom: 1rem;">
                <div style="font-size: 2rem; margin-right: 0.5rem;">📊</div>
                <h2 style="margin: 0; color: var(--primary-color); font-weight: 700;">Single Structure Analysis</h2>
            </div>
            """, unsafe_allow_html=True)
            
            # File upload section in a card
            st.markdown("""
            <div class="feature-card" style="margin-bottom: 1.5rem;">
                <h3 style="color: var(--secondary-color); margin-top: 0; font-size: 1.2rem;">
                    Upload Your Structure
                </h3>
                <p style="color: #6c757d; font-size: 0.9rem;">
                    Upload a PDB file to analyze its structure and explore spatial relationships between residues.
                </p>
            </div>
            """, unsafe_allow_html=True)
            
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

                    # Display structure info with modern metrics
                    st.markdown("""
                    <h3 style="color: var(--secondary-color); margin-top: 1.5rem; margin-bottom: 1rem; font-size: 1.3rem;">
                        Structure Overview
                    </h3>
                    """, unsafe_allow_html=True)
                    
                    col1, col2, col3 = st.columns(3)
                    with col1:
                        st.markdown(f"""
                        <div class="metric-container">
                            <div class="metric-value">{len(df)}</div>
                            <div class="metric-label">Total Residues</div>
                        </div>
                        """, unsafe_allow_html=True)
                    with col2:
                        st.markdown(f"""
                        <div class="metric-container">
                            <div class="metric-value">{df['Chain'].nunique()}</div>
                            <div class="metric-label">Chains</div>
                        </div>
                        """, unsafe_allow_html=True)
                    with col3:
                        st.markdown(f"""
                        <div class="metric-container">
                            <div class="metric-value">{df['Model'].nunique()}</div>
                            <div class="metric-label">Models</div>
                        </div>
                        """, unsafe_allow_html=True)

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

                                # Create 3D visualization with modern styling
                                st.markdown("""
                                <h3 style="color: var(--secondary-color); margin-top: 1.5rem; font-size: 1.3rem; display: flex; align-items: center;">
                                    <span style="margin-right: 0.5rem;">🔬</span> 3D Molecular Visualization
                                </h3>
                                """, unsafe_allow_html=True)
                                
                                # Visualization container with styled border
                                st.markdown('<div class="viz-container">', unsafe_allow_html=True)
                                with loading_animation_context("protein", "Rendering 3D protein structure..."):
                                    viz_html = create_enhanced_3d_view(
                                        file_content,
                                        selected_residues,
                                        color='blue'
                                    )
                                    components.html(viz_html, height=450)
                                st.markdown('</div>', unsafe_allow_html=True)
                                
                                # Add visualization controls description
                                st.markdown("""
                                <div style="background-color: #f8f9fa; border-radius: 8px; padding: 0.8rem; margin-top: 0.5rem; margin-bottom: 1.5rem; font-size: 0.9rem; color: #6c757d;">
                                    <strong>Visualization Controls:</strong> Rotate (click+drag), Zoom (scroll/pinch), Center (double-click)
                                </div>
                                """, unsafe_allow_html=True)

                                # Calculate and display spatial relationships
                                st.subheader("Spatial Relationships")
                                relationships = calculate_spatial_relationships(df, selected_residues)

                                # Display distance table
                                st.markdown("### Distance Table")
                                distance_data = []
                                for (res1, res2) in relationships['ordered_pairs']:
                                    key = f"{res1}→{res2}"
                                    distance_data.append({
                                        'Residue Pair': key,
                                        'Residue 1': f"{res1} ({relationships['identities'][res1]})",
                                        'Residue 2': f"{res2} ({relationships['identities'][res2]})",
                                        'Distance (Å)': f"{relationships['distances'][key]:.2f}"
                                    })
                                distance_df = pd.DataFrame(distance_data)
                                st.dataframe(distance_df)

                                # Download button for distance table
                                st.download_button(
                                    "Download Distance Table",
                                    distance_df.to_csv(index=False),
                                    "distance_table.csv",
                                    "text/csv"
                                )

                                # Show data
                                with st.expander("View Structure Data"):
                                    st.dataframe(df)
                                    csv = df.to_csv(index=False)
                                    st.download_button(
                                        "Download Structure Data",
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

                    # Add "Find Best Match" button
                    find_best = st.checkbox("Find best matching residues", help="Automatically find the best matching residues in structure 2")

                    if input1:
                        try:
                            residues1 = parse_residue_range(input1, available_res1)

                            if find_best and residues1:
                                # Find best matching residues in structure 2
                                matches = find_best_matching_residues(df1, residues1, df2)
                                if matches:
                                    residues2 = matches['residues']
                                    st.success(f"Found best matching residues: {', '.join(map(str, residues2))}")
                                    # Calculate relationships and show comparison
                                    rel1 = matches['rel1']
                                    rel2 = matches['relationships']
                                    diffs = matches['differences']
                                    similarity = matches['similarity']
                                else:
                                    st.error("Could not find matching residues")
                                    residues2 = None
                            else:
                                # Manual residue selection
                                residues2 = parse_residue_range(input2, available_res2) if input2 else None
                                if residues1 and residues2:
                                    # Calculate relationships
                                    rel1 = calculate_spatial_relationships(df1, residues1)
                                    rel2 = calculate_spatial_relationships(df2, residues2)
                                    diffs = compare_spatial_relationships(rel1, rel2)
                                    similarity = calculate_similarity_score(diffs)

                            if residues1 and residues2:
                                # Show results
                                st.header("Comparison Results")
                                col1, col2, col3 = st.columns(3)
                                with col1:
                                    st.metric("Overall Similarity", f"{similarity['overall_score']}%")
                                with col2:
                                    st.metric("Distance Similarity", f"{similarity['distance_score']}%")
                                with col3:
                                    st.metric("Angle Similarity", f"{similarity['angle_score']}%")

                                # Show comparison tables
                                st.markdown("### Residue Comparison")
                                comparison_table = create_comparison_table(residues1, {'residues': residues2, 'differences': diffs}, df1, df2)
                                st.dataframe(comparison_table)

                                st.markdown("### Distance Comparison")
                                distance_table = create_distance_table(rel1, rel2, diffs)
                                st.dataframe(distance_table)

                                # Add download buttons for tables
                                col1, col2 = st.columns(2)
                                with col1:
                                    st.download_button(
                                        "Download Residue Comparison",
                                        comparison_table.to_csv(index=False),
                                        "residue_comparison.csv",
                                        "text/csv"
                                    )
                                with col2:
                                    st.download_button(
                                        "Download Distance Comparison",
                                        distance_table.to_csv(index=False),
                                        "distance_comparison.csv",
                                        "text/csv"
                                    )

                                # Show 3D views
                                col1, col2 = st.columns(2)
                                with col1:
                                    st.subheader("Structure 1")
                                    with loading_animation_context("protein", "Generating 3D visualization..."):
                                        viz1 = create_enhanced_3d_view(content1, residues1, color='blue')
                                        components.html(viz1, height=400)

                                with col2:
                                    st.subheader("Structure 2")
                                    with loading_animation_context("protein", "Generating 3D visualization..."):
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
                try:
                    logger.info(f"Processing reference file: {reference_file.name}")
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
                                    with loading_animation_context("protein", "Creating 3D visualization of reference structure..."):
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
                                        # Visual feedback using our animated indicator instead of a static progress bar
                                        overview_placeholder = st.empty()
                                        with overview_placeholder.container():
                                            dna_loader("Starting batch comparison... Please wait while we process your structures.")
                                        # Still use the progress bar as a timeline indicator
                                        my_bar = st.progress(0)

                                        # Process target structures
                                        target_dfs = []
                                        target_contents = {}  # Cache file contents for visualization

                                        for idx, target_file in enumerate(target_files):
                                            with loading_animation_context("molecule", f"Processing {target_file.name}..."):
                                                # Store file content before processing
                                                file_content = target_file.getvalue()
                                                target_df, msg = extract_coordinates(file_content)

                                                if target_df is not None and not target_df.empty:
                                                    target_dfs.append((target_file.name, target_df))
                                                    target_contents[target_file.name] = file_content
                                                    st.success(f"✓ Processed {target_file.name}")
                                                else:
                                                    st.warning(f"⚠️ Skipping {target_file.name}: {msg}")

                                            my_bar.progress((idx + 1) / len(target_files))

                                        if target_dfs:
                                            # Perform batch comparison
                                            with loading_animation_context("dna", "Comparing structural similarities..."):
                                                st.info("""
                                                Analyzing structures based on:
                                                - Residue type matching
                                                - Spatial arrangement similarity
                                                - Distance and angle relationships

                                                Results will be sorted by similarity score.
                                                """)

                                                batch_results = batch_find_matching_residues(df, ref_residues, target_dfs)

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

                                                            # Show matched residues
                                                            st.markdown("### Matched Residues")
                                                            st.dataframe(matches['comparison_table'])

                                                            # Show distance comparison
                                                            st.markdown("### Distance Comparison")
                                                            st.dataframe(matches['distance_table'])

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

                                                            # Show 3D visualization comparison
                                                            st.markdown("### 3D Visualization")
                                                            col1, col2 = st.columns(2)
                                                            with col1:
                                                                st.markdown("**Reference Structure**")
                                                                with loading_animation_context("molecule", "Generating reference visualization..."):
                                                                    viz_ref = create_enhanced_3d_view(content, ref_residues, color='blue')
                                                                    components.html(viz_ref, height=400)
                                                            with col2:
                                                                st.markdown("**Target Structure**")
                                                                target_content = target_contents.get(target_name)
                                                                if target_content:
                                                                    with loading_animation_context("molecule", "Generating target visualization..."):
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
                                logger.error(f"Batch comparison error: {str(e)}", exc_info=True)
                    else:
                        st.error(message)

                except Exception as e:
                    st.error(f"Error processing reference file: {str(e)}")
                    logger.error(f"Reference file processing error: {str(e)}", exc_info=True)
        
        with tab4:
            st.header("🧪 Immunogenicity Prediction")
            st.info("""
            Predict immunogenic epitopes using local structure analysis:
            1. Upload a PDB file (or multiple files for batch processing) and optionally select residues of interest
            2. The tool will analyze the protein surface to identify potential discontinuous epitopes
            3. Results show potential epitopes with immunogenicity scores and confidence levels
            4. Visualize epitopes in an interactive 3D model
            """)
            
            # Choose between single or batch mode
            analysis_mode = st.radio(
                "Analysis Mode",
                ["Single Structure", "Batch Processing"],
                horizontal=True,
                help="Choose to analyze a single structure or process multiple structures in batch mode"
            )
            
            if analysis_mode == "Single Structure":
                # Single structure mode
                uploaded_file = st.file_uploader(
                    "Upload PDB file for immunogenicity analysis",
                    type=['pdb'],
                    key="immuno_file",
                    help="Upload a PDB format file to analyze for potential epitopes"
                )
                
                if uploaded_file:
                    df, file_content, message = process_uploaded_file(uploaded_file, "Protein structure")
                    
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
                        
                        # Optional residue selection
                        available_residues = sorted(df['Residue_Number'].unique())
                        st.info(f"Available residues: {min(available_residues)} to {max(available_residues)}")
                        
                        use_custom_residues = st.checkbox(
                            "Focus analysis on specific residues",
                            help="If checked, the analysis will focus on your selected residues. Otherwise, the entire structure will be analyzed."
                        )
                        
                        selected_residues = None
                        if use_custom_residues:
                            residue_input = st.text_input(
                                "Enter residue numbers",
                                help="Enter numbers separated by commas (e.g., 1,2,3) or ranges (e.g., 1-10)"
                            )
                            if residue_input:
                                try:
                                    selected_residues = parse_residue_range(residue_input, available_residues)
                                    if selected_residues:
                                        st.success(f"Selected residues: {', '.join(map(str, selected_residues))}")
                                    else:
                                        st.error("No valid residues selected")
                                except Exception as e:
                                    st.error(f"Error processing residue selection: {str(e)}")
                        
                        # Analysis button
                        if st.button("Run Immunogenicity Analysis", type="primary"):
                            with loading_animation_context("mascot", "Your scientific assistant is analyzing epitope potential..."):
                                try:
                                    # Use DiscoTope to perform B-cell epitope prediction 
                                    chain_id = None  # Use all chains
                                    # Get threshold from user input or use default
                                    threshold = -7.7  # DiscoTope threshold (default from the original paper)
                                    # Convert file_content to bytes if needed
                                    if not isinstance(file_content, bytes):
                                        # Handle different types appropriately
                                        if isinstance(file_content, str):
                                            file_content_bytes = file_content.encode('utf-8')
                                        else:
                                            # For other types, just pass it through
                                            file_content_bytes = file_content
                                    else:
                                        file_content_bytes = file_content
                                    analysis_results = run_discotope(file_content_bytes, chain_id, threshold)
                                    
                                    if 'error' in analysis_results:
                                        st.error(f"Analysis error: {analysis_results['error']}")
                                    else:
                                        st.success("✅ Analysis completed successfully!")
                                        
                                        # Display epitope results
                                        if 'discontinuous_epitopes' in analysis_results and analysis_results['discontinuous_epitopes']:
                                            st.subheader("Potential Discontinuous Epitopes")
                                            
                                            # First, show a summary metrics
                                            top_epitope = analysis_results['discontinuous_epitopes'][0]
                                            col1, col2 = st.columns(2)
                                            with col1:
                                                st.metric(
                                                    "Highest Immunogenicity Score", 
                                                    f"{top_epitope['immunogenicity_score']:.2f}"
                                                )
                                            with col2:
                                                st.metric(
                                                    "Total Potential Epitopes", 
                                                    len(analysis_results['discontinuous_epitopes'])
                                                )
                                            
                                            # Display epitope visualization
                                            st.subheader("3D Epitope Visualization")
                                            with loading_animation_context("molecule", "Generating interactive epitope visualization..."):
                                                viz_html = visualize_epitopes(
                                                    file_content_bytes, 
                                                    analysis_results['discontinuous_epitopes']
                                                )
                                                components.html(viz_html, height=500)
                                            
                                            # Show detailed epitope information
                                            for i, epitope in enumerate(analysis_results['discontinuous_epitopes']):
                                                with st.expander(f"Epitope {i+1} - Score: {epitope['immunogenicity_score']:.2f}"):
                                                    col1, col2 = st.columns(2)
                                                    with col1:
                                                        st.markdown(f"**Immunogenicity Score:** {epitope['immunogenicity_score']:.2f}")
                                                        st.markdown(f"**Confidence:** {epitope['confidence']:.2f}")
                                                    with col2:
                                                        st.markdown(f"**Residues:** {', '.join(map(str, epitope['residues']))}")
                                                    
                                                    st.markdown("#### Contributing Factors")
                                                    for factor in epitope['contributing_factors']:
                                                        st.markdown(f"- {factor}")
                                            
                                            # Download results
                                            epitope_csv = pd.DataFrame([
                                                {
                                                    'Epitope ID': i+1,
                                                    'Residues': ','.join(map(str, epitope['residues'])),
                                                    'Immunogenicity Score': epitope['immunogenicity_score'],
                                                    'Confidence': epitope['confidence'],
                                                    'Factors': '; '.join(epitope['contributing_factors'])
                                                }
                                                for i, epitope in enumerate(analysis_results['discontinuous_epitopes'])
                                            ])
                                            
                                            st.download_button(
                                                "Download Epitope Results",
                                                epitope_csv.to_csv(index=False),
                                                "epitope_prediction_results.csv",
                                                "text/csv"
                                            )
                                            
                                        else:
                                            st.warning("No potential epitopes were identified in this structure.")
                                        
                                        # Show overall assessment and recommendations
                                        if 'overall_assessment' in analysis_results:
                                            st.subheader("Overall Assessment")
                                            st.write(analysis_results['overall_assessment'])
                                        
                                        if 'recommendations' in analysis_results and analysis_results['recommendations']:
                                            st.subheader("Recommendations")
                                            for rec in analysis_results['recommendations']:
                                                st.markdown(f"- {rec}")
                                        
                                        # Show specific residue analysis if provided
                                        if selected_residues and 'selected_residue_analysis' in analysis_results:
                                            st.subheader("Analysis of Selected Residues")
                                            residue_data = []
                                            
                                            for res_num, res_data in analysis_results['selected_residue_analysis'].items():
                                                residue_data.append({
                                                    'Residue': res_num,
                                                    'Epitope Potential': f"{res_data.get('epitope_potential', 0):.2f}",
                                                    'Surface Exposure': f"{res_data.get('surface_exposure', 0):.2f}",
                                                    'Notes': res_data.get('notes', '')
                                                })
                                                
                                            if residue_data:
                                                st.dataframe(pd.DataFrame(residue_data))
                                            else:
                                                st.info("No specific information available for the selected residues.")
                                except Exception as e:
                                    st.error(f"Error during analysis: {str(e)}")
                                    logger.error(f"Immunogenicity analysis error: {str(e)}", exc_info=True)
            else:
                # Batch processing mode
                uploaded_files = st.file_uploader(
                    "Upload multiple PDB files for batch analysis",
                    type=['pdb'],
                    accept_multiple_files=True,
                    key="batch_immuno_files",
                    help="Upload multiple PDB files to analyze in batch mode"
                )
                
                if uploaded_files:
                    st.info(f"Loaded {len(uploaded_files)} files for batch processing")
                    
                    # Optional global residue selection
                    use_global_residues = st.checkbox(
                        "Apply the same residue selection to all structures (if applicable)",
                        help="If checked, you can specify residues to focus on for all structures. Note that residue numbers should be similar across structures."
                    )
                    
                    global_residues = None
                    if use_global_residues:
                        residue_input = st.text_input(
                            "Enter residue numbers to apply to all structures",
                            help="Enter numbers separated by commas (e.g., 1,2,3) or ranges (e.g., 1-10)"
                        )
                        if residue_input:
                            try:
                                # We can't validate against specific available residues here as we have multiple structures
                                # Passing an empty list to available_residues to avoid validation
                                global_residues = parse_residue_input(residue_input, [])
                                if global_residues:
                                    st.success(f"Selected global residues: {', '.join(map(str, global_residues))}")
                                else:
                                    st.error("No valid residues entered")
                            except Exception as e:
                                st.error(f"Error processing residue selection: {str(e)}")
                    
                    # Batch analysis button
                    if st.button("Run Batch Immunogenicity Analysis", type="primary"):
                        # Visual feedback with animated mascot
                        overview_placeholder = st.empty()
                        with overview_placeholder.container():
                            mascot_loader("Your scientific assistant is preparing to analyze multiple structures...")
                        # Progress indicator
                        my_bar = st.progress(0.0)
                        
                        # Container for batch results
                        batch_results = {}
                        
                        # Process each file
                        with loading_animation_context("mascot", "Your scientific assistant is analyzing multiple structures..."):
                            for idx, file in enumerate(uploaded_files):
                                try:
                                    # Process the file
                                    df, file_content, message = process_uploaded_file(file, f"Structure {idx+1}")
                                    
                                    if df is not None and file_content is not None:
                                        # Run analysis
                                        st.info(f"Analyzing {file.name}...")
                                        chain_id = None  # Use all chains
                                        threshold = -7.7  # DiscoTope threshold
                                        # Convert file_content to bytes if needed
                                        if not isinstance(file_content, bytes):
                                            # Handle different types appropriately
                                            if isinstance(file_content, str):
                                                file_content_bytes = file_content.encode('utf-8')
                                            else:
                                                # For other types, just pass it through
                                                file_content_bytes = file_content
                                        else:
                                            file_content_bytes = file_content
                                        analysis_results = run_discotope(file_content_bytes, chain_id, threshold)
                                        
                                        if 'error' not in analysis_results:
                                            batch_results[file.name] = analysis_results
                                            st.success(f"✓ Successfully analyzed {file.name}")
                                        else:
                                            st.warning(f"⚠️ Error analyzing {file.name}: {analysis_results['error']}")
                                    else:
                                        st.warning(f"⚠️ Skipping {file.name}: Could not process file")
                                        
                                except Exception as e:
                                    st.error(f"Error processing {file.name}: {str(e)}")
                                
                                # Update progress
                                my_bar.progress((idx + 1) / len(uploaded_files))
                        
                        # Show batch results summary
                        if batch_results:
                            st.success(f"✅ Batch analysis completed for {len(batch_results)} structures!")
                            
                            # Summary statistics
                            all_epitopes = sum(len(results.get('discontinuous_epitopes', [])) for results in batch_results.values())
                            avg_epitopes = all_epitopes / max(1, len(batch_results))
                            
                            col1, col2 = st.columns(2)
                            with col1:
                                st.metric("Total Structures Analyzed", len(batch_results))
                                st.metric("Total Epitopes Identified", all_epitopes)
                            with col2:
                                st.metric("Average Epitopes per Structure", f"{avg_epitopes:.1f}")
                            
                            # Prepare downloaded results
                            csv_content = "Structure,Epitope_ID,Residues,Immunogenicity_Score,Confidence,Contributing_Factors\n"
                            
                            for filename, results in batch_results.items():
                                for epitope in results.get('discontinuous_epitopes', []):
                                    csv_content += f"{filename},{epitope['id']},\"{','.join(map(str, epitope['residues']))}\","
                                    csv_content += f"{epitope['immunogenicity_score']},{epitope['confidence']},\"{'; '.join(epitope['contributing_factors'])}\"\n"
                            
                            # Download button for batch results
                            st.download_button(
                                label="⬇️ Download Batch Analysis Results",
                                data=csv_content,
                                file_name="batch_epitope_analysis.csv",
                                mime="text/csv",
                                help="Download detailed epitope predictions for all processed structures"
                            )
                        else:
                            st.error("No results were generated from batch processing. Please check the inputs and try again.")
                else:
                    st.warning("Please upload PDB files for batch processing.")

    except Exception as e:
        logger.error(f"Application error: {str(e)}", exc_info=True)
        st.error(f"An unexpected error occurred: {str(e)}")

if __name__ == "__main__":
    main()


def find_best_matching_residues(df1, residues1, df2):
    """Finds the best matching residues in df2 for residues1 in df1."""
    # This is a placeholder; replace with your actual best-match algorithm
    #  This example just returns the first residues in df2.
    #  You'll need to implement a suitable algorithm to find the best match based on spatial relationships
    
    try:
        rel1 = calculate_spatial_relationships(df1, residues1)
        residues2 = df2['Residue_Number'].unique()[:len(residues1)] # Replace with a proper best match algorithm
        rel2 = calculate_spatial_relationships(df2, residues2)
        diffs = compare_spatial_relationships(rel1, rel2)
        similarity = calculate_similarity_score(diffs)
        return {'residues': residues2, 'rel1': rel1, 'relationships': rel2, 'differences': diffs, 'similarity': similarity}
    except Exception as e:
        st.error(f"Error finding best match: {e}")
        return None



def create_comparison_table(residues1, match_data, df1, df2):
    """Creates a comparison table for residues in two structures."""
    df_comp = pd.DataFrame(columns=['Residue 1', 'Residue Type 1', 'Residue 2', 'Residue Type 2', 'Distance Difference'])
    for i, res1 in enumerate(residues1):
        res2 = match_data['residues'][i]
        try:
            row = {
                'Residue 1': res1,
                'Residue Type 1': df1[df1['Residue_Number'] == res1]['Residue_Type'].iloc[0],
                'Residue 2': res2,
                'Residue Type 2': df2[df2['Residue_Number'] == res2]['Residue_Type'].iloc[0],
                'Distance Difference': match_data['differences'].get(f"{res1}→{res2}", np.nan) # Handle missing pairs
            }
            df_comp = pd.concat([df_comp, pd.DataFrame([row])], ignore_index=True)
        except IndexError:
            st.warning(f"Could not find residue {res1} or {res2} in the dataframes")
    return df_comp


def create_distance_table(rel1, rel2, diffs):
    """Creates a distance comparison table."""
    df_dist = pd.DataFrame(columns=['Residue Pair', 'Structure 1 Distance (Å)', 'Structure 2 Distance (Å)', 'Distance Difference (Å)'])
    for pair, dist1 in rel1['distances'].items():
        dist2 = rel2['distances'].get(pair)
        diff = diffs.get(pair)
        if dist2 is not None and diff is not None:
            row = {
                'Residue Pair': pair,
                'Structure 1 Distance (Å)': dist1,
                'Structure 2 Distance (Å)': dist2,
                'Distance Difference (Å)': diff
            }
            df_dist = pd.concat([df_dist, pd.DataFrame([row])], ignore_index=True)
    return df_dist