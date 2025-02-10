import streamlit as st
import pandas as pd
from utils import (
    validate_pdb_file, 
    extract_coordinates, 
    calculate_spatial_relationships, 
    compare_spatial_relationships, 
    parse_residue_input,
    create_3d_view
)
import streamlit.components.v1 as components
import logging
import os
import sys
from pathlib import Path

# Configure detailed logging
logging.basicConfig(
    level=logging.DEBUG,  # Changed to DEBUG for more detailed logs
    format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
    handlers=[
        logging.StreamHandler(sys.stdout),
        logging.FileHandler('streamlit_app.log')
    ]
)
logger = logging.getLogger(__name__)

# Ensure the .streamlit directory exists
Path('.streamlit').mkdir(exist_ok=True)

# Create config.toml if it doesn't exist
config_path = Path('.streamlit/config.toml')
if not config_path.exists():
    config_content = """
[server]
headless = true
enableCORS = false
enableXsrfProtection = false
address = "0.0.0.0"
port = 8501

[browser]
serverAddress = "0.0.0.0"
serverPort = 8501
"""
    config_path.write_text(config_content)
    logger.info("Created Streamlit config file")

def main():
    try:
        # Log startup information
        logger.info(f"Starting Streamlit app with Python {sys.version}")
        logger.info(f"Current working directory: {os.getcwd()}")
        logger.info(f"Environment variables: {dict(os.environ)}")

        # Set page config
        st.set_page_config(
            page_title="PDB Coordinate Extractor",
            page_icon="🧬",
            layout="wide"
        )
        logger.info("Starting Streamlit app on port 8501...")

        st.title("🧬 PDB Coordinate Extractor")
        st.markdown("""
        This application extracts spatial coordinates of residues from PDB files.
        Compare two structures by uploading two PDB files and analyzing spatial relationships between selected residues.

        ### Instructions:
        1. Upload one or two PDB files using the file uploaders below
        2. The app will automatically extract and display the coordinates
        3. Enter residue numbers (comma-separated) to compare their spatial relationships
        4. View the 3D visualization and analysis results
        """)

        # File upload section
        col1, col2 = st.columns(2)

        with col1:
            st.subheader("First Structure")
            file1 = st.file_uploader(
                "Upload first PDB file",
                type=['pdb'],
                key="file1",
                help="Upload a valid PDB file to extract residue coordinates"
            )

        with col2:
            st.subheader("Second Structure")
            file2 = st.file_uploader(
                "Upload second PDB file (optional)",
                type=['pdb'],
                key="file2",
                help="Upload another PDB file to compare structures"
            )

        # Process files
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
                        file1_content = file1.read()
                        if not validate_pdb_file(file1_content):
                            st.error("Invalid first PDB file. Please upload a valid PDB file.")
                        else:
                            with st.spinner("Processing first PDB file..."):
                                df1, message1 = extract_coordinates(file1_content)
                                if not df1.empty:
                                    st.success(message1)
                                    logger.info("Successfully processed first PDB file")

                                    # Display statistics
                                    st.subheader("📊 Statistics")
                                    st.metric("Total Residues", len(df1))
                                    st.metric("Chains", df1['Chain'].nunique())
                                    st.metric("Models", df1['Model'].nunique())

                                    # Residue selection
                                    st.subheader("🎯 Select Residues")
                                    available_residues1 = sorted(df1['Residue_Number'].unique())
                                    residue_input1 = st.text_input(
                                        "Enter residue numbers (comma-separated)",
                                        key="residues1",
                                        help="Example: 4,80,90"
                                    )
                                    selected_residues1 = parse_residue_input(residue_input1, available_residues1)
                                    if selected_residues1:
                                        st.write("Selected residues:", ", ".join(map(str, selected_residues1)))

                                        # Add 3D visualization
                                        st.subheader("🔮 3D Visualization")
                                        viz_html1 = create_3d_view(file1_content, selected_residues1, color='blue')
                                        components.html(viz_html1, height=450)
                                    else:
                                        st.warning("Please enter valid residue numbers")

                                    # Display coordinates table
                                    st.subheader("📋 Residue Coordinates")
                                    st.dataframe(df1)

                                    # Download button
                                    csv1 = df1.to_csv(index=False)
                                    st.download_button(
                                        label="Download coordinates as CSV",
                                        data=csv1,
                                        file_name=f"{file1.name}_coordinates.csv",
                                        mime="text/csv"
                                    )
                                else:
                                    st.error(message1)
                                    logger.error(message1)
                                
                                
                    except Exception as e:
                        logger.error(f"Error processing first file: {str(e)}", exc_info=True)
                        st.error(f"Error processing file: {str(e)}")

            # Process second file
            if file2 is not None:
                with col2:
                    try:
                        file2_content = file2.read()
                        if not validate_pdb_file(file2_content):
                            st.error("Invalid second PDB file. Please upload a valid PDB file.")
                        else:
                            with st.spinner("Processing second PDB file..."):
                                df2, message2 = extract_coordinates(file2_content)
                                if not df2.empty:
                                    st.success(message2)
                                    logger.info("Successfully processed second PDB file")

                                    # Display statistics
                                    st.subheader("📊 Statistics")
                                    st.metric("Total Residues", len(df2))
                                    st.metric("Chains", df2['Chain'].nunique())
                                    st.metric("Models", df2['Model'].nunique())

                                    # Residue selection
                                    st.subheader("🎯 Select Residues")
                                    available_residues2 = sorted(df2['Residue_Number'].unique())
                                    residue_input2 = st.text_input(
                                        "Enter residue numbers (comma-separated)",
                                        key="residues2",
                                        help="Example: 3,9,45"
                                    )
                                    selected_residues2 = parse_residue_input(residue_input2, available_residues2)
                                    if selected_residues2:
                                        st.write("Selected residues:", ", ".join(map(str, selected_residues2)))

                                        # Add 3D visualization
                                        st.subheader("🔮 3D Visualization")
                                        viz_html2 = create_3d_view(file2_content, selected_residues2, color='red')
                                        components.html(viz_html2, height=450)
                                    else:
                                        st.warning("Please enter valid residue numbers")

                                    # Display coordinates table
                                    st.subheader("📋 Residue Coordinates")
                                    st.dataframe(df2)

                                    # Download button
                                    csv2 = df2.to_csv(index=False)
                                    st.download_button(
                                        label="Download coordinates as CSV",
                                        data=csv2,
                                        file_name=f"{file2.name}_coordinates.csv",
                                        mime="text/csv"
                                    )
                                else:
                                    st.error(message2)
                                    logger.error(message2)
                    except Exception as e:
                        logger.error(f"Error processing second file: {str(e)}", exc_info=True)
                        st.error(f"Error processing file: {str(e)}")

            # Compare spatial relationships if residues are selected from both structures
            if selected_residues1 and selected_residues2:
                try:
                    # Calculate spatial relationships for both structures
                    rel1 = calculate_spatial_relationships(df1, selected_residues1)
                    rel2 = calculate_spatial_relationships(df2, selected_residues2)

                    # Compare structures and get differences
                    diffs = compare_spatial_relationships(rel1, rel2)
                    logger.info("Successfully compared spatial relationships")

                    # Display match results with clear binary indicators
                    st.subheader("🎯 Match Analysis")

                    # 1. Residue Identity Match
                    identity_col, spatial_col = st.columns(2)

                    with identity_col:
                        st.markdown("### Residue Identity Match")
                        if diffs['identity_match']:
                            st.success("✅ MATCH: Residue types are identical")
                        else:
                            st.error("❌ NO MATCH: Different residue types")
                            st.markdown("""
                            **Details**: The residue types do not match in the order they were selected.
                            Please ensure you're comparing equivalent residues between structures.
                            """)

                    # 2. Spatial Relationship Match
                    with spatial_col:
                        st.markdown("### Spatial Arrangement Match")
                        if diffs['spatial_match']:
                            st.success("✅ MATCH: Spatial arrangements are equivalent")
                            st.markdown(f"""
                            Maximum differences:
                            - Distance: {diffs['max_distance_diff']:.3f} Å
                            - Angle: {diffs['max_angle_diff']:.3f}°
                            """)
                        else:
                            st.error("❌ NO MATCH: Spatial arrangements differ")
                            st.markdown(f"""
                            Maximum differences exceed thresholds:
                            - Distance threshold (0.1 Å), Max diff: {diffs['max_distance_diff']:.3f} Å
                            - Angle threshold (0.5°), Max diff: {diffs['max_angle_diff']:.3f}°
                            """)

                    # Display detailed comparisons
                    st.subheader("📏 Distances (Å)")
                    col1, col2, col3 = st.columns(3)

                    with col1:
                        st.write("Structure 1 Distances:")
                        for pair, dist in rel1['distances'].items():
                            st.write(f"Residues {pair}: {dist:.3f} Å")

                    with col2:
                        st.write("Structure 2 Distances:")
                        for pair, dist in rel2['distances'].items():
                            st.write(f"Residues {pair}: {dist:.3f} Å")

                    with col3:
                        st.write("Distance Differences:")
                        for pair, diff in diffs['distances'].items():
                            match_status = "✅" if diffs['matches']['distances'][pair] else "❌"
                            percent_diff = diffs['percent_differences']['distances'][pair]
                            st.write(f"{match_status} Pair {pair}:")
                            st.write(f"  Diff: {diff:.3f} Å ({percent_diff:.2f}%)")

                    # Display angles if there are at least 3 residues selected
                    if len(selected_residues1) >= 3 and len(selected_residues2) >= 3:
                        st.subheader("📐 Angles (degrees)")
                        col1, col2, col3 = st.columns(3)

                        with col1:
                            st.write("Structure 1 Angles:")
                            for triplet, angle in rel1['angles'].items():
                                st.write(f"Residues {triplet}: {angle:.3f}°")

                        with col2:
                            st.write("Structure 2 Angles:")
                            for triplet, angle in rel2['angles'].items():
                                st.write(f"Residues {triplet}: {angle:.3f}°")

                        with col3:
                            st.write("Angle Differences:")
                            for triplet, diff in diffs['angles'].items():
                                match_status = "✅" if diffs['matches']['angles'][triplet] else "❌"
                                percent_diff = diffs['percent_differences']['angles'][triplet]
                                st.write(f"{match_status} Triplet {triplet}:")
                                st.write(f"  Diff: {diff:.3f}° ({percent_diff:.2f}%)")
                except Exception as e:
                    logger.error(f"Error comparing structures: {str(e)}", exc_info=True)
                    st.error(f"Error comparing structures: {str(e)}")

        logger.info("Application initialized successfully")

    except Exception as e:
        logger.error(f"Critical error in main: {str(e)}", exc_info=True)
        st.error(f"An unexpected error occurred: {str(e)}")
        raise

if __name__ == "__main__":
    try:
        logger.info("Starting application...")
        main()
    except Exception as e:
        logger.error("Fatal error:", exc_info=True)
        sys.exit(1)