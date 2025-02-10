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
import sys

# Configure logging to show more detailed information
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
    stream=sys.stdout
)
logger = logging.getLogger(__name__)

def apply_custom_styles():
    logger.info("Applying custom styles")
    st.markdown("""
        <style>
        .main {
            background-color: #2D1B3E;
            color: #E6D5F2;
        }
        .stButton > button {
            background-color: #8B4FC9;
            color: white;
            border: none;
            border-radius: 20px;
        }
        .stTextInput > div > div > input {
            background-color: #3D2B4E;
            color: #E6D5F2;
        }
        .stSelectbox > div > div > select {
            background-color: #3D2B4E;
            color: #E6D5F2;
        }
        h1, h2, h3 {
            color: #B784ED;
        }
        .stMetric {
            background-color: #3D2B4E;
            border-radius: 10px;
            padding: 10px;
        }
        .stDataFrame {
            background-color: #3D2B4E;
        }
        .css-1d391kg {
            background-color: #3D2B4E;
        }
        </style>
        """, unsafe_allow_html=True)

def main():
    try:
        logger.info("Starting Streamlit application")

        # Set page config
        st.set_page_config(
            page_title="🦈 Shark Protein Explorer",
            page_icon="🦈",
            layout="wide"
        )
        logger.info("Page config set successfully")

        # Apply custom styling
        apply_custom_styles()
        logger.info("Custom styles applied")

        # Title with shark emoji and purple theme
        st.title("🦈 Shark Protein Explorer")
        st.markdown("""
        <div style='background-color: #3D2B4E; padding: 20px; border-radius: 10px; margin-bottom: 20px;'>
        Dive deep into protein structures with our shark-powered analysis tool! 
        Compare two structures by uploading PDB files and analyzing spatial relationships between selected residues.

        ### 🦈 Instructions:
        1. Upload one or two PDB files using the file uploaders below
        2. The app will automatically extract and display the coordinates
        3. Enter residue numbers (comma-separated) to compare their spatial relationships
        4. View the 3D visualization and detailed analysis
        </div>
        """, unsafe_allow_html=True)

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
            logger.info("Processing uploaded files")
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
                    except Exception as e:
                        logger.error(f"Error processing first file: {str(e)}")
                        st.error(f"Error processing file: {str(e)}")

            # Process second file (similar to first file processing)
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
                    except Exception as e:
                        logger.error(f"Error processing second file: {str(e)}")
                        st.error(f"Error processing file: {str(e)}")

            # Compare spatial relationships if residues are selected from both structures
            if selected_residues1 and selected_residues2:
                try:
                    logger.info("Comparing spatial relationships between structures")
                    # Calculate spatial relationships for both structures
                    rel1 = calculate_spatial_relationships(df1, selected_residues1)
                    rel2 = calculate_spatial_relationships(df2, selected_residues2)
                    diffs = compare_spatial_relationships(rel1, rel2)
                    logger.info("Successfully compared spatial relationships")

                    st.markdown("""
                    <div style='background-color: #3D2B4E; padding: 20px; border-radius: 10px; margin: 20px 0;'>
                        <h2 style='color: #B784ED;'>🦈 Structural Analysis Results</h2>
                    </div>
                    """, unsafe_allow_html=True)

                    # Display differences in a clear format
                    st.subheader("📊 Spatial Differences Analysis")

                    # Create a differences table
                    diff_data = []

                    # Add distance differences
                    for pair, diff in diffs['distances'].items():
                        diff_data.append({
                            'Type': 'Distance',
                            'Elements': pair,
                            'Structure 1': f"{rel1['distances'][pair]:.3f} Å",
                            'Structure 2': f"{rel2['distances'][pair]:.3f} Å",
                            'Difference': f"{diff:.3f} Å"
                        })

                    # Add angle differences
                    if len(selected_residues1) >= 3 and len(selected_residues2) >= 3:
                        for triplet, diff in diffs['angles'].items():
                            diff_data.append({
                                'Type': 'Angle',
                                'Elements': triplet,
                                'Structure 1': f"{rel1['angles'][triplet]:.3f}°",
                                'Structure 2': f"{rel2['angles'][triplet]:.3f}°",
                                'Difference': f"{diff:.3f}°"
                            })

                    # Convert to DataFrame and display
                    diff_df = pd.DataFrame(diff_data)
                    st.dataframe(diff_df, use_container_width=True)

                    # Calculate maximum differences
                    max_distance_diff = max(diffs['distance_differences']) if diffs['distance_differences'] else 0
                    max_angle_diff = max(diffs['angle_differences']) if diffs['angle_differences'] else 0

                    # Display overall match status
                    st.markdown("""
                    <div style='background-color: #3D2B4E; padding: 20px; border-radius: 10px; margin: 20px 0;'>
                        <h3 style='color: #B784ED;'>🎯 Match Status</h3>
                    """, unsafe_allow_html=True)

                    spatial_match = max_distance_diff <= 0.3 and max_angle_diff <= 1.0

                    if spatial_match:
                        st.success("🦈 MATCH: The structures are spatially equivalent!")
                        st.markdown(f"""
                        - Maximum distance difference: {max_distance_diff:.3f} Å (threshold: 0.3 Å)
                        - Maximum angle difference: {max_angle_diff:.3f}° (threshold: 1.0°)
                        """)
                    else:
                        st.error("🦈 NO MATCH: The structures have significant differences")
                        st.markdown(f"""
                        - Maximum distance difference: {max_distance_diff:.3f} Å (exceeds threshold: 0.3 Å)
                        - Maximum angle difference: {max_angle_diff:.3f}° (exceeds threshold: 1.0°)
                        """)

                except Exception as e:
                    logger.error(f"Error comparing structures: {str(e)}")
                    st.error(f"Error comparing structures: {str(e)}")

    except Exception as e:
        logger.error(f"Unexpected error in main: {str(e)}")
        st.error(f"An unexpected error occurred: {str(e)}")

if __name__ == "__main__":
    main()