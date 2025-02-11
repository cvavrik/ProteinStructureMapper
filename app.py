import streamlit as st
import pandas as pd
from utils import (
    validate_pdb_file, 
    extract_coordinates, 
    calculate_spatial_relationships, 
    compare_spatial_relationships, 
    parse_residue_input,
    create_3d_view,
    calculate_similarity_score # Added import for the new function
)
import streamlit.components.v1 as components
import logging
import os
import sys
from pathlib import Path

# Configure detailed logging
logging.basicConfig(
    level=logging.INFO,  
    format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
    handlers=[
        logging.StreamHandler(sys.stdout),
        logging.FileHandler('streamlit_app.log')
    ]
)
logger = logging.getLogger(__name__)

def main():
    try:
        # Set page config for better appearance
        st.set_page_config(
            page_title="PDB Coordinate Extractor",
            page_icon="🧬",
            layout="wide",
            initial_sidebar_state="expanded"
        )

        # Application header with clear instructions
        st.title("🧬 PDB Coordinate Extractor")
        st.markdown("""
        ### Quick Start Guide
        1. **Upload PDB Files**: Use the file uploaders below to add your PDB structures
        2. **Select Residues**: Enter residue numbers separated by commas (e.g., "1,5,10")
        3. **Analyze**: View 3D visualizations and spatial relationships automatically
        4. **Export**: Download coordinate data as CSV for further analysis

        Need help? Look for the ? icons next to each input for detailed instructions.
        """)

        # File upload section with improved layout
        col1, col2 = st.columns(2)

        with col1:
            st.subheader("📄 First Structure")
            file1 = st.file_uploader(
                "Upload first PDB file",
                type=['pdb'],
                key="file1",
                help="Upload a valid PDB file containing the first structure to analyze"
            )

        with col2:
            st.subheader("📄 Second Structure")
            file2 = st.file_uploader(
                "Upload second PDB file (optional)",
                type=['pdb'],
                key="file2",
                help="Upload another PDB file to compare with the first structure"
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

                                    # Display statistics in a clean format
                                    st.subheader("📊 Structure Info")
                                    col1a, col1b, col1c = st.columns(3)
                                    with col1a:
                                        st.metric("Total Residues", len(df1))
                                    with col1b:
                                        st.metric("Chains", df1['Chain'].nunique())
                                    with col1c:
                                        st.metric("Models", df1['Model'].nunique())

                                    # Residue selection with improved guidance
                                    st.subheader("🎯 Select Residues")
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
                                        st.subheader("🔮 3D View")
                                        with st.spinner("Loading 3D visualization..."):
                                            viz_html1 = create_3d_view(file1_content, selected_residues1, color='blue')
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

                                    # Display statistics
                                    st.subheader("📊 Structure Info")
                                    col2a, col2b, col2c = st.columns(3)
                                    with col2a:
                                        st.metric("Total Residues", len(df2))
                                    with col2b:
                                        st.metric("Chains", df2['Chain'].nunique())
                                    with col2c:
                                        st.metric("Models", df2['Model'].nunique())

                                    # Residue selection
                                    st.subheader("🎯 Select Residues")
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
                                        st.subheader("🔮 3D View")
                                        with st.spinner("Loading 3D visualization..."):
                                            viz_html2 = create_3d_view(file2_content, selected_residues2, color='red')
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
                        st.subheader("📊 Comparison Results")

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

                        st.markdown("**Maximum differences:**")
                        st.markdown(f"- Distance: {diffs['max_distance_diff']:.3f} Å")
                        st.markdown(f"- Angle: {diffs['max_angle_diff']:.3f}°")

                        # Calculate and display similarity scores
                        similarity = calculate_similarity_score(diffs)
                        st.markdown("### 🎯 Similarity Scores")
                        score_col1, score_col2, score_col3 = st.columns(3)

                        with score_col1:
                            st.metric(
                                "Overall Similarity",
                                f"{similarity['overall_score']}%",
                                help="Combined score based on distances and angles (60% distance, 40% angle weight)"
                            )

                        with score_col2:
                            st.metric(
                                "Distance Similarity",
                                f"{similarity['distance_score']}%",
                                help="Score based on distances using exponential decay (characteristic length 2.0 Å)"
                            )

                        with score_col3:
                            st.metric(
                                "Angle Similarity",
                                f"{similarity['angle_score']}%",
                                help="Score based on angles using exponential decay (characteristic angle 5.0°)"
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

                        # Display detailed comparisons
                        st.markdown("### 📏 Distance Comparisons")
                        dcol1, dcol2, dcol3 = st.columns(3)

                        with dcol1:
                            st.markdown("**Structure 1:**")
                            for pair, dist in sorted(rel1['distances'].items()):
                                residues = pair.split('-')
                                st.write(f"Residues {residues[0]}→{residues[1]}: {dist:.3f} Å")

                        with dcol2:
                            st.markdown("**Structure 2:**")
                            for pair, dist in sorted(rel2['distances'].items()):
                                residues = pair.split('-')
                                st.write(f"Residues {residues[0]}→{residues[1]}: {dist:.3f} Å")

                        with dcol3:
                            st.markdown("**Differences:**")
                            common_pairs = sorted(set(rel1['distances'].keys()) & set(rel2['distances'].keys()))
                            for pair in common_pairs:
                                dist1 = rel1['distances'][pair]
                                dist2 = rel2['distances'][pair]
                                diff = abs(dist1 - dist2)
                                percent_diff = diffs['percent_differences']['distances'][pair]
                                st.write(f"Pair {pair}:")
                                st.write(f"  {diff:.3f} Å ({percent_diff:.1f}%)")

                        # Show angles section
                        if rel1['angles'] or rel2['angles']:
                            st.markdown("### 📐 Angle Comparisons")
                            acol1, acol2, acol3 = st.columns(3)

                            with acol1:
                                st.markdown("**Structure 1:**")
                                for triplet, angle in sorted(rel1['angles'].items()):
                                    residues = triplet.split('-')
                                    st.write(f"Residues {residues[0]}→{residues[1]}→{residues[2]}: {angle:.3f}°")

                            with acol2:
                                st.markdown("**Structure 2:**")
                                for triplet, angle in sorted(rel2['angles'].items()):
                                    residues = triplet.split('-')
                                    st.write(f"Residues {residues[0]}→{residues[1]}→{residues[2]}: {angle:.3f}°")

                            with acol3:
                                st.markdown("**Differences:**")
                                common_triplets = sorted(set(rel1['angles'].keys()) & set(rel2['angles'].keys()))
                                for triplet in common_triplets:
                                    angle1 = rel1['angles'][triplet]
                                    angle2 = rel2['angles'][triplet]
                                    diff = abs(angle1 - angle2)
                                    percent_diff = diffs['percent_differences']['angles'][triplet]
                                    st.write(f"Triplet {triplet}:")
                                    st.write(f"  {diff:.3f}° ({percent_diff:.1f}%)")

                except Exception as e:
                    logger.error(f"Error comparing structures: {str(e)}", exc_info=True)
                    st.error(f"⚠️ Comparison error: {str(e)}")
                    st.info("💡 Tip: Make sure you've selected valid residues for comparison")

    except Exception as e:
        logger.error(f"Critical error in main: {str(e)}", exc_info=True)
        st.error(f"⚠️ An unexpected error occurred: {str(e)}")
        st.info("Please try refreshing the page or contact support if the issue persists.")

if __name__ == "__main__":
    main()