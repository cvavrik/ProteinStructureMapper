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
from share_utils import save_analysis, load_analysis
import urllib.parse

# Configure detailed logging
logging.basicConfig(
    level=logging.INFO,  # Changed to INFO for cleaner logs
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

        if "share_id" not in st.session_state:
            st.session_state.share_id = None

        # Check for shared analysis in URL parameters
        query_params = st.experimental_get_query_params()
        if "share" in query_params and st.session_state.share_id != query_params["share"][0]:
            st.session_state.share_id = query_params["share"][0]
            shared_data = load_analysis(st.session_state.share_id)
            if shared_data:
                st.success("🔗 Successfully loaded shared analysis!")
                st.session_state.shared_data = shared_data
            else:
                st.error("❌ Invalid or expired share link")
                st.session_state.share_id = None


        # File upload section with improved layout
        col1, col2 = st.columns(2)

        if hasattr(st.session_state, 'shared_data'):
            shared_data = st.session_state.shared_data
            # Load the shared structure data
            if shared_data["structure1_data"]:
                file1_content = shared_data["structure1_data"]
                df1, _ = extract_coordinates(file1_content)
                selected_residues1 = shared_data["residues1"]

            if shared_data["structure2_data"]:
                file2_content = shared_data["structure2_data"]
                df2, _ = extract_coordinates(file2_content)
                selected_residues2 = shared_data["residues2"]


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
            if selected_residues1 and (file2 is None or selected_residues2):
                try:
                    st.markdown("---")
                    st.header("🔄 Structure Comparison")

                    with st.spinner("Analyzing spatial relationships..."):
                        # Calculate and compare
                        rel1 = calculate_spatial_relationships(df1, selected_residues1)
                        rel2 = calculate_spatial_relationships(df2, selected_residues2) if file2 else None
                        diffs = compare_spatial_relationships(rel1, rel2) if file2 else None

                        # Display results in a clean layout
                        st.subheader("📊 Comparison Results")

                        # Match status with clear visual indicators
                        match_col1, match_col2 = st.columns(2)

                        with match_col1:
                            st.markdown("### Residue Types")
                            if diffs and diffs['identity_match']:
                                st.success("✅ MATCH: Residue types are identical")
                            elif diffs:
                                st.error("❌ NO MATCH: Different residue types")
                                st.info("💡 Tip: Ensure you're comparing equivalent residues")

                        with match_col2:
                            st.markdown("### Spatial Arrangement")
                            if diffs is None:
                                st.write("No comparison available for single structure")
                            elif len(diffs['distance_differences']) == 0:
                                st.error("❌ NO COMPARISON: No matching residue pairs found")
                            elif diffs['spatial_match']:
                                st.success("✅ MATCH: Spatial arrangements match")
                                st.markdown(f"""
                                **Maximum differences:**
                                - Distance: {diffs['max_distance_diff']:.3f} Å (threshold: 0.5 Å)
                                - Angle: {diffs['max_angle_diff']:.3f}° (threshold: 1.0°)
                                """)
                            else:
                                st.error("❌ NO MATCH: Spatial arrangements differ")
                                st.markdown(f"""
                                **Maximum differences:**
                                - Distance: {diffs['max_distance_diff']:.3f} Å (threshold: 0.5 Å)
                                - Angle: {diffs['max_angle_diff']:.3f}° (threshold: 1.0°)
                                """)

                        # Detailed comparisons in expandable sections
                        if diffs and len(diffs['distance_differences']) > 0:
                            with st.expander("📏 View Distance Comparisons"):
                                dcol1, dcol2, dcol3 = st.columns(3)

                                with dcol1:
                                    st.write("Structure 1:")
                                    for pair, dist in rel1['distances'].items():
                                        if pair in diffs['distances']:
                                            st.write(f"Residues {pair}: {dist:.3f} Å")

                                with dcol2:
                                    st.write("Structure 2:")
                                    for pair, dist in rel2['distances'].items():
                                        if pair in diffs['distances']:
                                            st.write(f"Residues {pair}: {dist:.3f} Å")

                                with dcol3:
                                    st.write("Differences:")
                                    for pair, diff in diffs['distances'].items():
                                        match_status = "✅" if diffs['matches']['distances'][pair] else "❌"
                                        percent_diff = diffs['percent_differences']['distances'][pair]
                                        st.write(f"{match_status} Pair {pair}:")
                                        st.write(f"  Diff: {diff:.3f} Å ({percent_diff:.2f}%)")

                        # Show angles for 3+ residues
                        if diffs and len(diffs['angle_differences']) > 0:
                            with st.expander("📐 View Angle Comparisons"):
                                acol1, acol2, acol3 = st.columns(3)

                                with acol1:
                                    st.write("Structure 1:")
                                    for triplet, angle in rel1['angles'].items():
                                        if triplet in diffs['angles']:
                                            st.write(f"Residues {triplet}: {angle:.3f}°")

                                with acol2:
                                    st.write("Structure 2:")
                                    for triplet, angle in rel2['angles'].items():
                                        if triplet in diffs['angles']:
                                            st.write(f"Residues {triplet}: {angle:.3f}°")

                                with acol3:
                                    st.write("Differences:")
                                    for triplet, diff in diffs['angles'].items():
                                        match_status = "✅" if diffs['matches']['angles'][triplet] else "❌"
                                        percent_diff = diffs['percent_differences']['angles'][triplet]
                                        st.write(f"{match_status} Triplet {triplet}:")
                                        st.write(f"  Diff: {diff:.3f}° ({percent_diff:.2f}%)")

                    if selected_residues1 and (file2 is None or selected_residues2):
                        share_col1, share_col2 = st.columns([3, 1])
                        with share_col1:
                            if st.session_state.share_id:
                                share_url = f"{st.experimental_get_url()}?share={st.session_state.share_id}"
                                st.success("🔗 Share this analysis using the link below:")
                                st.code(share_url)
                                st.markdown(f"[Open shared view]({share_url})")
                        with share_col2:
                            if st.button("🔗 Generate Share Link"):
                                try:
                                    # Save current analysis
                                    share_id = save_analysis(
                                        file1.read(),
                                        file2.read() if file2 else None,
                                        selected_residues1,
                                        selected_residues2 if file2 else None
                                    )
                                    st.session_state.share_id = share_id
                                    st.rerun()  # Using st.rerun() instead of experimental_rerun
                                except Exception as e:
                                    st.error(f"❌ Error generating share link: {str(e)}")
                                    logger.error(f"Share link generation error: {str(e)}", exc_info=True)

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