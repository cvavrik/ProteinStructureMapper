import streamlit as st
import pandas as pd
from utils import validate_pdb_file, extract_coordinates, calculate_spatial_relationships, compare_spatial_relationships, parse_residue_input

def main():
    # Set page config
    st.set_page_config(
        page_title="PDB Coordinate Extractor",
        page_icon="🧬",
        layout="wide"
    )

    # Title and description
    st.title("🧬 PDB Coordinate Extractor")
    st.markdown("""
    This application extracts spatial coordinates of residues from PDB (Protein Data Bank) files.
    Compare two structures by uploading two PDB files and analyzing spatial relationships between selected residues.

    ### Instructions:
    1. Upload one or two PDB files using the file uploaders below
    2. The app will automatically extract and display the coordinates
    3. Enter residue numbers (comma-separated) to compare their spatial relationships
    4. Download the results as CSV files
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
                file1_content = file1.read()
                if not validate_pdb_file(file1_content):
                    st.error("Invalid first PDB file. Please upload a valid PDB file.")
                else:
                    with st.spinner("Processing first PDB file..."):
                        df1, message1 = extract_coordinates(file1_content)
                        if not df1.empty:
                            st.success(message1)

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

        # Process second file
        if file2 is not None:
            with col2:
                file2_content = file2.read()
                if not validate_pdb_file(file2_content):
                    st.error("Invalid second PDB file. Please upload a valid PDB file.")
                else:
                    with st.spinner("Processing second PDB file..."):
                        df2, message2 = extract_coordinates(file2_content)
                        if not df2.empty:
                            st.success(message2)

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

        # Compare spatial relationships if residues are selected from both structures
        if selected_residues1 and selected_residues2:
            st.subheader("🔄 Spatial Relationship Analysis")

            # Calculate spatial relationships for both structures
            rel1 = calculate_spatial_relationships(df1, selected_residues1)
            rel2 = calculate_spatial_relationships(df2, selected_residues2)

            # Display residue identities
            st.subheader("🔍 Residue Identities")
            col1, col2 = st.columns(2)
            with col1:
                st.write("Structure 1:")
                for res_num, res_id in rel1['identities'].items():
                    st.write(f"Residue {res_num}: {res_id}")
            with col2:
                st.write("Structure 2:")
                for res_num, res_id in rel2['identities'].items():
                    st.write(f"Residue {res_num}: {res_id}")

            # Compare structures
            diffs = compare_spatial_relationships(rel1, rel2)

            # Overall match status with detailed explanation
            if diffs.get('identity_mismatch'):
                st.error("❌ The spatial relationships DO NOT MATCH: Different residue types")
                st.markdown("""
                **Reason**: The residue types do not match in the order they were selected.
                Please ensure you're comparing equivalent residues between structures.
                """)
            elif not diffs['overall_match']:
                st.error("❌ The spatial relationships DO NOT MATCH: Spatial arrangements differ")
                st.markdown("""
                **Reason**: The spatial arrangements (distances and/or angles) exceed the strict thresholds:
                - Distance threshold: 0.3 Å
                - Angle threshold: 1.0 degrees
                """)
            else:
                st.success("✅ The spatial relationships MATCH within the specified thresholds")

            # Display distances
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
                    st.write(f"{match_status} Pair {pair}: {diff:.3f} Å")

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
                        st.write(f"{match_status} Triplet {triplet}: {diff:.3f}°")

    # Additional information
    with st.expander("ℹ️ About PDB Files"):
        st.markdown("""
        PDB (Protein Data Bank) files contain atomic coordinates and other information about proteins and nucleic acids.
        This tool extracts the spatial coordinates of residues, calculating the center of mass for each residue.

        The coordinates are presented in Ångströms (Å) in a three-dimensional Cartesian coordinate system.
        You can select specific residues to analyze their spatial relationships:
        - Distances between pairs of residues
        - Angles between triplets of residues

        The comparison uses the following strict thresholds:
        - Distance threshold: 0.3 Å (very strict for precise matching)
        - Angle threshold: 1.0 degrees (precise angular comparison)
        - Residue types must match between structures
        """)

if __name__ == "__main__":
    main()