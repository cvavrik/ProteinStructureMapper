import streamlit as st
import pandas as pd
from utils import validate_pdb_file, extract_coordinates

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
    Compare two structures by uploading two PDB files.

    ### Instructions:
    1. Upload one or two PDB files using the file uploaders below
    2. The app will automatically extract and display the coordinates
    3. When two files are uploaded, you can compare their structures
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

        # Compare structures if both files are present and valid
        if file1 is not None and file2 is not None:
            if not df1.empty and not df2.empty:
                st.subheader("🔄 Structure Comparison")

                # Basic comparison metrics
                st.info(f"""
                Comparison Summary:
                - First structure: {len(df1)} residues, {df1['Chain'].nunique()} chains
                - Second structure: {len(df2)} residues, {df2['Chain'].nunique()} chains
                """)

    # Additional information
    with st.expander("ℹ️ About PDB Files"):
        st.markdown("""
        PDB (Protein Data Bank) files contain atomic coordinates and other information about proteins and nucleic acids.
        This tool extracts the spatial coordinates of residues, calculating the center of mass for each residue.

        The coordinates are presented in Ångströms (Å) in a three-dimensional Cartesian coordinate system.
        """)

if __name__ == "__main__":
    main()