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
    
    ### Instructions:
    1. Upload a PDB file using the file uploader below
    2. The app will automatically extract and display the coordinates
    3. You can download the results as a CSV file
    """)

    # File upload
    uploaded_file = st.file_uploader(
        "Upload your PDB file",
        type=['pdb'],
        help="Upload a valid PDB file to extract residue coordinates"
    )

    if uploaded_file is not None:
        # Read file content
        file_content = uploaded_file.read()
        
        # Validate file
        if not validate_pdb_file(file_content):
            st.error("Invalid PDB file. Please upload a valid PDB file.")
            return

        # Show processing message
        with st.spinner("Processing PDB file..."):
            # Extract coordinates
            df, message = extract_coordinates(file_content)

            # Display results
            if not df.empty:
                st.success(message)
                
                # Display statistics
                st.subheader("📊 Statistics")
                col1, col2, col3 = st.columns(3)
                with col1:
                    st.metric("Total Residues", len(df))
                with col2:
                    st.metric("Chains", df['Chain'].nunique())
                with col3:
                    st.metric("Models", df['Model'].nunique())

                # Display coordinates table
                st.subheader("📋 Residue Coordinates")
                st.dataframe(df)

                # Download button
                csv = df.to_csv(index=False)
                st.download_button(
                    label="Download coordinates as CSV",
                    data=csv,
                    file_name=f"{uploaded_file.name}_coordinates.csv",
                    mime="text/csv"
                )

            else:
                st.error(message)

    # Additional information
    with st.expander("ℹ️ About PDB Files"):
        st.markdown("""
        PDB (Protein Data Bank) files contain atomic coordinates and other information about proteins and nucleic acids.
        This tool extracts the spatial coordinates of residues, calculating the center of mass for each residue.
        
        The coordinates are presented in Ångströms (Å) in a three-dimensional Cartesian coordinate system.
        """)

if __name__ == "__main__":
    main()
