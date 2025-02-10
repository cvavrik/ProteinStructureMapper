git clone <repository-url>
cd pdb-coordinate-extractor
```

3. Install the package using pip:
```bash
pip install .
```

4. Start the application:
```bash
# Basic usage (opens on localhost:8501)
python run.py

# Custom host and port
python run.py --host 0.0.0.0 --port 8080
```

## Usage

1. Upload your PDB files using the file uploaders in the interface
2. Select residues to analyze by entering their numbers (comma-separated)
3. View the 3D visualizations and spatial relationship analysis
4. Download coordinate data as CSV if needed

## Analyzing Structures

1. Upload one or two PDB files using the file uploaders
2. Enter residue numbers (comma-separated) for the structures you want to compare
3. The app will automatically:
   - Display 3D visualizations
   - Calculate distances and angles
   - Compare spatial relationships
   - Show detailed analysis results

## Requirements

- Python 3.11+
- BioPython
- Streamlit
- Py3DMol
- NumPy
- Pandas

## Development

To set up a development environment:

1. Create a virtual environment:
```bash
python -m venv venv
source venv/bin/activate  # On Windows: venv\Scripts\activate
```

2. Install in development mode:
```bash
pip install -e .