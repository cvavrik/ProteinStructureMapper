git clone <repository-url>
cd pdb-coordinate-extractor
```

2. Create and activate a virtual environment (recommended):
```bash
# On Windows
python -m venv venv
venv\Scripts\activate

# On macOS/Linux
python -m venv venv
source venv/bin/activate
```

3. Install the package and its dependencies:
```bash
pip install -r requirements.txt
```

## Usage

1. Start the application:
```bash
streamlit run app.py
```

2. Open your web browser and navigate to the URL shown in the terminal (typically http://localhost:8501)

3. Using the application:
   - Upload PDB files using the file uploaders
   - Select residues by entering their numbers (comma-separated)
   - View 3D visualizations and spatial relationships automatically
   - Download coordinate data as CSV for further analysis

## Requirements

- Python 3.11+
- Streamlit
- BioPython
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