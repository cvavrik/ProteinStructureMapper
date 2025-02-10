#!/usr/bin/env python3
import argparse
import subprocess
import sys
import os
from pathlib import Path

def setup_streamlit_config(host: str, port: int):
    """Configure Streamlit settings."""
    streamlit_dir = Path('.streamlit')
    streamlit_dir.mkdir(exist_ok=True)

    config_path = streamlit_dir / 'config.toml'
    config_content = f"""
[server]
headless = false
enableCORS = false
enableXsrfProtection = false
address = "{host}"
port = {port}

[browser]
serverAddress = "{host}"
serverPort = {port}
"""
    config_path.write_text(config_content)

def main():
    try:
        # Parse command line arguments
        parser = argparse.ArgumentParser(description='PDB Coordinate Extractor')
        parser.add_argument('--host', default='localhost',
                          help='Host address (default: localhost)')
        parser.add_argument('--port', type=int, default=8501,
                          help='Port number (default: 8501)')
        args = parser.parse_args()

        # Setup configuration
        setup_streamlit_config(args.host, args.port)

        print("""
╔════════════════════════════════════════════╗
║     PDB Coordinate Extractor - Welcome!    ║
╚════════════════════════════════════════════╝

Starting the application...
""")

        # Run the Streamlit app
        cmd = [
            sys.executable, "-m", "streamlit", "run", "app.py",
            f"--server.address={args.host}",
            f"--server.port={args.port}"
        ]

        print(f"""
The application will be available at:
http://{args.host}:{args.port}

Tips:
- Upload your PDB files using the file uploaders
- Select residues to analyze using comma-separated numbers
- View 3D visualizations and analysis results
- Download coordinate data as CSV

Press Ctrl+C to stop the server
""")

        subprocess.run(cmd, check=True)

    except KeyboardInterrupt:
        print("\nShutting down gracefully...")
        sys.exit(0)
    except Exception as e:
        print(f"Error starting the application: {e}", file=sys.stderr)
        sys.exit(1)

if __name__ == "__main__":
    main()