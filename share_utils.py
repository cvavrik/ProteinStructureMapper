import os
import secrets
import json
import base64
from typing import Dict, List, Optional, Tuple
import psycopg2
from psycopg2.extras import Json
from datetime import datetime

def get_db_connection():
    """Create a database connection using environment variables."""
    return psycopg2.connect(os.environ["DATABASE_URL"])

def generate_share_id() -> str:
    """Generate a random, unique share ID."""
    return secrets.token_urlsafe(12)

def save_analysis(
    structure1_data: bytes,
    structure2_data: Optional[bytes],
    residues1: List[int],
    residues2: Optional[List[int]]
) -> str:
    """
    Save the analysis data and return a share ID.
    
    Args:
        structure1_data: Binary PDB data for the first structure
        structure2_data: Binary PDB data for the second structure (optional)
        residues1: List of selected residues for structure 1
        residues2: List of selected residues for structure 2 (optional)
    
    Returns:
        str: Share ID for accessing the saved analysis
    """
    share_id = generate_share_id()
    
    with get_db_connection() as conn:
        with conn.cursor() as cur:
            cur.execute(
                """
                INSERT INTO shared_analyses 
                (share_id, structure1_data, structure2_data, residues1, residues2)
                VALUES (%s, %s, %s, %s, %s)
                """,
                (
                    share_id,
                    structure1_data,
                    structure2_data,
                    residues1,
                    residues2
                )
            )
        conn.commit()
    
    return share_id

def load_analysis(share_id: str) -> Optional[Dict]:
    """
    Load analysis data from a share ID.
    
    Args:
        share_id: The unique share ID to load
        
    Returns:
        Optional[Dict]: The analysis data if found, None otherwise
    """
    with get_db_connection() as conn:
        with conn.cursor() as cur:
            cur.execute(
                """
                SELECT structure1_data, structure2_data, residues1, residues2, created_at
                FROM shared_analyses
                WHERE share_id = %s
                """,
                (share_id,)
            )
            result = cur.fetchone()
            
            if result is None:
                return None
                
            structure1_data, structure2_data, residues1, residues2, created_at = result
            
            return {
                "structure1_data": structure1_data,
                "structure2_data": structure2_data,
                "residues1": residues1,
                "residues2": residues2,
                "created_at": created_at.isoformat()
            }

def cleanup_old_analyses():
    """Remove analyses older than 30 days."""
    with get_db_connection() as conn:
        with conn.cursor() as cur:
            cur.execute(
                """
                DELETE FROM shared_analyses
                WHERE created_at < NOW() - INTERVAL '30 days'
                """
            )
        conn.commit()
