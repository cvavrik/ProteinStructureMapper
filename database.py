from typing import Optional, List, Dict
import json
from sqlalchemy.orm import Session
from models import PDBFile, AnalysisResult, SpatialRelationship

def save_pdb_file(db: Session, filename: str, content: bytes) -> PDBFile:
    """Save uploaded PDB file to database"""
    db_file = PDBFile(filename=filename, content=content)
    db.add(db_file)
    db.commit()
    db.refresh(db_file)
    return db_file

def get_pdb_file(db: Session, file_id: int) -> Optional[PDBFile]:
    """Retrieve PDB file from database"""
    return db.query(PDBFile).filter(PDBFile.id == file_id).first()

def save_analysis_result(
    db: Session,
    pdb_file_id: int,
    selected_residues: List[int],
    coordinates: Dict,
    spatial_relationships: Dict
) -> AnalysisResult:
    """Save analysis results and spatial relationships"""
    # Create analysis result
    analysis_result = AnalysisResult(
        pdb_file_id=pdb_file_id,
        selected_residues=selected_residues,
        coordinates=coordinates
    )
    db.add(analysis_result)
    db.commit()
    db.refresh(analysis_result)

    # Save spatial relationships
    for pair, distance in spatial_relationships['distances'].items():
        angle = spatial_relationships['angles'].get(pair)
        relationship = SpatialRelationship(
            analysis_result_id=analysis_result.id,
            residue_pair=pair,
            distance=distance,
            angle=angle
        )
        db.add(relationship)
    
    db.commit()
    return analysis_result

def get_analysis_result(db: Session, result_id: int) -> Optional[AnalysisResult]:
    """Retrieve analysis result from database"""
    return db.query(AnalysisResult).filter(AnalysisResult.id == result_id).first()

def get_recent_analyses(db: Session, limit: int = 10) -> List[AnalysisResult]:
    """Get recent analysis results"""
    return db.query(AnalysisResult).order_by(AnalysisResult.created_at.desc()).limit(limit).all()
