import os
from datetime import datetime
from sqlalchemy import create_engine, Column, Integer, String, Float, DateTime, ForeignKey, LargeBinary, JSON
from sqlalchemy.ext.declarative import declarative_base
from sqlalchemy.orm import relationship, sessionmaker

# Get database URL from environment
DATABASE_URL = os.environ.get('DATABASE_URL', '')

# Ensure we have a valid database URL
if not DATABASE_URL:
    raise ValueError("DATABASE_URL environment variable is not set")

# Convert postgres:// to postgresql:// if needed
if DATABASE_URL.startswith("postgres://"):
    DATABASE_URL = DATABASE_URL.replace("postgres://", "postgresql://", 1)

try:
    # Create engine with echo=True for debugging
    engine = create_engine(DATABASE_URL, echo=True)
    SessionLocal = sessionmaker(autocommit=False, autoflush=False, bind=engine)
    Base = declarative_base()

    class PDBFile(Base):
        """Model for storing uploaded PDB files"""
        __tablename__ = "pdb_files"

        id = Column(Integer, primary_key=True, index=True)
        filename = Column(String, nullable=False)
        content = Column(LargeBinary, nullable=False)
        uploaded_at = Column(DateTime, default=datetime.utcnow)

        # Relationship with analysis results
        analysis_results = relationship("AnalysisResult", back_populates="pdb_file")

    class AnalysisResult(Base):
        """Model for storing analysis results"""
        __tablename__ = "analysis_results"

        id = Column(Integer, primary_key=True, index=True)
        pdb_file_id = Column(Integer, ForeignKey("pdb_files.id"))
        selected_residues = Column(JSON)  # Store as JSON array
        coordinates = Column(JSON)  # Store extracted coordinates
        created_at = Column(DateTime, default=datetime.utcnow)

        # Relationship with PDB file and spatial relationships
        pdb_file = relationship("PDBFile", back_populates="analysis_results")
        spatial_relationships = relationship("SpatialRelationship", back_populates="analysis_result")

    class SpatialRelationship(Base):
        """Model for storing spatial relationships between residues"""
        __tablename__ = "spatial_relationships"

        id = Column(Integer, primary_key=True, index=True)
        analysis_result_id = Column(Integer, ForeignKey("analysis_results.id"))
        residue_pair = Column(String)  # Format: "residue1-residue2"
        distance = Column(Float)
        angle = Column(Float, nullable=True)  # Nullable for pairs without angles
        created_at = Column(DateTime, default=datetime.utcnow)

        # Relationship with analysis result
        analysis_result = relationship("AnalysisResult", back_populates="spatial_relationships")

    # Create database tables
    Base.metadata.create_all(bind=engine)

    def get_db():
        """Get database session with error handling"""
        db = SessionLocal()
        try:
            # Test the connection
            db.execute("SELECT 1")
            yield db
        except Exception as e:
            print(f"Database connection error: {e}")
            raise
        finally:
            db.close()

except Exception as e:
    print(f"Failed to initialize database: {e}")
    raise