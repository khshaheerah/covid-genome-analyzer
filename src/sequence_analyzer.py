#!/usr/bin/env python3
"""
Sequence analysis module for COVID-19 genome data
"""

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import pandas as pd
from typing import Dict, List, Tuple
import logging

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

class SequenceAnalyzer:
    """Class for analyzing genome sequences"""
    
    def __init__(self, fasta_file: str, metadata_file: str = None):
        """
        Initialize with FASTA file and optional metadata
        
        Args:
            fasta_file: Path to FASTA file
            metadata_file: Path to metadata CSV file
        """
        self.fasta_file = fasta_file
        self.sequences = self._load_sequences()
        self.metadata = self._load_metadata(metadata_file) if metadata_file else None
        
    def _load_sequences(self) -> Dict[str, SeqRecord]:
        """Load sequences from FASTA file"""
        sequences = {}
        try:
            for record in SeqIO.parse(self.fasta_file, "fasta"):
                sequences[record.id] = record
            logger.info(f"Loaded {len(sequences)} sequences")
        except Exception as e:
            logger.error(f"Error loading sequences: {e}")
            raise
        return sequences
    
    def _load_metadata(self, metadata_file: str) -> pd.DataFrame:
        """Load metadata from CSV file"""
        try:
            df = pd.read_csv(metadata_file)
            logger.info(f"Loaded metadata for {len(df)} samples")
            return df
        except Exception as e:
            logger.error(f"Error loading metadata: {e}")
            raise
    
    def calculate_gc_content(self, sequence_id: str = None) -> Dict[str, float]:
        """
        Calculate GC content for sequences
        
        Args:
            sequence_id: Specific sequence ID (optional)
        
        Returns:
            Dictionary with sequence IDs and their GC content
        """
        gc_content = {}
        
        if sequence_id:
            sequences = {sequence_id: self.sequences[sequence_id]}
        else:
            sequences = self.sequences
        
        for seq_id, record in sequences.items():
            seq = str(record.seq).upper()
            gc_count = seq.count('G') + seq.count('C')
            total_bases = len(seq)
            gc_percent = (gc_count / total_bases) * 100
            gc_content[seq_id] = round(gc_percent, 2)
        
        return gc_content
    
    def get_sequence_stats(self) -> pd.DataFrame:
        """Get basic statistics for all sequences"""
        stats = []
        
        for seq_id, record in self.sequences.items():
            seq = str(record.seq)
            stats.append({
                'sequence_id': seq_id,
                'length': len(seq),
                'gc_content': self.calculate_gc_content(seq_id)[seq_id],
                'description': record.description
            })
        
        df_stats = pd.DataFrame(stats)
        
        # Merge with metadata if available
        if self.metadata is not None:
            df_stats = df_stats.merge(
                self.metadata, 
                left_on='sequence_id', 
                right_on='sample_id',
                how='left'
            )
        
        return df_stats
    
    def find_motifs(self, motif: str, sequence_id: str = None) -> Dict[str, List[int]]:
        """
        Find all occurrences of a motif in sequences
        
        Args:
            motif: DNA motif to search for
            sequence_id: Specific sequence ID (optional)
        
        Returns:
            Dictionary with sequence IDs and list of positions
        """
        motif = motif.upper()
        occurrences = {}
        
        if sequence_id:
            sequences = {sequence_id: self.sequences[sequence_id]}
        else:
            sequences = self.sequences
        
        for seq_id, record in sequences.items():
            seq = str(record.seq).upper()
            positions = []
            
            # Simple sliding window search
            for i in range(len(seq) - len(motif) + 1):
                if seq[i:i+len(motif)] == motif:
                    positions.append(i)
            
            if positions:
                occurrences[seq_id] = positions
        
        return occurrences

    def translate_region(self, sequence_id: str, start: int, end: int) -> str:
        """
        Translate a DNA region to protein sequence
        
        Args:
            sequence_id: Sequence ID
            start: Start position (0-based)
            end: End position
        
        Returns:
            Protein sequence
        """
        if sequence_id not in self.sequences:
            raise ValueError(f"Sequence {sequence_id} not found")
        
        record = self.sequences[sequence_id]
        region = record.seq[start:end]
        
        # Translate to protein
        protein = region.translate(to_stop=True)
        
        return str(protein)