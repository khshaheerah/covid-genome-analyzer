#!/usr/bin/env python3
"""
Variant detection module for identifying mutations
"""

from src.sequence_analyzer import SequenceAnalyzer
import pandas as pd
from typing import Dict, List, Tuple
import logging

logger = logging.getLogger(__name__)

class VariantDetector:
    """Class for detecting variants/mutations in sequences"""
    
    def __init__(self, analyzer: SequenceAnalyzer):
        """
        Initialize with a SequenceAnalyzer instance
        
        Args:
            analyzer: SequenceAnalyzer object with loaded sequences
        """
        self.analyzer = analyzer
        self.reference_id = 'Wuhan-Hu-1/2019|Reference|MN908947.3'
        
    def detect_variants(self, sample_ids: List[str] = None) -> pd.DataFrame:
        """
        Detect variants by comparing to reference sequence
        
        Args:
            sample_ids: List of sample IDs to analyze (None for all)
        
        Returns:
            DataFrame with variants
        """
        if self.reference_id not in self.analyzer.sequences:
            raise ValueError("Reference sequence not found")
        
        reference = str(self.analyzer.sequences[self.reference_id].seq)
        
        if sample_ids is None:
            sample_ids = [sid for sid in self.analyzer.sequences.keys() 
                         if sid != self.reference_id]
        
        variants = []
        
        for sample_id in sample_ids:
            if sample_id not in self.analyzer.sequences:
                logger.warning(f"Sample {sample_id} not found, skipping")
                continue
            
            sample_seq = str(self.analyzer.sequences[sample_id].seq)
            
            # Find differences
            for i, (ref_base, sample_base) in enumerate(zip(reference, sample_seq)):
                if ref_base != sample_base:
                    variants.append({
                        'sample_id': sample_id,
                        'position': i,
                        'reference': ref_base,
                        'alternative': sample_base,
                        'mutation': f"{ref_base}{i+1}{sample_base}",  # 1-based position
                        'type': 'SNP'
                    })
        
        df_variants = pd.DataFrame(variants)
        
        # Add metadata if available
        if self.analyzer.metadata is not None and not df_variants.empty:
            df_variants = df_variants.merge(
                self.analyzer.metadata,
                left_on='sample_id',
                right_on='sample_id',
                how='left'
            )
        
        logger.info(f"Detected {len(df_variants)} variants across {len(sample_ids)} samples")
        return df_variants
    
    def get_consensus_mutations(self, variant_df: pd.DataFrame, 
                                 min_samples: int = 2) -> pd.DataFrame:
        """
        Find mutations that appear in multiple samples
        
        Args:
            variant_df: DataFrame from detect_variants()
            min_samples: Minimum number of samples with mutation
        
        Returns:
            DataFrame with consensus mutations
        """
        if variant_df.empty:
            return pd.DataFrame()
        
        # Group by mutation and count occurrences
        mutation_counts = (variant_df.groupby('mutation')
                          .agg({
                              'sample_id': 'count',
                              'position': 'first',
                              'reference': 'first',
                              'alternative': 'first'
                          })
                          .rename(columns={'sample_id': 'sample_count'})
                          .reset_index())
        
        # Filter by minimum samples
        consensus = mutation_counts[mutation_counts['sample_count'] >= min_samples]
        
        # Sort by position
        consensus = consensus.sort_values('position')
        
        return consensus
    
    def identify_lineage_markers(self, variant_df: pd.DataFrame) -> Dict[str, List[str]]:
        """
        Identify potential lineage-specific markers
        
        Args:
            variant_df: DataFrame from detect_variants()
        
        Returns:
            Dictionary with lineage names and their marker mutations
        """
        if self.analyzer.metadata is None:
            logger.warning("No metadata available for lineage identification")
            return {}
        
        # Merge with metadata to get variant info
        df_with_meta = variant_df.merge(
            self.analyzer.metadata[['sample_id', 'variant']],
            on='sample_id',
            how='left'
        )
        
        lineage_markers = {}
        
        # For each lineage, find mutations unique to that lineage
        for lineage in df_with_meta['variant'].unique():
            lineage_samples = df_with_meta[df_with_meta['variant'] == lineage]
            other_samples = df_with_meta[df_with_meta['variant'] != lineage]
            
            if lineage_samples.empty or other_samples.empty:
                continue
            
            # Find mutations in lineage samples
            lineage_muts = set(lineage_samples['mutation'].unique())
            other_muts = set(other_samples['mutation'].unique())
            
            # Mutations unique to this lineage
            unique_muts = lineage_muts - other_muts
            
            if unique_muts:
                lineage_markers[lineage] = list(unique_muts)
        
        return lineage_markers