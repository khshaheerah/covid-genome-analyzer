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
                    # Extract just the sample ID without the extra info
                    clean_sample_id = sample_id.split('|')[0] if '|' in sample_id else sample_id
                    
                    variants.append({
                        'sample_id': clean_sample_id,
                        'sequence_id': sample_id,  # Keep full ID for reference
                        'position': i,
                        'reference': ref_base,
                        'alternative': sample_base,
                        'mutation': f"{ref_base}{i+1}{sample_base}",  # 1-based position
                        'type': 'SNP'
                    })
        
        df_variants = pd.DataFrame(variants)
        
        # Add metadata if available
        if self.analyzer.metadata is not None and not df_variants.empty:
            # Make sure sample_id columns match format
            if 'sample_id' in self.analyzer.metadata.columns:
                df_variants = df_variants.merge(
                    self.analyzer.metadata,
                    on='sample_id',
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
        
        # Check if variant_df is empty
        if variant_df.empty:
            logger.warning("No variants found, cannot identify lineage markers")
            return {}
        
        # Log what we're working with for debugging
        logger.info(f"Variant DF columns: {variant_df.columns.tolist()}")
        logger.info(f"Metadata columns: {self.analyzer.metadata.columns.tolist()}")
        logger.info(f"Variant DF sample_ids: {variant_df['sample_id'].unique().tolist()}")
        logger.info(f"Metadata sample_ids: {self.analyzer.metadata['sample_id'].unique().tolist()}")
        
        # Make a copy to avoid modifying original
        df_variants = variant_df.copy()
        
        # Ensure sample_id is string type in both dataframes
        df_variants['sample_id'] = df_variants['sample_id'].astype(str)
        metadata_copy = self.analyzer.metadata.copy()
        metadata_copy['sample_id'] = metadata_copy['sample_id'].astype(str)
        
        # Merge with metadata to get variant info
        try:
            # First, check if we have all needed columns
            required_meta_cols = ['sample_id', 'variant']
            missing_cols = [col for col in required_meta_cols if col not in metadata_copy.columns]
            
            if missing_cols:
                logger.error(f"Missing required columns in metadata: {missing_cols}")
                return {}
            
            # Perform the merge
            df_with_meta = df_variants.merge(
                metadata_copy[['sample_id', 'variant']],
                on='sample_id',
                how='inner'  # Use inner to only keep matches
            )
            
            logger.info(f"Merged DF shape: {df_with_meta.shape}")
            logger.info(f"Merged DF columns: {df_with_meta.columns.tolist()}")
            
            if df_with_meta.empty:
                logger.warning("No matching samples after merge")
                return {}
            
        except Exception as e:
            logger.error(f"Error during merge: {e}")
            return {}
        
        # Check if we have variant information
        if 'variant' not in df_with_meta.columns:
            logger.error("'variant' column not found after merge")
            return {}
        
        # Check if 'mutation' column exists
        if 'mutation' not in df_with_meta.columns:
            logger.error("'mutation' column not found in variant data")
            return {}
        
        lineage_markers = {}
        
        # Get unique lineages (excluding NaN)
        lineages = df_with_meta['variant'].dropna().unique()
        logger.info(f"Found lineages: {lineages}")
        
        # For each lineage, find mutations unique to that lineage
        for lineage in lineages:
            # Get samples for this lineage
            lineage_samples = df_with_meta[df_with_meta['variant'] == lineage]
            
            # Get samples from other lineages
            other_samples = df_with_meta[df_with_meta['variant'] != lineage]
            
            if lineage_samples.empty or other_samples.empty:
                logger.info(f"Lineage {lineage}: insufficient data for comparison")
                continue
            
            # Find mutations in lineage samples
            lineage_muts = set(lineage_samples['mutation'].unique())
            other_muts = set(other_samples['mutation'].unique())
            
            # Mutations unique to this lineage
            unique_muts = lineage_muts - other_muts
            
            if unique_muts:
                lineage_markers[lineage] = list(unique_muts)
                logger.info(f"Found {len(unique_muts)} unique markers for {lineage}")
            else:
                logger.info(f"No unique markers found for {lineage}")
        
        return lineage_markers
    
    def get_mutation_summary(self, variant_df: pd.DataFrame) -> Dict:
        """
        Get a summary of mutations
        
        Args:
            variant_df: DataFrame from detect_variants()
        
        Returns:
            Dictionary with mutation statistics
        """
        if variant_df.empty:
            return {
                'total_variants': 0,
                'unique_mutations': 0,
                'samples_affected': 0,
                'most_common_mutation': None
            }
        
        summary = {
            'total_variants': len(variant_df),
            'unique_mutations': variant_df['mutation'].nunique(),
            'samples_affected': variant_df['sample_id'].nunique(),
            'most_common_mutation': variant_df['mutation'].mode().iloc[0] if not variant_df.empty else None,
            'mutation_counts': variant_df['mutation'].value_counts().head(5).to_dict()
        }
        
        return summary