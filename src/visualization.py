#!/usr/bin/env python3
"""
Visualization module for genomic data
"""

import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd
from typing import Dict, List
import numpy as np

class GenomeVisualizer:
    """Class for creating visualizations of genomic data"""
    
    def __init__(self, style='seaborn-v0_8-darkgrid'):
        """Initialize with plotting style"""
        plt.style.use(style)
        self.colors = sns.color_palette("husl", 8)
    
    def plot_gc_content(self, gc_data: Dict[str, float], 
                        metadata: pd.DataFrame = None, 
                        save_path: str = None):
        """
        Plot GC content distribution
        
        Args:
            gc_data: Dictionary with sequence IDs and GC content
            metadata: Optional metadata for coloring
            save_path: Path to save the figure
        """
        fig, axes = plt.subplots(1, 2, figsize=(14, 5))
        
        # Convert to DataFrame for easier plotting
        df_gc = pd.DataFrame(list(gc_data.items()), 
                            columns=['sequence_id', 'gc_content'])
        
        # Bar plot
        ax1 = axes[0]
        if metadata is not None and 'variant' in metadata.columns:
            # Merge with metadata for coloring
            df_gc = df_gc.merge(metadata[['sample_id', 'variant']], 
                               left_on='sequence_id', 
                               right_on='sample_id',
                               how='left')
            
            # Group by variant
            for i, (variant, group) in enumerate(df_gc.groupby('variant')):
                ax1.bar(range(len(group)), group['gc_content'], 
                       label=variant, color=self.colors[i % len(self.colors)],
                       alpha=0.7)
                ax1.set_xticks(range(len(group)))
                ax1.set_xticklabels(group['sequence_id'], rotation=45, ha='right')
        else:
            ax1.bar(df_gc['sequence_id'], df_gc['gc_content'], 
                   color=self.colors[0], alpha=0.7)
            ax1.set_xticklabels(df_gc['sequence_id'], rotation=45, ha='right')
        
        ax1.set_ylabel('GC Content (%)')
        ax1.set_title('GC Content by Sequence')
        ax1.legend()
        ax1.grid(True, alpha=0.3)
        
        # Distribution plot
        ax2 = axes[1]
        ax2.hist(df_gc['gc_content'], bins=10, color=self.colors[1], 
                edgecolor='black', alpha=0.7)
        ax2.set_xlabel('GC Content (%)')
        ax2.set_ylabel('Frequency')
        ax2.set_title('GC Content Distribution')
        ax2.grid(True, alpha=0.3)
        
        plt.tight_layout()
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.show()
    
    def plot_variant_summary(self, variant_df: pd.DataFrame, 
                             save_path: str = None):
        """
        Plot summary of detected variants
        
        Args:
            variant_df: DataFrame with variant information
            save_path: Path to save the figure
        """
        if variant_df.empty:
            print("No variants to plot")
            return
        
        fig, axes = plt.subplots(2, 2, figsize=(14, 10))
        
        # 1. Variants per sample
        ax1 = axes[0, 0]
        sample_counts = variant_df['sample_id'].value_counts()
        ax1.bar(range(len(sample_counts)), sample_counts.values, 
               color=self.colors[2], alpha=0.7)
        ax1.set_xticks(range(len(sample_counts)))
        ax1.set_xticklabels(sample_counts.index, rotation=45, ha='right')
        ax1.set_ylabel('Number of Variants')
        ax1.set_title('Variants per Sample')
        ax1.grid(True, alpha=0.3)
        
        # 2. Mutation types (if available)
        ax2 = axes[0, 1]
        if 'type' in variant_df.columns:
            type_counts = variant_df['type'].value_counts()
            ax2.pie(type_counts.values, labels=type_counts.index, 
                   autopct='%1.1f%%', colors=self.colors)
            ax2.set_title('Mutation Types')
        
        # 3. Variants by position
        ax3 = axes[1, 0]
        if 'position' in variant_df.columns:
            ax3.hist(variant_df['position'], bins=30, 
                    color=self.colors[3], edgecolor='black', alpha=0.7)
            ax3.set_xlabel('Genome Position')
            ax3.set_ylabel('Frequency')
            ax3.set_title('Variant Distribution Along Genome')
            ax3.grid(True, alpha=0.3)
        
        # 4. Top mutations
        ax4 = axes[1, 1]
        top_muts = variant_df['mutation'].value_counts().head(10)
        ax4.barh(range(len(top_muts)), top_muts.values, 
                color=self.colors[4], alpha=0.7)
        ax4.set_yticks(range(len(top_muts)))
        ax4.set_yticklabels(top_muts.index)
        ax4.set_xlabel('Count')
        ax4.set_title('Top 10 Most Frequent Mutations')
        ax4.grid(True, alpha=0.3)
        
        plt.tight_layout()
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.show()
    
    def plot_lineage_comparison(self, variant_df: pd.DataFrame, 
                                metadata: pd.DataFrame,
                                save_path: str = None):
        """
        Compare variants across different lineages
        
        Args:
            variant_df: DataFrame with variant information
            metadata: Metadata with lineage information
            save_path: Path to save the figure
        """
        if metadata is None or 'variant' not in metadata.columns:
            print("Lineage information not available in metadata")
            return
        
        # Merge variants with lineage info
        df = variant_df.merge(metadata[['sample_id', 'variant']], 
                             on='sample_id', how='left')
        
        # Create heatmap data
        pivot_data = df.pivot_table(
            index='mutation',
            columns='variant',
            aggfunc='size',
            fill_value=0
        )
        
        if pivot_data.empty:
            print("No data for heatmap")
            return
        
        fig, ax = plt.subplots(figsize=(12, max(6, len(pivot_data) * 0.3)))
        
        sns.heatmap(pivot_data, annot=True, fmt='d', cmap='YlOrRd', 
                   cbar_kws={'label': 'Count'}, ax=ax)
        
        ax.set_xlabel('Lineage')
        ax.set_ylabel('Mutation')
        ax.set_title('Mutation Presence Across Lineages')
        
        plt.tight_layout()
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.show()