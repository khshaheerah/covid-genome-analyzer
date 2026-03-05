#!/usr/bin/env python3
"""
Main script for COVID-19 Genome Variant Analyzer
"""

import os
import argparse
import logging
from src.sequence_analyzer import SequenceAnalyzer
from src.variant_detector import VariantDetector
from src.visualization import GenomeVisualizer

logging.basicConfig(level=logging.INFO, 
                   format='%(asctime)s - %(name)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

def main():
    parser = argparse.ArgumentParser(description='COVID-19 Genome Variant Analyzer')
    parser.add_argument('--fasta', type=str, default='data/sample_sequences.fasta',
                       help='Path to FASTA file')
    parser.add_argument('--metadata', type=str, default='data/metadata.csv',
                       help='Path to metadata CSV file')
    parser.add_argument('--output', type=str, default='results',
                       help='Output directory for results')
    
    args = parser.parse_args()
    
    # Create output directory
    os.makedirs(args.output, exist_ok=True)
    
    try:
        # Initialize analyzer
        logger.info("Loading sequence data...")
        analyzer = SequenceAnalyzer(args.fasta, args.metadata)
        
        # Get basic statistics
        logger.info("Calculating sequence statistics...")
        stats = analyzer.get_sequence_stats()
        stats.to_csv(os.path.join(args.output, 'sequence_stats.csv'), index=False)
        logger.info(f"Statistics saved to {args.output}/sequence_stats.csv")
        
        # Calculate GC content
        logger.info("Calculating GC content...")
        gc_content = analyzer.calculate_gc_content()
        
        # Find motifs (e.g., transcription regulatory sequences)
        logger.info("Searching for common motifs...")
        motifs = analyzer.find_motifs("AAACCAA")  # Example motif
        if motifs:
            logger.info(f"Found motif in {len(motifs)} sequences")
        
        # Detect variants
        logger.info("Detecting variants...")
        detector = VariantDetector(analyzer)
        variants = detector.detect_variants()
        
        if not variants.empty:
            variants.to_csv(os.path.join(args.output, 'variants.csv'), index=False)
            logger.info(f"Found {len(variants)} variants")
            
            # Find consensus mutations
            consensus = detector.get_consensus_mutations(variants, min_samples=2)
            consensus.to_csv(os.path.join(args.output, 'consensus_mutations.csv'), 
                           index=False)
            
            # Identify lineage markers
            if analyzer.metadata is not None:
                markers = detector.identify_lineage_markers(variants)
                logger.info(f"Identified lineage markers: {markers}")
        
        # Create visualizations
        logger.info("Generating visualizations...")
        visualizer = GenomeVisualizer()
        
        # Plot GC content
        visualizer.plot_gc_content(gc_content, analyzer.metadata,
                                  save_path=os.path.join(args.output, 'gc_content.png'))
        
        # Plot variant summary
        if not variants.empty:
            visualizer.plot_variant_summary(variants,
                                          save_path=os.path.join(args.output, 'variant_summary.png'))
        
        # Plot lineage comparison
        if analyzer.metadata is not None and not variants.empty:
            visualizer.plot_lineage_comparison(variants, analyzer.metadata,
                                             save_path=os.path.join(args.output, 'lineage_comparison.png'))
        
        logger.info("Analysis complete! Results saved in 'results' directory")
        
    except Exception as e:
        logger.error(f"Error during analysis: {e}")
        raise

if __name__ == "__main__":
    main()