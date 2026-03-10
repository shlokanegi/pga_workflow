#!/usr/bin/env python3
"""
Calculate summary statistics from analysePaf CSV output.

Input: CSV file from analysePaf (e.g. fasta_analysepaf.csv)
Output: Summary statistics CSV with averages and medians for:
- Identity, Mismatch rate, Insert rate, Delete rate
- Identity Q, Mismatch Q, Insert Q, Delete Q
"""

import sys
import argparse
import csv
import statistics
import os
from typing import List, Dict


def parse_csv(csv_file: str) -> Dict[str, List[float]]:
    """
    Parse the analysePaf CSV file and extract relevant statistics.
    
    Args:
        csv_file: Path to the CSV file
    
    Returns:
        Dictionary mapping metric names to lists of values
    """
    stats = {
        'Identity': [],
        'Mismatch rate': [],
        'Insert rate': [],
        'Delete rate': [],
        'Identity Q': [],
        'Mismatch Q': [],
        'Insert Q': [],
        'Delete Q': []
    }
    
    with open(csv_file, 'r') as f:
        reader = csv.DictReader(f)
        
        for row in reader:
            # Extract values, handling empty strings
            try:
                if row.get('Identity', '').strip():
                    stats['Identity'].append(float(row['Identity']))
            except (ValueError, KeyError):
                pass
            
            try:
                if row.get('Mismatch rate', '').strip():
                    stats['Mismatch rate'].append(float(row['Mismatch rate']))
            except (ValueError, KeyError):
                pass
            
            try:
                if row.get('Insert rate', '').strip():
                    stats['Insert rate'].append(float(row['Insert rate']))
            except (ValueError, KeyError):
                pass
            
            try:
                if row.get('Delete rate', '').strip():
                    stats['Delete rate'].append(float(row['Delete rate']))
            except (ValueError, KeyError):
                pass
            
            try:
                if row.get('Identity Q', '').strip():
                    stats['Identity Q'].append(float(row['Identity Q']))
            except (ValueError, KeyError):
                pass
            
            try:
                if row.get('Mismatch Q', '').strip():
                    stats['Mismatch Q'].append(float(row['Mismatch Q']))
            except (ValueError, KeyError):
                pass
            
            try:
                if row.get('Insert Q', '').strip():
                    stats['Insert Q'].append(float(row['Insert Q']))
            except (ValueError, KeyError):
                pass
            
            try:
                if row.get('Delete Q', '').strip():
                    stats['Delete Q'].append(float(row['Delete Q']))
            except (ValueError, KeyError):
                pass
    
    return stats


def calculate_statistics(stats: Dict[str, List[float]]) -> Dict[str, Dict[str, float]]:
    """
    Calculate average and median for each metric.
    
    Args:
        stats: Dictionary mapping metric names to lists of values
    
    Returns:
        Dictionary mapping metric names to dictionaries with 'average' and 'median' keys
    """
    results = {}
    
    for metric, values in stats.items():
        if not values:
            results[metric] = {'average': float('nan'), 'median': float('nan')}
            continue
        
        try:
            avg = statistics.mean(values)
        except statistics.StatisticsError:
            avg = float('nan')
        
        try:
            median = statistics.median(values)
        except statistics.StatisticsError:
            median = float('nan')
        
        results[metric] = {
            'average': avg,
            'median': median
        }
    
    return results


def write_summary_csv(results: Dict[str, Dict[str, float]], output_file: str):
    """
    Write summary statistics to CSV file.
    
    Args:
        results: Dictionary with statistics results
        output_file: Output CSV file path
    """
    # Create output directory if it doesn't exist
    output_dir = os.path.dirname(output_file)
    if output_dir and not os.path.exists(output_dir):
        os.makedirs(output_dir, exist_ok=True)
    
    with open(output_file, 'w', newline='') as f:
        writer = csv.writer(f)
        
        # Write header
        writer.writerow(['Metric', 'Average', 'Median'])
        
        # Write data
        for metric in ['Identity', 'Mismatch rate', 'Insert rate', 'Delete rate',
                      'Identity Q', 'Mismatch Q', 'Insert Q', 'Delete Q']:
            if metric in results:
                avg = results[metric]['average']
                median = results[metric]['median']
                
                # Format values based on metric type, handling NaN
                if metric == 'Identity':
                    # Identity: 4 decimal places
                    avg_str = f"{avg:.4f}" if not (avg != avg) else "NA"
                    median_str = f"{median:.4f}" if not (median != median) else "NA"
                elif 'Q' in metric:
                    # Q values: 1 decimal place
                    avg_str = f"{avg:.1f}" if not (avg != avg) else "NA"
                    median_str = f"{median:.1f}" if not (median != median) else "NA"
                else:
                    # Rates: scientific notation
                    avg_str = f"{avg:.6e}" if not (avg != avg) else "NA"
                    median_str = f"{median:.6e}" if not (median != median) else "NA"
                
                writer.writerow([metric, avg_str, median_str])


def main():
    parser = argparse.ArgumentParser(
        description='Calculate summary statistics from analysePaf CSV output'
    )
    parser.add_argument('-i', '--input', type=str, required=True,
                        help='Path to analysePaf CSV file')
    parser.add_argument('-o', '--output', type=str, required=True,
                        help='Output CSV file path for summary statistics')
    
    args = parser.parse_args()
    
    # Parse CSV file
    print(f"Parsing CSV file: {args.input}", file=sys.stderr)
    stats = parse_csv(args.input)
    
    # Print number of records found for each metric
    for metric, values in stats.items():
        print(f"Found {len(values)} records for {metric}", file=sys.stderr)
    
    # Calculate statistics
    print("Calculating statistics...", file=sys.stderr)
    results = calculate_statistics(stats)
    
    # Write output
    print(f"Writing summary statistics to: {args.output}", file=sys.stderr)
    write_summary_csv(results, args.output)
    
    # Print summary to stderr
    print("\nSummary Statistics:", file=sys.stderr)
    print("=" * 60, file=sys.stderr)
    print(f"{'Metric':<20} {'Average':<20} {'Median':<20}", file=sys.stderr)
    print("-" * 60, file=sys.stderr)
    for metric in ['Identity', 'Mismatch rate', 'Insert rate', 'Delete rate',
                   'Identity Q', 'Mismatch Q', 'Insert Q', 'Delete Q']:
        if metric in results:
            avg = results[metric]['average']
            median = results[metric]['median']
            
            # Format values based on metric type, handling NaN
            if metric == 'Identity':
                # Identity: 4 decimal places
                avg_str = f"{avg:.4f}" if not (avg != avg) else "NA"
                median_str = f"{median:.4f}" if not (median != median) else "NA"
            elif 'Q' in metric:
                # Q values: 1 decimal place
                avg_str = f"{avg:.1f}" if not (avg != avg) else "NA"
                median_str = f"{median:.1f}" if not (median != median) else "NA"
            else:
                # Rates: scientific notation
                avg_str = f"{avg:.6e}" if not (avg != avg) else "NA"
                median_str = f"{median:.6e}" if not (median != median) else "NA"
            
            print(f"{metric:<20} {avg_str:<20} {median_str:<20}", file=sys.stderr)
    
    print("Done!", file=sys.stderr)


if __name__ == '__main__':
    main()
