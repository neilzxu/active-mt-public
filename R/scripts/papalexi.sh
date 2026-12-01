#!/bin/bash
set -euo pipefail
# Script to generate all visualizations from the Papalexi dataset

# Set the base directory
BASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$BASE_DIR"

echo "Generating Papalexi dataset visualizations..."

# Run the P-value analysis script
echo "Running lpdens_2SLSpci2s.R - Generating QQ plots and histograms..."
cd "$BASE_DIR/papalexi"
Rscript lpdens_2SLSpci2s.R

# Run the computation time analysis script
echo "Running computation_time.R - Generating time comparison plots..."
cd "$BASE_DIR/papalexi"
Rscript computation_time.R

echo "All visualizations generated successfully in $BASE_DIR/figures/papalexi/"

# List the generated files
echo "Generated files:"
ls -la "$BASE_DIR/figures/papalexi/"

