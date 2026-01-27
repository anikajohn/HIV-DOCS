#!/bin/bash
#SBATCH --job-name="download_nt_core"
#SBATCH --mail-user="anika.john@bsse.ethz.ch"
#SBATCH --mail-type=END
#SBATCH --mail-type=BEGIN
#SBATCH --mem-per-cpu=8000
#SBATCH --cpus-per-task=4     
#SBATCH --time=24:00:00

# Define database directory
DB_DIR="../../NCBI_nt_DB2"
CORE_NT_DIR="$DB_DIR/core_nt"
REFSEQ_RNA_DIR="$DB_DIR/refseq_rna"

# Create database directories if they don't exist
echo "Creating database directories..."
mkdir -p $CORE_NT_DIR
mkdir -p $REFSEQ_RNA_DIR

# Navigate to core_nt database directory
cd $CORE_NT_DIR

echo "Starting download of BLAST core nucleotide database..."
echo "Current directory: $(pwd)"

# Download core nucleotide database
echo "Downloading core_nt database..."
update_blastdb.pl --decompress core_nt

# Check if download was successful
if [ $? -eq 0 ]; then
    echo "core_nt database downloaded successfully!"
    echo "Database files:"
    ls -lh core_nt.*
else
    echo "core_nt download failed. Check network connection and permissions."
    # Continue anyway to download RefSeq RNA
fi

echo "Core_nt database download complete!"
echo "Core_nt database directory size:"
du -sh .

# Now download RefSeq RNA database
echo ""
echo "========================================="
echo "Starting download of RefSeq RNA database..."
echo "========================================="

# Navigate to refseq_rna database directory
cd $REFSEQ_RNA_DIR
echo "Current directory: $(pwd)"

# Download RefSeq RNA database
echo "Downloading refseq_rna database..."
update_blastdb.pl --decompress refseq_rna

# Check if download was successful
if [ $? -eq 0 ]; then
    echo "refseq_rna database downloaded successfully!"
    echo "Database files:"
    ls -lh refseq_rna.*
else
    echo "refseq_rna download failed. Check network connection and permissions."
    exit 1
fi

echo "Database download complete!"
echo "Total database directory size:"
du -sh .

