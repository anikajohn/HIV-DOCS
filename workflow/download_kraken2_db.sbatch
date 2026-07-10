#!/bin/bash
#SBATCH --job-name="download_kraken2_db"
#SBATCH --mail-user="user@example.com"
#SBATCH --mail-type=END
#SBATCH --mail-type=BEGIN
#SBATCH --mem-per-cpu=8000
#SBATCH --cpus-per-task=4
#SBATCH --time=24:00:00

# Downloads and extracts the pre-built Kraken2 "Standard" database that the
# kraken2_db config key (see workflow/README.md) points to. Run this from
# inside the directory that should become that kraken2_db path, e.g.:
#   mkdir -p standard_db && cd standard_db
#   sbatch ../download_kraken2_db.sbatch

set -euo pipefail

DB_URL="https://genome-idx.s3.amazonaws.com/kraken/k2_standard_20250714.tar.gz"
DB_ARCHIVE=$(basename "$DB_URL")

echo "Downloading Kraken2 standard database from $DB_URL..."
wget -c "$DB_URL"

echo "Extracting $DB_ARCHIVE..."
tar -xvzf "$DB_ARCHIVE"

echo "Removing archive to free up space..."
rm -f "$DB_ARCHIVE"

echo "Kraken2 database ready in $(pwd)"
du -sh .
