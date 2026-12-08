#!/bin/bash
#
# SLURM script to compress .fastq files using bgzip
#
# Set job name
#SBATCH --job-name=FastqCompress
#
# Request one CPU core and a minimum time for the job
# (Adjust resources based on your cluster's requirements and job size)
# Since bgzip -@ 8 is used, we'll request 8 cores.
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G            # Request 8 GB of memory
#SBATCH --time=72:00:00       # Set a maximum run time of 4 hours (HH:MM:SS)
#
# Specify the queue/partition (modify as needed)
#SBATCH --partition=compute
#
# Define output and error file names (optional but recommended)
#SBATCH --output=fastq_compress_%j.out
#SBATCH --error=fastq_compress_%j.err

# Load any necessary modules (e.g., for bgzip/htslib)
# If bgzip is not in your default PATH, uncomment and adjust:
# module load htslib/1.18 # Example module load command

echo "Starting FASTQ compression job..."
echo "Running on host: $(hostname)"
echo "Current directory: $(pwd)"
echo "Using $SLURM_CPUS_PER_TASK CPU cores for bgzip."

# The main compression loop
for f in *.fastq; do
    # Check if a file named ${f}.gz already exists
    if [ -f "$f" ]; then # Ensure the file exists before checking compressed status

        # Check if the compressed version exists
        if [ ! -f "${f}.gz" ]; then
            echo "Compressing $f ..."
            # -@ 8: Use 8 threads (matches --cpus-per-task)
            # -l 9: Use the highest compression level
            # "$f": The input file
            bgzip -@ "$SLURM_CPUS_PER_TASK" -l 9 "$f"
        else
            echo "Skipping $f (already compressed)"
        fi
    else
        echo "Warning: No *.fastq files found in the current directory."
        break # Exit the loop if *.fastq didn't match anything
    fi
done

echo "FASTQ compression job finished."
