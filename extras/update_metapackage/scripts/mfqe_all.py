
# init
# ----
import os
import pathlib
import extern
from joblib import Parallel, delayed

# logging init
# ------------
from log_config import configure_logger

logger_name = os.path.splitext(os.path.basename(__file__))[0]
logger = configure_logger(logger_name)

# snakefile parameters
# --------------------
GENOMES = snakemake.params.genome_ids
FAM_DIRECTORY = snakemake.params.fam_directory
OUTPUT_DIR = snakemake.params.output_dir
LOGS_DIR = snakemake.params.logs_dir
NUM_THREADS = snakemake.threads
OUTPUT_FILE = snakemake.output[0]
GTDB_PROTEIN_FAA_REPS = snakemake.config['gtdb_protein_faa_reps']
GENOME_IS_COMPRESSED = snakemake.config.get('compressed_genome_data', False)


# functions
# ---------
def process_a_genome(fasta, fam, output, log, genome, genome_is_compressed):
    logger.debug("Processing genome: " + genome)

    pathlib.Path(os.path.dirname(output)).mkdir(parents=True, exist_ok=True)
    pathlib.Path(os.path.dirname(log)).mkdir(parents=True, exist_ok=True)

    if genome_is_compressed:
        input_fasta = '<(zcat {})'.format(fasta)
    else:
        input_fasta = fasta

    cmd = "cut -f1 {} |mfqe ".format(fam) + \
        "--input-fasta {} ".format(input_fasta) + \
        "--sequence-name-lists /dev/stdin " + \
        "--output-fasta-files {} ".format(output) + \
        "--output-uncompressed " + \
        "&> {}".format(log)
    extern.run(cmd)


# main
# ----
def main():
    logger.info("Processing {} genomes with {} threads".format(len(GENOMES), NUM_THREADS))

    # Prepare parameters for parallel execution
    param_sets = []
    for genome in GENOMES:
        fasta = os.path.join(GTDB_PROTEIN_FAA_REPS, genome)
        fam = os.path.join(FAM_DIRECTORY, genome + ".fam")
        output = os.path.join(OUTPUT_DIR, genome)
        log = os.path.join(LOGS_DIR, f"{genome}_mfqe.log")
        param_sets.append((fasta, fam, output, log, genome, GENOME_IS_COMPRESSED))

    # Use joblib for parallel processing
    Parallel(n_jobs=NUM_THREADS, backend='threading')(
        delayed(process_a_genome)(*params) for params in param_sets
    )

    logger.info('done')

    # touch output file
    with open(OUTPUT_FILE, 'w') as _: pass


if __name__ == '__main__':
    main()
