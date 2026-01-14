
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
PFAM_SEARCH_DIRECTORY = snakemake.params.pfam_search_directory
TIGRFAM_SEARCH_DIRECTORY = snakemake.params.tigrfam_search_directory
HMMS_AND_NAMES = snakemake.params.hmms_and_names
OUTPUT_DIR = snakemake.params.output_dir
LOGS_DIR = snakemake.params.logs_dir
NUM_THREADS = snakemake.threads
OUTPUT_FILE = snakemake.output[0]

logger.info('\n\n\ntest\n\n\n')

# functions
# ---------
def process_a_genome(pfam_search, tigrfam_search, hmms_and_names, output, log, genome):
    logger.debug("Processing genome: " + genome)

    pathlib.Path(os.path.dirname(output)).mkdir(parents=True, exist_ok=True)
    pathlib.Path(os.path.dirname(log)).mkdir(parents=True, exist_ok=True)

    cmd = "python scripts/get_matches_no_dup.py " \
        "--pfam-search {} ".format(pfam_search) + \
        "--tigrfam-search {} ".format(tigrfam_search) + \
        "--hmm-list {} ".format(hmms_and_names) + \
        "--output {} ".format(output) + \
        "&> {}".format(log)
    extern.run(cmd)


# main
# ----
def main():
    logger.info("Processing {} genomes with {} threads".format(len(GENOMES), NUM_THREADS))

    # Prepare parameters for parallel execution
    param_sets = []
    for genome in GENOMES:
        pfam_search = os.path.join(PFAM_SEARCH_DIRECTORY, f"{genome}.tsv")
        tigrfam_search = os.path.join(TIGRFAM_SEARCH_DIRECTORY, f"{genome}.tsv")
        output_tsv = os.path.join(OUTPUT_DIR, f"{genome}.fam")
        log = os.path.join(LOGS_DIR, f"{genome}_matching.log")
        param_sets.append((pfam_search, tigrfam_search, HMMS_AND_NAMES, output_tsv, log, genome))

    # Use joblib for parallel processing
    Parallel(n_jobs=NUM_THREADS, backend='threading')(
        delayed(process_a_genome)(*params) for params in param_sets
    )

    logger.info('done')

    # touch output file
    with open(OUTPUT_FILE, 'w') as _: pass


if __name__ == '__main__':
    main()
