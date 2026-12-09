#!/usr/bin/env python3
# [py3] Python 3 / pandas 2 port of the DEPICT driver (original: perslab/depict@0133ea9, Python 2.7).
#       Tags: [py3] mechanical port, [fix] deliberate behaviour fix, [win] native Windows support.
#       See depict/CHANGES_py3.md. The Python 2 version is recoverable from git history and from original/.

import warnings
warnings.filterwarnings("ignore")
import os, sys, logging, configparser, argparse  # [py3] ConfigParser -> configparser; dropped unused pdb, subprocess
from pathlib import Path
import pandas as pd

# Read path to config file
parser = argparse.ArgumentParser(description='DEPICT')
parser.add_argument('cfg_file', metavar='DEPICT configuration file', type=str, help='DEPICT configuration file, all user inputs are specified in this file')
args = parser.parse_args()


# Paths
# [win] install root via pathlib (the original split __file__ on '/'): <root>/src/python/depict.py -> <root>
depict_path = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))  # [py3] explicit, also works under 'python -P'
from depict_library import write_depict_loci, write_plink_input, run_depict, DepictError, py2_float_str, \
	background_loci_dir_path, check_background_loci, check_plink_version, set_clumping_engine, clumping_tag


# [win] 'data/...' (or 'data\...') config paths are relative to the DEPICT install root; other paths are used as given
def resolve_path(value):
	if value.startswith("data/") or value.startswith("data\\"):
		return os.path.normpath(str(depict_path / value))
	return os.path.normpath(value) if value != '' else value  # [win] consistent separators in paths and logs


# Parse the config file
# [py3] interpolation=None: Python 3's default '%' interpolation would break values containing '%';
#       strict=False keeps Python 2's tolerance for duplicate keys (last one wins).
cfg = configparser.ConfigParser(interpolation=None, strict=False)
cfg_file_found = cfg.read(args.cfg_file)
if not cfg_file_found:  # [fix] the original silently continued and failed later with NoSectionError
	sys.exit("Exiting: configuration file {} not found or unreadable".format(args.cfg_file))


# [fix] optional keys with defaults
def cfg_get_optional(section, key, default):
	value = cfg.get(section, key, fallback='').strip()
	return value if value != '' else default


analysis_path = os.path.normpath(cfg.get("PATHS", 'analysis_path'))  # [win] consistent separators
step_write_depict_loci = cfg.getboolean("DEPICT SETTINGS", "step_construct_depict_loci")
step_depict_geneprio = cfg.getboolean("DEPICT SETTINGS", "step_depict_geneprio")
step_depict_gsea = cfg.getboolean("DEPICT SETTINGS", "step_depict_gsea")
step_depict_tissueenrichment = cfg.getboolean("DEPICT SETTINGS", "step_depict_tissueenrichment")


# GWAS summary statistics input file parameters (only autosomal SNPs are included)
association_pvalue_cutoff = cfg.getfloat("GWAS FILE SETTINGS", 'association_pvalue_cutoff')
filename = cfg.get("GWAS FILE SETTINGS", 'gwas_summary_statistics_file')
label = cfg.get("GWAS FILE SETTINGS", 'label_for_output_files')
pvalue_col_name = cfg.get("GWAS FILE SETTINGS", 'pvalue_col_name')
marker_col_name = cfg.get("GWAS FILE SETTINGS", 'marker_col_name') if cfg.get("GWAS FILE SETTINGS", 'marker_col_name') != '' else None
chr_col_name = cfg.get("GWAS FILE SETTINGS", 'chr_col_name') if cfg.get("GWAS FILE SETTINGS", 'chr_col_name') != '' else None
pos_col_name = cfg.get("GWAS FILE SETTINGS", 'pos_col_name') if cfg.get("GWAS FILE SETTINGS", 'pos_col_name') != '' else None
sep = cfg.get("GWAS FILE SETTINGS", 'separator')


# PLINK and genotype files
plink_executable = cfg.get("PLINK SETTINGS", 'plink_executable')
genotype_data_plink_prefix = resolve_path(cfg.get("PLINK SETTINGS", 'genotype_data_plink_prefix'))
plink_clumping_snp_column_header = cfg.get("PLINK SETTINGS", 'plink_clumping_snp_column_header')
association_pvalue_cutoff_column_header = cfg.get("PLINK SETTINGS", 'association_pvalue_cutoff_column_header')
plink_clumping_distance = cfg.getint("PLINK SETTINGS", 'plink_clumping_distance')
plink_clumping_r2 = cfg.getfloat("PLINK SETTINGS", 'plink_clumping_r2')
# [plink2] optional clumping engine (default plink1.9 = original); see set_clumping_engine in depict_library.py
set_clumping_engine(cfg_get_optional("PLINK SETTINGS", "clumping_engine", "plink1.9"),
	cfg_get_optional("PLINK SETTINGS", "plink2_executable", None),
	cfg_get_optional("PLINK SETTINGS", "plink2_clump_r2", "unphased"),
	int(cfg_get_optional("PLINK SETTINGS", "plink2_memory_mb", "4000")))

# Locus construction paramenters
collection_file = resolve_path(cfg.get("MISC SETTINGS", 'collection_file'))
locus_file = os.path.join(analysis_path, "%s_loci.txt" % label)
number_random_runs = cfg.getint("MISC SETTINGS", 'number_random_runs')
background_plink_clumping_pvalue = cfg.getfloat("MISC SETTINGS", 'background_plink_clumping_pvalue')
background_data_path = resolve_path(cfg.get("MISC SETTINGS", "background_data_path"))
# [fix] null GWAS prefix configurable (new optional key null_gwas_prefix); default = original hardcoded prefix
null_gwas_prefix = resolve_path(cfg_get_optional("MISC SETTINGS", "null_gwas_prefix",
	os.path.join(background_data_path, "null_gwas", "dgi_1kg_hg19_null")))
req_fraction_of_background_files = cfg.getfloat("MISC SETTINGS", 'req_fraction_of_background_files')


# DEPICT parameters
# [fix] Java executable configurable (new optional key java_executable in [MISC SETTINGS], default "java")
java_executable = cfg_get_optional("MISC SETTINGS", "java_executable", "java")
depict_jar = str(depict_path / "src" / "java" / "dist" / "Depict.jar")
ncores = cfg.getint("MISC SETTINGS", 'number_of_threads')
heap_size_in_mb = cfg.getint("MISC SETTINGS", 'heap_size_in_mb')
max_top_genes_for_gene_set = cfg.getint("MISC SETTINGS", 'max_top_genes_for_gene_set')
nr_repititions = cfg.getint("MISC SETTINGS", 'nr_repititions')
nr_permutations = cfg.getint("MISC SETTINGS", 'nr_permutations')
# [seed] optional fixed seed for the Java step's null-locus sampling (new optional key random_seed in [MISC SETTINGS]).
#        Empty or absent = unseeded, as the original (results differ slightly between runs). Passed as -Ddepict.seed.
random_seed = cfg_get_optional("MISC SETTINGS", "random_seed", "").strip()
if random_seed:
	try:
		int(random_seed)
	except ValueError:
		sys.exit("random_seed in [MISC SETTINGS] must be an integer, not {!r}".format(random_seed))
mhc_start_bp = cfg.getint("MISC SETTINGS", 'mhc_start_bp')
mhc_end_bp = cfg.getint("MISC SETTINGS", 'mhc_end_bp')
reconstituted_genesets_file = resolve_path(cfg.get("MISC SETTINGS", "reconstituted_genesets_file"))
tissue_expression_file = resolve_path(cfg.get("MISC SETTINGS", "tissue_expression_file"))
tissue_mapping_file = resolve_path(cfg.get("MISC SETTINGS", "tissue_mapping_file"))
depict_gene_annotation_file = resolve_path(cfg.get("MISC SETTINGS", "depict_gene_annotation_file"))
go_mapping_file = resolve_path(cfg.get("MISC SETTINGS", "go_mapping_file"))
mgi_mapping_file = resolve_path(cfg.get("MISC SETTINGS", "mgi_mapping_file"))
inweb_mapping_file = resolve_path(cfg.get("MISC SETTINGS", "inweb_mapping_file"))
eqtl_mapping_file = resolve_path(cfg.get("MISC SETTINGS", "eqtl_mapping_file"))
eqtl_file = resolve_path(cfg.get("MISC SETTINGS", "eqtl_file"))
prioritize_genes_outside_input_loci = cfg.getboolean("MISC SETTINGS", 'prioritize_genes_outside_input_loci')
leave_out_chr = cfg.get("MISC SETTINGS", 'leave_out_chr')
export_cofunc_and_exit = cfg.getboolean("MISC SETTINGS", 'export_cofunc_and_exit')
export_cofunc_type = cfg.get("MISC SETTINGS", 'export_cofunc_type')
export_cofunc_label = cfg.get("MISC SETTINGS", 'export_cofunc_label')


# Construct directory if it does not exist
if not os.path.exists(analysis_path):
	print("\nCreating directory were results will be saved ({})".format(analysis_path))
	os.makedirs(analysis_path)
else:
	print("\nWill store result files to {}".format(analysis_path))


# Logging and contact
log_file = os.path.join(analysis_path, '%s_log.txt' % label)
logging.basicConfig(filename=log_file, filemode='w', level=logging.INFO)
depict_contact_email = "tunepers@broadinstitute.org"


# Background loci folder
# [py3] no trailing '/' (paths are joined with os.path.join); rsq uses Python 2 float formatting ("0.1")
background_loci_dir_suffix = "nperm{numruns}_kb{dis}_rsq{rsq}_mhc{mhcsta}-{mhcend}_col{collection}".format(
	numruns=number_random_runs,
	dis=plink_clumping_distance,
	rsq=py2_float_str(plink_clumping_r2),
	mhcsta=mhc_start_bp,
	mhcend=mhc_end_bp,
	collection=os.path.basename(collection_file.replace("\\", "/")).replace(".txt.gz", "").replace('_', '-')) \
	+ clumping_tag()  # [win] basename instead of split("/"); [plink2] engine tag (empty for plink1.9)


def main():
	# Read PLINK index SNPs and write DEPICT locus file
	if step_write_depict_loci:
		check_plink_version(plink_executable)  # [fix] fail fast on a wrong PLINK (e.g. PuTTY plink.exe)
		map_log = write_plink_input(analysis_path, filename, label, marker_col_name, pvalue_col_name, chr_col_name, pos_col_name, sep, genotype_data_plink_prefix, association_pvalue_cutoff)
		logging.info(map_log)

		loci_log = write_depict_loci(analysis_path, label, association_pvalue_cutoff, collection_file, depict_gene_annotation_file, locus_file, mhc_start_bp, mhc_end_bp, plink_executable, genotype_data_plink_prefix, plink_clumping_distance, plink_clumping_r2, "%s_depict.tab" % label, number_random_runs, background_plink_clumping_pvalue, plink_clumping_snp_column_header, association_pvalue_cutoff_column_header, null_gwas_prefix, depict_contact_email, req_fraction_of_background_files, background_loci_dir_suffix, background_data_path)
		logging.info(loci_log)

	# Run DEPICT
	if step_depict_geneprio or step_depict_gsea or step_depict_tissueenrichment:

		# Check that locus file exists and get the number of loci
		if os.path.isfile(locus_file):
			n_loci = pd.read_csv(locus_file, sep='\t').shape[0]  # [fix] sep='\t' (the original read the TSV as CSV)
			background_loci_dir = background_loci_dir_path(background_data_path, n_loci, background_loci_dir_suffix)
		else:
			raise DepictError("Locus file ({}) not found. Please make sure DEPICT loci have been constructed.".format(locus_file))

		# [fix] never start Java without a usable background pool (Java loops forever on an empty pool)
		check_background_loci(background_loci_dir, number_random_runs, req_fraction_of_background_files, depict_contact_email)

		logging.info("Random seed for the Java step: {}".format(random_seed if random_seed else "none (unseeded; results vary slightly between runs)"))
		print("\nRandom seed for the Java step: {}".format(random_seed if random_seed else "none (unseeded)"))
		depict_log_out, depict_log_err = run_depict(java_executable, depict_jar, background_loci_dir, locus_file, label, step_depict_geneprio, step_depict_gsea, step_depict_tissueenrichment, ncores, analysis_path, reconstituted_genesets_file, depict_gene_annotation_file, tissue_expression_file, max_top_genes_for_gene_set, nr_repititions, nr_permutations, mhc_start_bp, mhc_end_bp, go_mapping_file, mgi_mapping_file, inweb_mapping_file, tissue_mapping_file, eqtl_mapping_file, eqtl_file, heap_size_in_mb, prioritize_genes_outside_input_loci, leave_out_chr, export_cofunc_and_exit, export_cofunc_type, export_cofunc_label, random_seed=random_seed or None)
		# [py3] log Java stdout/stderr as text (the original logged a tuple of byte strings)
		logging.info("DEPICT Java stdout:\n%s", depict_log_out)
		if depict_log_err:
			logging.info("DEPICT Java stderr:\n%s", depict_log_err)


if __name__ == "__main__":
	try:
		main()
	except DepictError as e:  # [fix] clear error message, logged, exit status 1
		logging.error(str(e))
		sys.stdout.flush()
		sys.stderr.write("\nERROR: {}\n".format(e))
		sys.exit(1)
