#!/usr/bin/env python3
# [py3] Python 3 / pandas 2 port of the DEPICT driver library (original: perslab/depict@0133ea9,
#       Python 2.7 + pandas 0.24). Change tags used in comments:
#         [py3] mechanical Python 3 / pandas 2 port, no change in results
#         [fix] deliberate behaviour fix (documented in depict/CHANGES_py3.md)
#         [win] native Windows support
#       The Python 2 version is recoverable from git history and from original/.

import warnings
warnings.filterwarnings("ignore")
import sys, gzip, os, re, subprocess  # [py3] dropped unused pdb, math
import glob
from time import time
import pandas as pd
from intervaltree import Interval, IntervalTree


# [fix] All fatal problems are raised as DepictError (the driver logs them and exits with code 1)
#       instead of sys.exit() calls that sometimes exited with status 0.
class DepictError(RuntimeError):
	pass


# [py3] Python 2 str(float) used 12 significant digits ("%.12g"); Python 3 str() uses the shortest repr,
#       which can differ for computed values (e.g. relaxed p-value cutoffs). Use the Python 2 format so the
#       PLINK command lines and background directory names are byte-identical to the original.
def py2_float_str(x):
	return "%.12g" % x if isinstance(x, float) else str(x)


# [fix] Tail of a (possibly long) process output for error messages
def _tail(text, n_lines=25):
	lines = (text or "").strip().splitlines()
	return "\n".join(lines[-n_lines:])


# [fix] Run a subprocess as text, check the return code, raise a clear error including the stderr tail.
def run_checked(cmd, what):
	try:
		res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, stdin=subprocess.DEVNULL,
			text=True, errors="replace")
	except FileNotFoundError:
		raise DepictError("{} could not be started: executable not found: {}".format(what, cmd[0]))
	if res.returncode != 0:
		raise DepictError("{} failed with exit code {}.\nCommand: {}\n--- stderr (tail) ---\n{}\n--- stdout (tail) ---\n{}".format(
			what, res.returncode, " ".join('"{}"'.format(c) if " " in c else c for c in cmd),
			_tail(res.stderr), _tail(res.stdout)))
	return res.stdout, res.stderr


# [fix] Run DEPICT Java. If its main thread dies with an uncaught exception, the original Depict.jar never exits (its
# thread pool is not shut down), so the original driver waited forever (seen 2026-11-18: 23 h). Java's stdout/stderr go
# to files in the analysis folder; when stderr shows 'Exception in thread "main"' and Java is still alive 60 s later, it
# is killed and the error is raised with the stderr tail. Normal runs behave exactly as before.
def run_java_checked(cmd, what, workdir, poll_s=15, grace_s=60):
	import time as _t
	fo, fe = os.path.join(workdir, "depict_java_stdout.tmp"), os.path.join(workdir, "depict_java_stderr.tmp")
	try:
		with open(fo, "w", errors="replace") as so, open(fe, "w", errors="replace") as se:
			try:
				pr = subprocess.Popen(cmd, stdout=so, stderr=se, stdin=subprocess.DEVNULL, text=True)
			except FileNotFoundError:
				raise DepictError("{} could not be started: executable not found: {}".format(what, cmd[0]))
			seen = None
			while pr.poll() is None:
				_t.sleep(poll_s)
				if seen is None:
					with open(fe, errors="replace") as fh:
						if 'Exception in thread "main"' in fh.read():
							seen = _t.time()
				elif _t.time() - seen > grace_s:
					pr.kill(); pr.wait()
		out = open(fo, errors="replace").read(); err = open(fe, errors="replace").read()
	finally:
		for f in (fo, fe):
			if os.path.exists(f):
				os.remove(f)
	if pr.returncode != 0 or 'Exception in thread "main"' in err:
		raise DepictError("{} failed with exit code {}{}.\nCommand: {}\n--- stderr (tail) ---\n{}\n--- stdout (tail) ---\n{}".format(
			what, pr.returncode, " (killed after an uncaught exception in its main thread)" if 'Exception in thread "main"' in err else "",
			" ".join('"{}"'.format(c) if " " in c else c for c in cmd), _tail(err), _tail(out)))
	return out, err


# Read a file with a single column
def read_single_column_file(infilename):
	with open(infilename, 'r') as infile:
		return [line.strip() for line in infile]


# Function to translate separator
def get_separator(sep_symbol):
	sep = None
	if sep_symbol == 'tab':
		sep = '\t'
	elif sep_symbol == 'space':
		sep = ' '
	elif sep_symbol == 'comma':
		sep = ','
	elif sep_symbol == 'semicolon':
		sep = ';'
	else:
		raise DepictError("Please make sure your GWAS summary statistics file separator is specified correctly")
	return sep


# Function to build a nonoverlapping interval tree
def insert_interval(tree, begin, end, value):
	overlap = tree[begin:end]
	if len(overlap):  # If overlap, remove overlapping region(s) and add merged locus
		merged_intervall_begin = min(begin, min([a for (a, b, v) in overlap]))
		merged_intervall_end = max(end, max([b for (a, b, v) in overlap]))
		merged_intervall_tupple = [item for sublist in [v for (a, b, v) in overlap] for item in sublist]
		merged_intervall_tupple.append(value)
		tree.remove_overlap(begin, end)
		tree[merged_intervall_begin:merged_intervall_end] = merged_intervall_tupple
	else:  # Add interval
		tree[begin:end] = [value]
	return 1


# [py3] De-duplicate while keeping first-appearance order. The original joined a set() of gene IDs, whose
#       order was deterministic under Python 2 but is randomised per process under Python 3 (str hash
#       randomisation). Gene content is identical; only the order inside the ';'-separated list differs.
def _unique_in_order(items):
	return list(dict.fromkeys(items))


# Function to merge loci and return updated dataframe
def merge_loci(df):

	# Cluster the loci
	# [py3] .ix removed in pandas 1.0: positional access via .iloc (rows are addressed by position i throughout)
	bounds = df['locus_gene_boundaries'].tolist()
	tree = IntervalTree()
	for i in range(len(df)):
		insert_interval(tree, bounds[i][0] - 1, bounds[i][1] + 1, i)

	# Create new dataframe with overlapping loci
	# [py3] rows collected as records instead of growing a DataFrame with .ix (removed); the tree is iterated in
	#       sorted order and member positions are sorted so the output is deterministic (Python 2 iterated a set).
	records = []
	markers = []
	rows2drop = []
	for (start, end, overlapping_loci) in sorted(tree):
		if len(overlapping_loci) > 1:
			overlapping_loci = sorted(overlapping_loci)
			sub = df.iloc[overlapping_loci]
			markers.append(";".join(df.index[overlapping_loci]))
			genes_in_locus = _unique_in_order(
				";".join([(str(x) if not isinstance(x, float) else '') for x in sub['genes_in_locus']]).split(";"))
			genes_in_locus = [g for g in genes_in_locus if g != '']
			records.append({
				'snp_id': ";".join(sub['snp_id']),
				'locus_start': start,
				'locus_end': end,
				'gwas_pvalue': min(sub['gwas_pvalue']),
				'genes_in_locus': ";".join(genes_in_locus),
				'nearest_gene': ";".join(sub['nearest_gene']),
				'chr': sub['chr'].iloc[0],
			})
			rows2drop.extend(overlapping_loci)

	# Add merged locus and drop ovlerapping loci
	# [py3] DataFrame.append removed in pandas 2.0 -> pd.concat; [py3] fixed mixed tab/space indentation of
	#       'return df' (TabError in Python 3; in Python 2 it was at function level, as here)
	if not df.empty:
		drop = set(rows2drop)
		df = df.iloc[[i for i in range(len(df)) if i not in drop]]
		if records:
			df = pd.concat([df, pd.DataFrame(records, index=markers)])
	return df


# Function to identify and record HLA SNPs
def record_mhc_snps(df, log_dict, mhc_start, mhc_end):
	chrom = df['chr'].astype(int)  # [py3] explicit int comparison (original relied on pandas parsing chr as int)
	mhc_index = (chrom == 6) & (((df.locus_end > mhc_start) & (df.locus_end < mhc_end)) |
		((df.locus_start > mhc_start) & (df.locus_start < mhc_end)))
	if mhc_index.any():
		log_dict['snps_mhc'] = ';'.join(df.index[mhc_index])
	return mhc_index, log_dict


# Function to identify and record non-autosomal SNPs
# [fix] The original flagged loci whose chr string IS in '1'..'22' (inverted logic, harmless only because chr
#       was parsed as int so the test was always False). Now flags loci whose chr, compared as int, is NOT in 1..22.
def record_sex_chr_snps(df, log_dict):
	chrom = pd.to_numeric(df['chr'], errors='coerce')
	non_autosomal_index = ~chrom.isin(range(1, 23))
	if non_autosomal_index.any():
		log_dict['snps_non-autosomal'] = ';'.join(df.index[non_autosomal_index])
	return non_autosomal_index, log_dict


# Function to extend boundaries in case of partly overlapping genes
# [py3] gene boundaries passed as a dict {gene: (start, end)} instead of per-gene .ix lookups (same result, faster)
def get_locus_gene_boundaries(row, gene_bounds):
	locus_min = row.locus_start
	locus_max = row.locus_end
	locus_genes = row.nearest_gene.split(';')
	if not isinstance(row.genes_in_locus, float):  # If it is empty then then it is NaN which is a float
		locus_genes.extend(row.genes_in_locus.split(';'))
	for gene in set(locus_genes):
		if gene in gene_bounds:
			gene_start, gene_end = gene_bounds[gene]
			locus_min = gene_start if gene_start < locus_min else locus_min
			locus_max = gene_end if gene_end > locus_max else locus_max
		else:
			raise DepictError("{} not found in gene information file used for gene boundary computations".format(gene))
	return locus_min, locus_max


# [plink2] Clumping engine (new optional keys in [PLINK SETTINGS]: clumping_engine = plink1.9 | plink2,
#          plink2_executable, plink2_clump_r2 = phased | unphased, plink2_memory_mb). Default plink1.9 = original
#          behaviour. PLINK2 is used by the GRCh38 port: about 100x faster than PLINK 1.9 at the relaxed background
#          clumping cutoffs the 0.05 use case needs. 'phased' = r^2 from phased haplotypes (needs a .pgen; .bed stores
#          no phase), 'unphased' = genotype r^2 as in PLINK 1.9 (default since 2026-11-17: phased r^2 is lowered by phasing errors). Index sets differ from PLINK 1.9 by ~0.5% at 5e-4.
_ENGINE = {"engine": "plink1.9", "plink2": None, "phased": False, "memory_mb": 4000}


def set_clumping_engine(engine, plink2_executable=None, r2_mode="unphased", memory_mb=4000):
	engine = (engine or "plink1.9").strip().lower()
	r2_mode = (r2_mode or "unphased").strip().lower()
	if engine not in ("plink1.9", "plink2"):
		raise DepictError("clumping_engine must be plink1.9 or plink2, not {!r}".format(engine))
	if r2_mode not in ("phased", "unphased"):
		raise DepictError("plink2_clump_r2 must be phased or unphased, not {!r}".format(r2_mode))
	if engine == "plink2" and not plink2_executable:
		raise DepictError("clumping_engine = plink2 needs plink2_executable in [PLINK SETTINGS]")
	_ENGINE.update(engine=engine, plink2=plink2_executable, phased=(r2_mode == "phased"), memory_mb=int(memory_mb))


def clumping_engine():
	return _ENGINE["engine"]


# Suffix for background directories: empty for PLINK 1.9 (original names), engine and r^2 mode otherwise
def clumping_tag():
	if _ENGINE["engine"] == "plink1.9":
		return ""
	return "_clump-plink2-{}".format("phased" if _ENGINE["phased"] else "unphased")


def _check_plink2():
	exe = _ENGINE["plink2"]
	if exe in _checked_plink:
		return _checked_plink[exe]
	try:
		res = subprocess.run([exe, "--version"], stdout=subprocess.PIPE, stderr=subprocess.PIPE, stdin=subprocess.DEVNULL,
			text=True, errors="replace", timeout=300)
	except (FileNotFoundError, subprocess.TimeoutExpired):
		raise DepictError("PLINK 2 executable not usable: {} (set plink2_executable to the full path of plink2)".format(exe))
	out = (res.stdout or "").strip()
	if not out.startswith("PLINK v2"):
		raise DepictError("{} is not PLINK 2: '--version' printed {!r}".format(exe, out[:200]))
	_checked_plink[exe] = out.splitlines()[0]
	return _checked_plink[exe]


def _plink2_genotype_args(prefix):
	if os.path.isfile(prefix + ".pgen"):
		return ["--pfile", prefix]
	if _ENGINE["phased"]:
		raise DepictError("plink2_clump_r2 = phased needs {}.pgen/.pvar/.psam (a .bed stores no phase)".format(prefix))
	return ["--bfile", prefix]


# PLINK2 clumping; the .clumps output is rewritten as '<out>.clumped' (CHR SNP BP P) so the rest of DEPICT is unchanged.
def _run_plink2_clumping(genotype_prefix, p1, kb, r2, input_filename, output_filename, snp_col, p_col):
	_check_plink2()
	cmd = [_ENGINE["plink2"]] + _plink2_genotype_args(genotype_prefix) + [
		"--clump", "cols=chrom,pos", input_filename,
		"--clump-p1", py2_float_str(p1), "--clump-kb", py2_float_str(kb), "--clump-r2", py2_float_str(r2),
		"--clump-id-field", snp_col, "--clump-p-field", p_col,
		"--memory", str(_ENGINE["memory_mb"]), "--out", output_filename]
	if not _ENGINE["phased"]:
		cmd.insert(cmd.index("--clump-p1"), "--clump-unphased")
	res = run_checked(cmd, "PLINK2 clumping ({})".format(os.path.basename(output_filename)))
	clumped = output_filename + ".clumped"
	if os.path.exists(clumped):
		os.remove(clumped)
	if os.path.isfile(output_filename + ".clumps"):
		d = pd.read_csv(output_filename + ".clumps", sep="\t", dtype={"ID": str})
		d = d.rename(columns={"#CHROM": "CHR", "POS": "BP", "ID": "SNP"})[["CHR", "SNP", "BP", "P"]]
		d.to_csv(clumped, sep="\t", index=False)
	return res


# [fix] PLINK version check: must be PLINK 1.9 (not PuTTY's plink.exe, not PLINK 2), release Aug 2015 or later.
#       Checked once per executable (the original re-ran 'plink --version' before every clump).
#       Timeout 300 s: on this lab machine PLINK 1.9 sometimes takes over 60 s just to start (idle, no CPU; most likely
#       the endpoint security scan of the program at launch), which made the earlier 60 s limit fail runs at random.
_MONTHS = {m: i + 1 for i, m in enumerate(["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"])}
_checked_plink = {}


def check_plink_version(plink_binary):
	if _ENGINE["engine"] == "plink2":  # [plink2]
		return _check_plink2()
	if plink_binary in _checked_plink:
		return _checked_plink[plink_binary]
	try:
		res = subprocess.run([plink_binary, "--version"], stdout=subprocess.PIPE, stderr=subprocess.PIPE,
			stdin=subprocess.DEVNULL, text=True, errors="replace", timeout=300)
		out = (res.stdout or "").strip()
		err = (res.stderr or "").strip()
	except FileNotFoundError:
		raise DepictError("PLINK executable not found: {} (set plink_executable in [PLINK SETTINGS] to the full path of PLINK 1.9)".format(plink_binary))
	except subprocess.TimeoutExpired:
		raise DepictError("'{} --version' did not return within 300 s. This is not PLINK 1.9 (on Windows, 'plink' is often PuTTY's SSH client). "
			"Set plink_executable to the full path of PLINK 1.9.".format(plink_binary))
	if not out.startswith("PLINK v1.9"):
		raise DepictError("{} is not PLINK 1.9: '--version' printed {!r}{}. On Windows, 'plink' is often PuTTY's SSH client; "
			"set plink_executable in [PLINK SETTINGS] to the full path of PLINK 1.9 (Aug 2015 release or later).".format(
				plink_binary, " | ".join(out.splitlines()[:2])[:200], " (stderr: {!r})".format(" | ".join(err.splitlines()[:2])[:200]) if err else ""))
	m = re.search(r"\((\d{1,2})\s+([A-Za-z]{3})\s+(\d{4})\)", out.splitlines()[0])
	if not m or m.group(2).title() not in _MONTHS:
		raise DepictError("Could not parse the PLINK release date from {!r}".format(out.splitlines()[0]))
	year, month = int(m.group(3)), _MONTHS[m.group(2).title()]
	if (year, month) < (2015, 8):
		raise DepictError("Please install a PLINK version 1.9 August 2015 release (or higher); found {!r}".format(out.splitlines()[0]))
	_checked_plink[plink_binary] = out.splitlines()[0]
	return _checked_plink[plink_binary]


# Helper function to run PLINK clumping
def run_plink_clumping(plink_binary, plink_genotype_data_plink_prefix, association_pvalue_cutoff, plink_clumping_distance, plink_clumping_r2, input_filename, output_filename, plink_clumping_snp_column_header, plink_clumping_pvalue_column_header):
	"""
	Function to run PLINK
	"""

	if _ENGINE["engine"] == "plink2":  # [plink2]
		return _run_plink2_clumping(plink_genotype_data_plink_prefix, association_pvalue_cutoff, plink_clumping_distance,
			plink_clumping_r2, input_filename, output_filename, plink_clumping_snp_column_header, plink_clumping_pvalue_column_header)

	# Make sure the version is correct
	check_plink_version(plink_binary)

	cmd = [plink_binary,
		"--bfile", plink_genotype_data_plink_prefix,
		"--clump-p1", py2_float_str(association_pvalue_cutoff),
		"--clump-kb", py2_float_str(plink_clumping_distance),
		"--clump-r2", py2_float_str(plink_clumping_r2),
		"--clump-snp-field", plink_clumping_snp_column_header,
		"--clump-field", plink_clumping_pvalue_column_header,
		"--clump", input_filename,
		"--out", output_filename
	]
	# [fix] text output and return-code check (the original never checked PLINK's exit status)
	return run_checked(cmd, "PLINK clumping ({})".format(os.path.basename(output_filename)))


# Read SNPsnap collection and input SNPs from user
def write_depict_loci_helper(infile, collection, gene_bounds, mhc_start, mhc_end):

	# Dictionary with log information
	log_dict = {}

	# Read users SNPs
	# [fix] missing .clumped is an error with a pointer to the PLINK log (the original exited with status 0)
	if not os.path.isfile(infile):
		raise DepictError("PLINK did not write {} (no clumps formed?). Please check the PLINK log {}.".format(
			infile, re.sub(r"\.clumped$", ".log", infile)))
	clumps_df = pd.read_csv(infile, sep=r"\s+", skip_blank_lines=True)
	return loci_from_clumps_df(clumps_df, infile, collection, gene_bounds, mhc_start, mhc_end)


# [plink2] body of write_depict_loci_helper on a clump table (CHR, BP, P), so cached clumps need no temporary file
def loci_from_clumps_df(clumps_df, infile, collection, gene_bounds, mhc_start, mhc_end):
	log_dict = {}
	clumps_df = clumps_df.copy()
	clumps_df.index = ["{}:{}".format(a, b) for a, b in zip(clumps_df.CHR.astype('int').tolist(), clumps_df.BP.astype('int').tolist())]

	# Extract user SNPs
	collection_usersnps = collection.loc[collection.index.isin(clumps_df.index)]
	if not collection_usersnps.shape[0]:
		raise DepictError('No SNPs found after clumping and discarding SNPs not in collection ({}). Please check the PLINK log and your genome build.'.format(infile))

	# Identify and remove SNPs missing
	index_snps_mhc, log_dict = record_mhc_snps(collection_usersnps, log_dict, mhc_start, mhc_end)
	index_snps_non_autosomal, log_dict = record_sex_chr_snps(collection_usersnps, log_dict)
	usersnps_df = collection_usersnps.loc[~(index_snps_mhc | index_snps_non_autosomal)].copy()

	# Redefine locus boundaries based on gene boundaries
	# [py3] list comprehension instead of DataFrame.apply returning tuples (pandas 2 dtype rules)
	usersnps_df['locus_gene_boundaries'] = [get_locus_gene_boundaries(row, gene_bounds) for row in usersnps_df.itertuples()]
	usersnps_df = usersnps_df.join(clumps_df['P'], how="inner")
	usersnps_df.rename(columns={'P': 'gwas_pvalue'}, inplace=True)

	# Merge loci
	# [py3] DataFrame.append -> pd.concat; chromosomes processed in sorted order (Python 2 set order of small ints)
	parts = [merge_loci(usersnps_df[usersnps_df.chr == chrom]) for chrom in sorted(set(usersnps_df.chr))]
	depictloci_df = pd.concat(parts) if parts else usersnps_df.iloc[0:0]

	# Write loci and log to file
	# [fix] chr/locus_start/locus_end stored as integers (pandas 0.24 left them float, so the loci and background
	#       files had them as '%10.2e', e.g. '  1.00e+00', which also broke leave_out_chr). Matches the shipped example.
	for col in ['chr', 'locus_start', 'locus_end']:
		depictloci_df[col] = depictloci_df[col].astype('int64')
	depictloci_df = depictloci_df.drop(['locus_gene_boundaries', 'pos'], axis=1)

	return depictloci_df, log_dict


LOCI_COLUMNS = ["snp_id", "chr", "locus_start", "locus_end", "gwas_pvalue", "nearest_gene", "genes_in_locus"]


# [py3] one writer for loci and background files: tab separated, gwas_pvalue as '%10.2e' (as the original),
#       integer chr/positions (see [fix] above). path may be a file name or an open text handle.
def write_loci_table(df, path_or_handle):
	df.to_csv(path_or_handle, index=False, quoting=0, doublequote=False, sep='\t', columns=LOCI_COLUMNS, float_format="%10.2e")


# [fix] count only background files Java will use for the req_fraction check (the original counted any *.gz)
def count_background_files(background_loci_dir):
	return len([name for name in glob.glob(os.path.join(glob.escape(background_loci_dir), 'permutation*.txt.gz')) if os.path.isfile(name)])


def null_gwas_file(null_gwas_prefix, i):
	return "{}_{}.tab.gz".format(null_gwas_prefix, i)


# Construct background loci for one N (original per-run algorithm, unchanged).
# [py3] was a nested function inside write_depict_loci; now top level so it can be replaced by a cached
#       implementation later. Generates {dir}/permutation{i}.txt.gz for i = 1..number_random_runs:
#       clump null GWAS i at background_plink_clumping_pvalue, build DEPICT loci, sort by p, relax the
#       cutoff x5 until >= N loci, keep the top N.
def generate_background_loci(background_loci_dir, loci_requested, number_random_runs, null_gwas_prefix, collection, gene_bounds,
		mhc_start, mhc_end, plink_executable, genotype_data_plink_prefix, plink_clumping_distance, plink_clumping_r2,
		background_plink_clumping_pvalue, plink_clumping_snp_column_header, plink_clumping_pvalue_column_header):

	if _ENGINE["engine"] == "plink2":  # [plink2] cached clumps; same algorithm and output
		return _generate_background_loci_cached(background_loci_dir, loci_requested, number_random_runs, null_gwas_prefix,
			collection, gene_bounds, mhc_start, mhc_end, genotype_data_plink_prefix, plink_clumping_distance, plink_clumping_r2,
			background_plink_clumping_pvalue, plink_clumping_snp_column_header, plink_clumping_pvalue_column_header)
	check_plink_version(plink_executable)  # [fix] before the directory is created
	os.makedirs(background_loci_dir)

	# Draw progress bar
	end_val = number_random_runs
	bar_length = 50

	# Construct bagground loci sets
	for i in range(0, number_random_runs):
		null_file = null_gwas_file(null_gwas_prefix, i + 1)
		out_prefix = os.path.join(background_loci_dir, str(i + 1))
		clumped_file = out_prefix + ".clumped"
		# [fix] a missing null GWAS file is skipped explicitly (the original let PLINK fail and skipped silently)
		if not os.path.isfile(null_file):
			sys.stdout.write("Null GWAS {} not found ({}), ignoring\n".format(i + 1, null_file))
			continue
		try:
			run_plink_clumping(plink_executable, genotype_data_plink_prefix, background_plink_clumping_pvalue,
				plink_clumping_distance, plink_clumping_r2, null_file, out_prefix,
				plink_clumping_snp_column_header, plink_clumping_pvalue_column_header)
		except DepictError as e:
			# as the original (it never checked PLINK's exit code and skipped a null without .clumped output), e.g. DGI
			# nulls 57/69/71/171/182 with negative P values; check_background_loci still requires req_fraction of runs
			sys.stdout.write("PLINK problems with null GWAS {} ignoring ({})\n".format(i + 1, str(e).splitlines()[0]))
			if os.path.exists(clumped_file):
				os.remove(clumped_file)
			continue
		if not os.path.exists(clumped_file):
			sys.stdout.write("PLINK problems with null GWAS {} ignoring\n".format(i))
			continue
		depictloci_background_df, log_back_dict = write_depict_loci_helper(clumped_file, collection, gene_bounds, mhc_start, mhc_end)
		depictloci_background_df = depictloci_background_df.sort_values('gwas_pvalue')  # [py3] DataFrame.sort removed
		background_plink_clumping_pvalue_relaxed = background_plink_clumping_pvalue
		while len(depictloci_background_df) < loci_requested:
			# [fix] message arguments were in the wrong order (iteration and N swapped)
			print('Not enough background loci in iteration {} (need: n={}, found: {}). '
				'Relaxing clumping p value, consider increasing the parameter "background_plink_clumping_pvalue" '
				'in your config file.'.format(i + 1, loci_requested, len(depictloci_background_df)))
			# [fix] stop instead of looping forever once the cutoff cannot be relaxed any further
			if background_plink_clumping_pvalue_relaxed >= 1:
				raise DepictError("Null GWAS {} yields only {} loci even at clumping p value {}; cannot build {} background loci.".format(
					i + 1, len(depictloci_background_df), py2_float_str(background_plink_clumping_pvalue_relaxed), loci_requested))
			# [fix] capped at 1 (PLINK rejects --clump-p1 > 1; the original then re-read the previous .clumped forever)
			background_plink_clumping_pvalue_relaxed = min(background_plink_clumping_pvalue_relaxed * 5, 1.0)
			run_plink_clumping(plink_executable, genotype_data_plink_prefix, background_plink_clumping_pvalue_relaxed,
				plink_clumping_distance, plink_clumping_r2, null_file, out_prefix,
				plink_clumping_snp_column_header, plink_clumping_pvalue_column_header)
			depictloci_background_df, log_back_dict = write_depict_loci_helper(clumped_file, collection, gene_bounds, mhc_start, mhc_end)
			depictloci_background_df = depictloci_background_df.sort_values('gwas_pvalue')
		output_file = os.path.join(background_loci_dir, "permutation{}.txt.gz".format(i + 1))
		# [py3] gzip in Python (text mode) instead of os.system("gzip ...")
		with gzip.open(output_file, 'wt', newline='') as out:
			write_loci_table(depictloci_background_df.iloc[0:loci_requested, :], out)
		percent = float(i + 1) / end_val
		hashes = '#' * int(round(percent * bar_length))
		spaces = ' ' * (bar_length - len(hashes))
		sys.stdout.write("\rPercent: [{0}] {1}%".format(hashes + spaces, int(round(percent * 100))))
		sys.stdout.flush()

	sys.stdout.write("\n")
	return 1


# [plink2] Clump cache. With a fixed --clump-p2 the index variants at p1 = L are exactly the index variants at any
#          p1 = L' > L with P <= L (greedy clumping in p order; verified on null GWAS 1: 0 differences). So each null
#          GWAS is clumped once, at max(level needed, CLUMP_CACHE_MIN_LEVEL), and every x5 relaxation level is a filter.
#          Cache: <null_gwas dir>/clump_cache/<genotype basename>_kb<kb>_r2<r2>_<phased|unphased>/<null basename>_<i>.clumps.tsv.gz
#          (first line '# p1=<level>'; columns CHR BP SNP P with the exact P of the null GWAS file).
CLUMP_CACHE_MIN_LEVEL = 0.0625


def clump_cache_file(null_gwas_prefix, i, genotype_prefix, kb, r2):
	d = os.path.join(os.path.dirname(null_gwas_prefix), "clump_cache", "{}_kb{}_r2{}_{}".format(
		os.path.basename(genotype_prefix), py2_float_str(kb), py2_float_str(r2), "phased" if _ENGINE["phased"] else "unphased"))
	return d, os.path.join(d, "{}_{}.clumps.tsv.gz".format(os.path.basename(null_gwas_prefix), i))


def _cached_level(path):
	with gzip.open(path, "rt") as fh:
		first = fh.readline()
	return float(first.split("=", 1)[1]) if first.startswith("# p1=") else -1.0


class NullGwasMissingError(DepictError):
	pass


# [package] The distributed data ship the clump caches instead of the null GWAS files (~53 GB per MAF set). A null run is
#           usable when its GWAS file or (PLINK2 engine) its clump cache file exists; results are the same either way.
def null_gwas_available(null_gwas_prefix, i, genotype_prefix, kb, r2):
	if os.path.isfile(null_gwas_file(null_gwas_prefix, i)):
		return True
	return _ENGINE["engine"] == "plink2" and os.path.isfile(clump_cache_file(null_gwas_prefix, i, genotype_prefix, kb, r2)[1])


def get_null_clumps(null_gwas_prefix, i, level, genotype_prefix, kb, r2, snp_col, p_col):
	d, path = clump_cache_file(null_gwas_prefix, i, genotype_prefix, kb, r2)
	if os.path.isfile(path) and _cached_level(path) >= level:
		return pd.read_csv(path, sep="\t", comment="#", dtype={"SNP": str})
	null_file = null_gwas_file(null_gwas_prefix, i)
	if not os.path.isfile(null_file):
		raise NullGwasMissingError("Null GWAS {} needs clumps at p <= {} but its cache {} {} and the null GWAS file {} is "
			"not present. Regenerate the null GWAS (see BUILD_DATA.md, scripts/p3_null_gwas.py) or use fewer loci.".format(
			i, py2_float_str(level), path, "holds only p <= {}".format(py2_float_str(_cached_level(path)))
			if os.path.isfile(path) else "does not exist", null_file))
	os.makedirs(d, exist_ok=True)
	build = min(1.0, max(level, CLUMP_CACHE_MIN_LEVEL))
	tmp = os.path.join(d, "tmp_{}_{}".format(i, os.getpid()))
	_run_plink2_clumping(genotype_prefix, build, kb, r2, null_file, tmp, snp_col, p_col)
	if os.path.isfile(tmp + ".clumped"):
		cl = pd.read_csv(tmp + ".clumped", sep="\t", dtype={"SNP": str})[["CHR", "BP", "SNP"]]
		null = pd.read_csv(null_file, sep="\t", usecols=[snp_col, p_col], dtype={snp_col: str})
		null = null[null[p_col] <= build].rename(columns={snp_col: "SNP", p_col: "P"})
		cl = cl.merge(null, on="SNP", how="left")
		if cl.P.isna().any():
			raise DepictError("clump cache: index variants missing from {}".format(null_file))
		cl = cl.sort_values("P", kind="stable")
	else:
		cl = pd.DataFrame(columns=["CHR", "BP", "SNP", "P"])
	tmpf = path + ".tmp{}".format(os.getpid())
	with gzip.open(tmpf, "wt", newline="") as fh:
		fh.write("# p1={}\n".format(py2_float_str(build)))
		cl.to_csv(fh, sep="\t", index=False)
	os.replace(tmpf, path)
	for ext in (".clumps", ".clumped", ".log"):
		if os.path.exists(tmp + ext):
			os.remove(tmp + ext)
	return cl


def _generate_background_loci_cached(background_loci_dir, loci_requested, number_random_runs, null_gwas_prefix, collection,
		gene_bounds, mhc_start, mhc_end, genotype_prefix, kb, r2, p_start, snp_col, p_col):
	_check_plink2()
	os.makedirs(background_loci_dir)
	bar_length = 50
	for i in range(number_random_runs):
		if not null_gwas_available(null_gwas_prefix, i + 1, genotype_prefix, kb, r2):
			sys.stdout.write("Null GWAS {} not found ({}), ignoring\n".format(i + 1, null_gwas_file(null_gwas_prefix, i + 1)))
			continue
		level = p_start
		skip = False
		while True:
			try:
				cl = get_null_clumps(null_gwas_prefix, i + 1, level, genotype_prefix, kb, r2, snp_col, p_col)
			except NullGwasMissingError:
				raise
			except DepictError as e:
				# as the original: a null GWAS PLINK cannot clump is skipped (e.g. DGI nulls 57/69/71/171/182 contain
				# negative P values); check_background_loci still requires req_fraction of the runs
				sys.stdout.write("PLINK problems with null GWAS {} ignoring ({})\n".format(i + 1, str(e).splitlines()[0]))
				skip = True
				break
			sub = cl[cl.P <= level]
			keys = sub.CHR.astype(int).astype(str) + ":" + sub.BP.astype(int).astype(str)
			if len(sub) and keys.isin(collection.index).any():
				df, _ = loci_from_clumps_df(sub, "null GWAS {} (cached clumps)".format(i + 1), collection, gene_bounds, mhc_start, mhc_end)
				df = df.sort_values("gwas_pvalue")
			else:
				df = pd.DataFrame(columns=LOCI_COLUMNS)
			if len(df) >= loci_requested:
				break
			if level >= 1:
				raise DepictError("Null GWAS {} yields only {} loci even at clumping p value 1; cannot build {} background loci.".format(
					i + 1, len(df), loci_requested))
			level = min(level * 5, 1.0)
		if skip:
			continue
		with gzip.open(os.path.join(background_loci_dir, "permutation{}.txt.gz".format(i + 1)), "wt", newline="") as out:
			write_loci_table(df.iloc[0:loci_requested, :], out)
		with open(os.path.join(background_loci_dir, "clump_levels.txt"), "a", newline="\n") as fh:
			fh.write("{}\t{}\n".format(i + 1, py2_float_str(level)))
		percent = float(i + 1) / number_random_runs
		hashes = "#" * int(round(percent * bar_length))
		sys.stdout.write("\rPercent: [{0}] {1}%".format(hashes + " " * (bar_length - len(hashes)), int(round(percent * 100))))
		sys.stdout.flush()
	sys.stdout.write("\n")
	return 1


# Make sure background loci for N exist (generate them if needed)
def ensure_background_loci(loci_requested, background_data_path, background_loci_dir_suffix, number_random_runs,
		req_fraction_of_background_files, null_gwas_prefix, depict_contact_email, generate_kwargs):

	background_loci_dir = background_loci_dir_path(background_data_path, loci_requested, background_loci_dir_suffix)
	n_required = number_random_runs * req_fraction_of_background_files
	if not os.path.exists(background_loci_dir):
		# [fix] refuse to start generation (and do not create the directory) when the null GWAS are missing;
		#       the original created an empty directory, skipped all runs and Java then looped forever.
		n_null = sum(null_gwas_available(null_gwas_prefix, i + 1, generate_kwargs["genotype_data_plink_prefix"],
			generate_kwargs["plink_clumping_distance"], generate_kwargs["plink_clumping_r2"]) for i in range(number_random_runs))
		if n_null < n_required:
			raise DepictError("No background loci for {} loci: {} does not exist, and only {} of the {} null GWAS files "
				"({}) are present (need >= {:g}). Provide the null GWAS (MISC SETTINGS null_gwas_prefix) or precomputed "
				"background loci for N={}.".format(loci_requested, background_loci_dir, n_null, number_random_runs,
				null_gwas_file(null_gwas_prefix, '{1..%d}' % number_random_runs), n_required, loci_requested))
		try:
			generate_background_loci(background_loci_dir, loci_requested, number_random_runs, null_gwas_prefix, **generate_kwargs)
		except (DepictError, OSError) as e:
			# [fix] point at the partial directory (a later run would otherwise fail the completeness check)
			if os.path.isdir(background_loci_dir):
				raise DepictError("{} | Background generation stopped; remove the incomplete directory {} before rerunning.".format(e, background_loci_dir))
			raise
	# Let's make sure that at least 90% of the requested background files are available
	check_background_loci(background_loci_dir, number_random_runs, req_fraction_of_background_files, depict_contact_email)
	return background_loci_dir


def background_loci_dir_path(background_data_path, n_loci, background_loci_dir_suffix):
	return os.path.join(background_data_path, "nloci{}_{}".format(n_loci, background_loci_dir_suffix))


# [fix] also used by the driver right before Java starts (Java loops forever on an empty background pool)
def check_background_loci(background_loci_dir, number_random_runs, req_fraction_of_background_files, depict_contact_email):
	if not os.path.isdir(background_loci_dir):
		raise DepictError("Background loci directory {} does not exist. Run DEPICT with step_construct_depict_loci: yes "
			"(and null GWAS available) to create it.".format(background_loci_dir))
	background_files_count = count_background_files(background_loci_dir)
	if background_files_count < (number_random_runs * req_fraction_of_background_files):
		raise DepictError("To few background files in {} ({} permutation*.txt.gz, need >= {:g}). Please remove the folder, "
			"rerun DEPICT and contact {} if the error prevails.".format(background_loci_dir, background_files_count,
			number_random_runs * req_fraction_of_background_files, depict_contact_email))
	return background_files_count


# Construct DEPICT loci
def write_depict_loci(analysis_path, label, association_pvalue_cutoff, collection_file, depict_gene_annotation_file, locus_file, mhc_start, mhc_end, plink_executable, genotype_data_plink_prefix, plink_clumping_distance, plink_clumping_r2, plink_input_file, number_random_runs, background_plink_clumping_pvalue, plink_clumping_snp_column_header, plink_clumping_pvalue_column_header, null_gwas_prefix, depict_contact_email, req_fraction_of_background_files, background_loci_dir_suffix, background_data_path):

	check_plink_version(plink_executable)  # [fix] fail early, before reading the collection

	print("\nReading precomputed 1KG SNP collection file")

	# Read SNPsnap collection and gene information
	collection = pd.read_csv(collection_file, index_col=0, header=0, sep="\t", compression='gzip')

	# Read gene information
	df_gene_boundaries = pd.read_csv(depict_gene_annotation_file, header=0, sep='\t', index_col=0, usecols=[0, 2, 3])
	gene_bounds = {g: (s, e) for g, s, e in zip(df_gene_boundaries.index, df_gene_boundaries['ensembl_bp_start'], df_gene_boundaries['ensembl_bp_end'])}

	print("\nWriting DEPICT loci")
	log_a_out, log_a_err = run_plink_clumping(plink_executable, genotype_data_plink_prefix, association_pvalue_cutoff, plink_clumping_distance, plink_clumping_r2, os.path.join(analysis_path, plink_input_file), os.path.join(analysis_path, label), plink_clumping_snp_column_header, plink_clumping_pvalue_column_header)
	depictloci_df, log_dict = write_depict_loci_helper(os.path.join(analysis_path, "{}.clumped".format(label)), collection, gene_bounds, mhc_start, mhc_end)

	# Saving observed loci to file
	write_loci_table(depictloci_df, locus_file)

	print("\nRetrieving background loci")

	# Construct background loci
	ensure_background_loci(len(depictloci_df), background_data_path, background_loci_dir_suffix, number_random_runs,
		req_fraction_of_background_files, null_gwas_prefix, depict_contact_email,
		dict(collection=collection, gene_bounds=gene_bounds, mhc_start=mhc_start, mhc_end=mhc_end,
			plink_executable=plink_executable, genotype_data_plink_prefix=genotype_data_plink_prefix,
			plink_clumping_distance=plink_clumping_distance, plink_clumping_r2=plink_clumping_r2,
			background_plink_clumping_pvalue=background_plink_clumping_pvalue,
			plink_clumping_snp_column_header=plink_clumping_snp_column_header,
			plink_clumping_pvalue_column_header=plink_clumping_pvalue_column_header))

	return log_a_out + "\n".join(["{}: {}".format(key, log_dict[key]) for key in log_dict])


# [fix] chromosome parsing for GWAS input: optional 'chr' prefix (any case); X -> 23, Y -> 24, XY -> 25, MT/M -> 26.
#       Returns an int, or None if unparseable.
_CHR_ALIASES = {"X": 23, "Y": 24, "XY": 25, "MT": 26, "M": 26}


def parse_chromosome(s):
	s = s.strip()
	if s[:3].lower() == "chr":
		s = s[3:]
	s = s.upper()
	if s in _CHR_ALIASES:
		return _CHR_ALIASES[s]
	try:
		return int(s)
	except ValueError:
		return None


# [py3] gzip detection by magic bytes (the original tested "'.gz' in filename")
def _open_text(filename):
	with open(filename, 'rb') as fh:
		magic = fh.read(2)
	return gzip.open(filename, 'rt') if magic == b'\x1f\x8b' else open(filename, 'r')


# Helper function to save SNPs that are in my data
def write_plink_input(path, filename, label, marker_col_name, p_col_name, chr_col_name, pos_col_name, sep, genotype_data_plink_prefix, association_pvalue_cutoff):

	print("\nReading GWAS and mapping by chromosome and position to genotype data")

	if marker_col_name is None and (chr_col_name is None or pos_col_name is None):
		raise DepictError('Please specify either a column for the marker (format <chr:pos>) or the chromosome and position columns.')
	separator = get_separator(sep)

	# Read mapping (Faster than using pandas dataframe, because constructing a chr:pos index takes a hell of time
	# [py3] streamed instead of readlines() (memory)
	mapping = {}
	with open("%s.bim" % genotype_data_plink_prefix, 'r') as infile:
		chr_col = 0
		pos_col = 3
		rs_id_col = 1
		for line in infile:
			words = line.strip().split()
			if words:
				mapping["%s:%s" % (words[chr_col], words[pos_col])] = words[rs_id_col]

	# [fix] skipped-row counters (the original crashed with ValueError on these rows)
	skipped = {"non-autosomal chromosome (X, Y, XY, MT, >22)": 0, "unparseable chromosome or position": 0,
		"non-numeric P value": 0, "too few columns": 0}
	skipped_examples = {k: [] for k in skipped}

	def skip(reason, example):
		skipped[reason] += 1
		if len(skipped_examples[reason]) < 5:
			skipped_examples[reason].append(example)

	# Write PLINK input file
	with _open_text(filename) as infile, open(os.path.join(path, "%s_depict.tab" % label), 'w') as outfile:
		outfile.write("SNP_chr_pos\tSNP\tChr\tPos\tP\n")

		header = 1
		missing_snps = []
		for line in infile:
			words = line.strip().split(separator)
			if header:
				try:
					p_col = words.index(p_col_name) if p_col_name is not None else None
					marker_col = words.index(marker_col_name) if marker_col_name is not None else None
					chr_col = words.index(chr_col_name) if chr_col_name is not None else None
					pos_col = words.index(pos_col_name) if pos_col_name is not None else None
				except ValueError as e:
					raise DepictError("Column not found in GWAS header of {}: {}".format(filename, e))
				needed = max(c for c in (p_col, marker_col, chr_col, pos_col) if c is not None)
				header = 0
				continue
			if line.strip() == '':
				continue
			if len(words) <= needed:
				skip("too few columns", line.strip()[:80])
				continue
			if marker_col_name is not None:
				parts = words[marker_col].split(":")
				chrom = parse_chromosome(parts[0])
				try:
					pos = int(parts[1])
				except (IndexError, ValueError):
					pos = None
				raw_id = words[marker_col]
			else:
				chrom = parse_chromosome(words[chr_col])
				try:
					pos = int(words[pos_col])
				except ValueError:
					pos = None
				raw_id = "%s:%s" % (words[chr_col], words[pos_col])
			if chrom is None or pos is None:
				skip("unparseable chromosome or position", raw_id)
				continue
			# [fix] only autosomes (the collection and the Java gene universe are autosomal)
			if not 1 <= chrom <= 22:
				skip("non-autosomal chromosome (X, Y, XY, MT, >22)", raw_id)
				continue
			try:
				p_value = float(words[p_col])
			except ValueError:
				skip("non-numeric P value", "{} P={}".format(raw_id, words[p_col]))
				continue
			marker_id = "%s:%s" % (chrom, pos)  # [fix] normalised (e.g. 'chr1:123' -> '1:123') to match the .bim key

			if marker_id in mapping:
				outfile.write("%s\t%s\t%s\t%s\t%s\n" % (marker_id, mapping[marker_id], chrom, pos, words[p_col]))
			else:
				outfile.write("%s\tNA\t%s\t%s\t%s\n" % (marker_id, chrom, pos, words[p_col]))

				# Only report missing SNPs if below cutoff
				if p_value < association_pvalue_cutoff:
					missing_snps.append(marker_id)

	log = {"{} SNPs met your association p value cutoff, but were in the HLA region, on a sex chromosome, or not found in the 1000 Genomes Project data:".format(len(missing_snps)): "{}".format(";".join(missing_snps))} if len(missing_snps) > 0 else {}
	for reason, n in skipped.items():
		if n:
			msg = "Skipped {} GWAS rows: {}".format(n, reason)
			print("{} (e.g. {})".format(msg, ", ".join(skipped_examples[reason])))
			log[msg] = ";".join(skipped_examples[reason])
	return log


# Function to run DEPICT
def run_depict(java_executable, depict_jar, background_data_path, locus_file, label, do_geneprio, do_gsea, do_tissue, ncores, analysis_path, reconstituted_genesets_file, depict_gene_annotation_file, tissue_expression_file, max_top_genes_for_gene_set, nr_repititions, nr_permutations, mhc_start_bp, mhc_end_bp, go_mapping_file, mgi_mapping_file, inweb_mapping_file, tissue_mapping_file, eqtl_mapping_file, eqtl_file, heap_size_in_mb, prioritize_genes_outside_input_loci, leave_out_chr, export_cofunc_and_exit, export_cofunc_type, export_cofunc_label, random_seed=None):

	# [seed] random_seed (integer or None): passed to Depict.jar as -Ddepict.seed (scripts/p5_seed_jar.py); None = unseeded
	seed_opt = ["-Ddepict.seed={}".format(int(random_seed))] if random_seed is not None else []

	def get_cmd(geneprio_flag, gsea_flag, tissue_flag):
		cmd = [java_executable, "-Xms512M", "-Xmx{}M".format(heap_size_in_mb), "-XX:+UseParallelGC", '-XX:ParallelGCThreads=3'] + seed_opt + ["-jar",
			depict_jar,                       # Below are the arguments to the DEPIT java file
			background_data_path,             # 0  String dataDirectory
			locus_file,                       # 1  String filenameLociDefinedBySignificantSNPssAndLDInformation
			label,                            # 2  String outputFileLabel
			str(int(geneprio_flag)),          # 3  boolean conductNetworkAnalysis
			str(int(gsea_flag)),              # 4  boolean conductPathwayAnalysis
			str(int(tissue_flag)),            # 5  boolean conductTissueAnalysis
			str(ncores),                      # 6  int nrCores
			analysis_path,                    # 7  String resultsDirectory
			reconstituted_genesets_file,      # 8  String cofuncMatrixFile
			depict_gene_annotation_file,      # 9  String filenameGeneAnnotation
			tissue_expression_file,           # 10 String tissueMatrixFile
			str(max_top_genes_for_gene_set),  # 11 int maxTopGenesPerGeneSet
			str(nr_repititions),              # 12 int nrReps
			str(nr_permutations),             # 13 int nrPerms
			str(mhc_start_bp),                # 14 int HLAstart
			str(mhc_end_bp),                  # 15 int HLAend
			go_mapping_file,                  # 16 String goMappingFile
			mgi_mapping_file,                 # 17 String mgiMappingFile
			inweb_mapping_file,               # 18 String inwebMappingFile
			tissue_mapping_file,              # 19 String tissueMappingFile
			eqtl_mapping_file,                # 20 String filenameGenericIlluminaProbeIDToEnsembl
			eqtl_file,                        # 21 String filenameGenericIlluminaProbeIDEQTLs
			str(int(prioritize_genes_outside_input_loci)),  # 22 boolean calculateGenePrioritizationPValueForGenesOutsideLoci
			leave_out_chr,                    # 23 String chrToBeLeftOut
			str(int(export_cofunc_and_exit)), # 24 Boolean exportCofuncAndExit
			export_cofunc_type,               # 25 String exportCofuncType
			export_cofunc_label               # 26 String exportCofuncLabel
		]
		return cmd

	# [fix] check that Java wrote the expected result files (Java catches most exceptions and still exits 0)
	def check_outputs(t_start, geneprio_flag, gsea_flag, tissue_flag, out, err):
		if export_cofunc_and_exit:
			return
		expected = [s for s, flag in (("geneprioritization", geneprio_flag), ("genesetenrichment", gsea_flag), ("tissueenrichment", tissue_flag)) if flag]
		missing = [s for s in expected if not (os.path.isfile(os.path.join(analysis_path, "{}_{}.txt".format(label, s))) and
			os.path.getmtime(os.path.join(analysis_path, "{}_{}.txt".format(label, s))) >= t_start - 2)]
		if missing:
			raise DepictError("DEPICT Java did not write {} in {}.\n--- stderr (tail) ---\n{}\n--- stdout (tail) ---\n{}".format(
				", ".join("{}_{}.txt".format(label, s) for s in missing), analysis_path, _tail(err), _tail(out)))

	def run(geneprio_flag, gsea_flag, tissue_flag):
		t_start = time()
		out, err = run_java_checked(get_cmd(geneprio_flag, gsea_flag, tissue_flag), "DEPICT Java", analysis_path)  # [fix] text + exit code; no hang after a Java crash
		check_outputs(t_start, geneprio_flag, gsea_flag, tissue_flag, out, err)
		return out, err

	log_out = log_err = None
	if do_gsea and do_tissue:
		print("\nRunning DEPICT{}{}{}".format(" gene prioritization" if do_geneprio else "", " and" if do_geneprio and do_gsea else "", " gene set enrichment analysis" if do_gsea else ""))
		log_a_out, log_a_err = run(do_geneprio, True, False)
		print("\nRunning DEPICT tissue enrichment analysis")
		log_b_out, log_b_err = run(False, False, True)
		log_out = log_a_out + log_b_out
		log_err = log_a_err + log_b_err
	else:
		print("\nRunning DEPICT{}{}{}".format(" gene prioritization" if do_geneprio else "", " and" if do_geneprio and do_gsea else "", " gene set enrichment analysis" if do_gsea else " tissue enrichment analysis" if do_tissue else ""))
		log_out, log_err = run(do_geneprio, do_gsea, do_tissue)

	print("")

	return log_out, log_err
