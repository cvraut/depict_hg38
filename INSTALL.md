# Installing and running DEPICT-GRCh38 (Windows 10/11, 64-bit)

## 1. Get the files

**A. From GitHub (recommended):** clone the `depict_hg38` repository to a short path, then let `get_data.bat` fetch
the runtime and data from Zenodo:

```powershell
git clone https://github.com/cvraut/depict_hg38.git C:\DEPICT\depict_hg38
cd C:\DEPICT\depict_hg38
.\get_data.bat -SelfTest
```

`get_data.bat` (a wrapper for `get_data.ps1`) does the following:
- reads the version from `DEPICT_desktop\VERSION.txt` and the Zenodo record from `ZENODO_RECORD.txt`;
- downloads the runtime zip, `data_common` and the MAF data set(s) you ask for, with `-Maf 0.01` (default),
  `-Maf 0.01,0.001` or `-AllMaf`. Interrupted downloads resume when you run it again;
- checks each zip against the record's `SHA256SUMS.txt`, unpacks it into this folder and deletes it (`-KeepZips` keeps
  it in `_downloads\`). Parts that are already installed are skipped;
- runs the setup of section 2, with the self-test if you pass `-SelfTest`.

Other options: `-Record <number or DOI>` uses another record, `-Source <folder>` installs from zips you downloaded
yourself, and `-NoSetup` skips the setup. The `.gitignore` keeps the runtime, the data and everything setup writes out
of git.

**Dropbox mirror.** If Zenodo is slow or unavailable, download the zips and `SHA256SUMS.txt` from the mirror at
<https://www.dropbox.com/scl/fo/2u9ednjrz7kui2m15ftvf/ABqgP_V3aYU_ZWwVIrp6BRY?rlkey=87w72z3kxyfaxfvmr75bdmkuq&st=vdqye87p&dl=0> into one folder, for example `C:\DEPICT\zips`, and
install from there: `.\get_data.bat -Source C:\DEPICT\zips -SelfTest`. The SHA-256 check is the same as for Zenodo.

**B. From Zenodo only:**

1. From the Zenodo record (or the Dropbox mirror above), download `depict_hg38_software_*.zip`, `depict_hg38_runtime_win64_*.zip`,
   `depict_hg38_data_common_*.zip`, and the MAF data set(s) you need. `data_maf0.01` is the one closest to the
   original DEPICT, and the self-test needs it.
2. Optional: check the downloads against `SHA256SUMS.txt`:

   ```powershell
   Get-FileHash depict_hg38_*.zip -Algorithm SHA256
   ```

3. Unzip **every** zip into the **same** folder, using a short path such as `C:\DEPICT`. Each zip contains a top
   folder `depict_hg38\`, so the parts merge into `C:\DEPICT\depict_hg38\`:

   ```powershell
   Get-ChildItem depict_hg38_*.zip | ForEach-Object { Expand-Archive $_.FullName -DestinationPath C:\DEPICT -Force }
   ```

   In Explorer, use "Extract All..." with the same destination for each zip. Keep the install path short (under ~40
   characters): some file names are long, and Windows limits paths to 260 characters.

The software zip holds the same files as the `depict_hg38` git repository (code and documentation).

Layout after unzipping:

```
depict_hg38\
  README.md  INSTALL.md  BUILD_DATA.md  THIRD_PARTY.md  LICENSE  MANIFEST.sha256
  get_data.bat  get_data.ps1  ZENODO_RECORD.txt   fetch the runtime and data from Zenodo
  DEPICT_desktop\        the app and DEPICT (start here)
    DEPICT_desktop.bat   starts the desktop app
    app\  depict\  scripts\  python\  tools\jdk  tools\plink2  tools\plink1.9  downloads\chain
  data_hg38\             GRCh38 data (common\, genotypes\, maf0.01\, ...)
  tools\R-4.2.1\         R, for the tissue plots
  build\  docs\          how the data were made; validation
```

## 2. Set up (once)

`get_data.bat` runs this step for you; run it yourself after installing route B, or after moving the folder.

Open PowerShell in `C:\DEPICT\depict_hg38` and run:

```powershell
.\DEPICT_desktop\python\python.exe -E -s .\DEPICT_desktop\scripts\setup_install.py --selftest
```

This checks that every part is complete, then writes `DEPICT_desktop\config_hg38_template.cfg` with this folder's
paths. It also makes the LD panel `.bim` from the `.pgen` with PLINK2 (~10 s; the result must match the reference
checksum) and creates the background folders.

`--selftest` then runs the bundled example. That is the 49 LDL lead SNPs of the DEPICT example (Teslovich 2010) in hg19; the app detects the
build and lifts them to GRCh38. The run uses the example gene sets, MAF 0.01, EUR-503 nulls and seed 1. It checks that
the loci, gene, gene set and tissue tables are **byte-identical** to `DEPICT_desktop\selftest_reference\`. The
first
time this takes 15-25 min, because it builds the background loci for this locus count and Java's co-expression cache.
The log is in `setup_install.log`.

Options:
- `--verify` checks the SHA-256 of every file (about 9 GB to read).
- `--with-bed` also writes the PLINK 1 `.bed/.fam` (2.9 GB). Only the PLINK 1.9 clumping engine and the data rebuild
  in `BUILD_DATA.md` need it.

If you move the folder, run `setup_install.py` again (without `--selftest`).

## 3. Desktop app

Double-click `DEPICT_desktop\DEPICT_desktop.bat`. A console window checks the setup first, then the app window opens.

In the app:
1. Paste a SNP list or load a file: chromosome, position and P value columns, in hg19 or GRCh38. The build is detected
   from the positions, and hg19 is lifted to GRCh38.
2. Choose the P cutoff, the gene sets (full or example), the MAF set, the null GWAS and the seed.
3. Run. The app shows progress and an estimated time remaining, and draws the tissue plot with `tissue_plot.R`.

Results go to `Documents\DEPICT_results\<label>\` in your user folder. To change the data, R, Python or output
folders, create `DEPICT_desktop\app\settings.json`, for example `{"output_root": "D:/depict_results"}`. The keys
are `data_root`, `rscript`, `python` and `output_root`.

Several users can share one installation on a network folder. Users without write access to `data_hg38` get new
background loci in `<output_root>/_backgrounds`.

## 4. Command line

```powershell
cd C:\DEPICT\depict_hg38\DEPICT_desktop
copy config_hg38_template.cfg my_analysis.cfg
# edit my_analysis.cfg: analysis_path, label_for_output_files, gwas_summary_statistics_file, column names,
# association_pvalue_cutoff, the MAF set (collection_file, background_data_path, null_gwas_prefix), random_seed
.\python\python.exe -E -s scripts\run_depict.py my_analysis.cfg
```

The GWAS file is tab-separated (plain or gzip) with GRCh38 positions. It needs chromosome, position and P value columns
(default names `Chr`, `Pos_hg38`, `P-value`). Lead SNPs in the output are named `chr:pos`. Outputs in `analysis_path`
are `<label>_loci.txt`, `_geneprioritization.txt`, `_genesetenrichment.txt` and `_tissueenrichment.txt`. For tissue
plots, run `tools\R-4.2.1\bin\x64\Rscript.exe app\plotting\tissue_plot.R <label>_tissueenrichment.txt`.

Settings worth knowing:
- `random_seed`: set an integer to get exactly reproducible results. Leave it empty for the original unseeded
  behaviour.
- `number_of_threads`, `heap_size_in_mb`: use 12000 MB for the full gene sets and 3000 MB for the example gene sets.
- Null GWAS: the EUR-503 nulls (default) work for any cutoff, including 0.05. The DGI nulls (MAF 0.01 only) are for
  strict cutoffs such as 5e-8.
- The first run for a new number of loci N builds its background loci from the clump caches in
  `data_hg38\maf<X>\backgrounds` (minutes). Later runs reuse them.

## Reproducibility

With `random_seed` set, DEPICT reproduces exactly: same input, settings, data and seed give byte-identical results,
on any computer and any disk. The original DEPICT Java code read the background files (`permutation*.txt.gz`) in
whatever order the file system lists the folder, and the seeded draws pick null loci from that list. Local NTFS
disks list names alphabetically, network shares and FAT/exFAT drives may not. This package's `Depict.jar` sorts
the names the way NTFS does (`build/scripts/p10_sorted_listing_jar.py`), so results made on NTFS before that patch
are unchanged and every other storage now gives the same results.

## Troubleshooting

- **"Null GWAS N needs clumps at p <= ... but its cache ... holds only p <= 0.0625"**: background loci for this many
  loci need clumps beyond the shipped caches. This happens only with very large locus counts (thousands of loci,
  usually at cutoff 0.05). Regenerate that MAF set's null GWAS as described in `BUILD_DATA.md` section 3. DEPICT then
  extends the caches automatically.
- **`plink2_clump_r2: phased`** needs the null GWAS files: only the unphased caches are shipped. See `BUILD_DATA.md`.
- **Windows SmartScreen or antivirus** may ask before running the `.bat` or `.exe` files the first time.
- **Out of memory in Java**: lower `number_of_threads` or close other programs. A full-gene-set run needs ~13 GB free.
