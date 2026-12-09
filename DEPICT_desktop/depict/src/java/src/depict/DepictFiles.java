package depict;

import java.io.File;
import java.util.Arrays;
import java.util.Comparator;
import java.util.Locale;

/**
 * [order] Directory listing in a fixed order, so seeded runs give the same results on any storage.
 *
 * PerformPathwayAnalysisSusceptibilityLoci pools the background files (permutation*.txt.gz) in the order
 * File.listFiles() returns them, and the seeded null-locus draws pick from that pool. listFiles() returns the order
 * the file system lists the folder in: local NTFS disks list names alphabetically, but network shares and FAT/exFAT
 * drives may not, so the same seed gave different P values there. The main class now calls listFiles(dir) below
 * instead of dir.listFiles(): names are sorted the way NTFS sorts them (case-insensitive, then exact), so results
 * on NTFS are unchanged and every other storage gives the NTFS results.
 */
public final class DepictFiles {

    private static final Comparator<File> NTFS_ORDER = new Comparator<File>() {
        public int compare(File a, File b) {
            String x = a.getName(), y = b.getName();
            int c = x.toUpperCase(Locale.ROOT).compareTo(y.toUpperCase(Locale.ROOT));
            return c != 0 ? c : x.compareTo(y);
        }
    };

    private DepictFiles() {
    }

    /** Drop-in replacement for dir.listFiles(): the same files (null if dir is not a readable folder), sorted by name. */
    public static File[] listFiles(File dir) {
        File[] files = dir.listFiles();
        if (files != null) {
            Arrays.sort(files, NTFS_ORDER);
        }
        return files;
    }
}
