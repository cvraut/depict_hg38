package depict;

import java.util.Random;

/**
 * [seed] Random numbers for DEPICT's null-locus sampling, optionally from a fixed seed.
 *
 * DEPICT draws null loci at random (500 permutation sets for the nominal P values, 50 repetitions for the FDR).
 * The original code used Math.random(), so two identical runs gave slightly different P values and FDR bins.
 * Start Java with -Ddepict.seed=<integer> to make a run exactly reproducible; without it the behaviour is as before
 * (a new random stream each run).
 *
 * random()  replaces Math.random() in PerformPathwayAnalysisSusceptibilityLoci (called from the main thread only,
 *           so one seeded stream gives the same sequence every run).
 * forTask() gives each gene-prioritization permutation task its own stream, seeded from the run seed and the task's
 *           identity, because those tasks run on several threads in an order that changes between runs.
 */
public final class DepictRandom {

    private static final Long SEED = parse(System.getProperty("depict.seed"));
    private static final Random MAIN = SEED == null ? new Random() : new Random(SEED.longValue());

    private DepictRandom() {
    }

    private static Long parse(String s) {
        if (s == null || s.trim().length() == 0) {
            return null;
        }
        return Long.valueOf(s.trim());
    }

    /** Drop-in replacement for Math.random(): a double in [0, 1). */
    public static synchronized double random() {
        return MAIN.nextDouble();
    }

    /** A stream for one permutation task, identified by permutation, locus, gene position and gene. */
    public static Random forTask(int perm, int locus, int genePosition, int gene) {
        if (SEED == null) {
            return new Random();
        }
        long h = SEED.longValue();
        h = h * 1000003L + perm;
        h = h * 1000003L + locus;
        h = h * 1000003L + genePosition;
        h = h * 1000003L + gene;
        return new Random(h);
    }

    public static Long seed() {
        return SEED;
    }
}
