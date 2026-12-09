package depict;

import depict.math.IntegerDoubleObject;
import java.util.concurrent.Callable;

/**
 *
 * @author DEPICTdevelopers
 */
public class PerformPathwayAnalysisSusceptibilityLociPermutationTask implements Callable<depict.math.IntegerDoubleObject> {

    private int perm;
    private int pathway;
    private int nrUniqueLoci;
    private int[] nrGenesPerUniqueLoci;
    private int[][] geneStartIndexPermutedLoci;
    private int[] geneIDToMatrixID;
    private int nrGenes;
    depict.matrix.ExpressionDataset dataset;
    
    public PerformPathwayAnalysisSusceptibilityLociPermutationTask(int perm, int pathway, int nrUniqueLoci, int[] nrGenesPerUniqueLoci, int[][] geneStartIndexPermutedLoci, int[] geneIDToMatrixID, int nrGenes, depict.matrix.ExpressionDataset dataset) {
        this.perm = perm;
        this.pathway = pathway;
        this.nrUniqueLoci = nrUniqueLoci;
        this.nrGenesPerUniqueLoci = nrGenesPerUniqueLoci;
        this.geneStartIndexPermutedLoci = geneStartIndexPermutedLoci;
        this.geneIDToMatrixID = geneIDToMatrixID;
        this.nrGenes = nrGenes;
        this.dataset = dataset;
    }

    // [hg38 port, speed] The background z-score of permutation `perm` for gene set / tissue `pathway` depends only on
    // that permutation's null loci and the gene set matrix, which are the same in the real analysis and in every FDR
    // repetition. The main class nevertheless recomputes it nrReps + 1 times. Cache the first result and return it
    // afterwards: the same double, so the output is bit-identical, and the gene set step does ~1/(nrReps + 1) of the work.
    // Off with -Ddepict.permcache=false, and off automatically when the cache would use > 40% of the Java heap.
    // A cached entry is written by the worker thread that first computes it and read only by tasks submitted after the
    // main thread has collected that result (completionService.take().get()), so the executor's happens-before ordering
    // makes it visible; no lock is needed on the per-task path.
    private static final class Cache {
        final Object dataset, starts; final double[][] val; final boolean[][] have;
        Cache(Object dataset, Object starts, double[][] val, boolean[][] have) {
            this.dataset = dataset; this.starts = starts; this.val = val; this.have = have;
        }
    }
    private static volatile Cache cache;

    private static synchronized Cache cacheFor(depict.matrix.ExpressionDataset ds, int[][] starts) {
        Cache c = cache;
        if (c != null && c.dataset == ds && c.starts == starts) return c;
        double bytes = 9.0 * starts.length * ds.nrSamples;
        boolean on = !"false".equals(System.getProperty("depict.permcache")) && bytes < 0.4 * Runtime.getRuntime().maxMemory();
        System.out.println("Permutation cache " + (on ? "on" : "off") + " (" + Math.round(bytes / 1048576.0) + " MB needed, "
                + Math.round(Runtime.getRuntime().maxMemory() / 1048576.0) + " MB heap)");
        c = new Cache(ds, starts, on ? new double[starts.length][ds.nrSamples] : null,
                on ? new boolean[starts.length][ds.nrSamples] : null);
        cache = c;
        return c;
    }

    public IntegerDoubleObject call() throws Exception {
        Cache c = cache;
        if (c == null || c.dataset != dataset || c.starts != geneStartIndexPermutedLoci) {
            c = cacheFor(dataset, geneStartIndexPermutedLoci);
        }
        if (c.val != null && c.have[perm][pathway]) {
            return new depict.math.IntegerDoubleObject(perm, c.val[perm][pathway]);
        }
        double result = compute();
        if (c.val != null) {
            c.val[perm][pathway] = result;
            c.have[perm][pathway] = true;
        }
        return new depict.math.IntegerDoubleObject(perm, result);
    }

    private double compute() {
        double[] zScores = new double[nrUniqueLoci];
        for (int m = 0; m < nrUniqueLoci; m++) {
            for (int vm = 0; vm < nrGenesPerUniqueLoci[m]; vm++) {
                int geneM = geneIDToMatrixID[geneStartIndexPermutedLoci[perm][m] + vm];
                double zScore = dataset.rawData[geneM][pathway];
                zScores[m]+=zScore;
            }
            zScores[m]/=nrGenesPerUniqueLoci[m];
            if (Double.isNaN(zScores[m])) {
                System.out.println(perm + "\t" + pathway + "\t" + m + "\t" + zScores[m] + "\t" + nrGenesPerUniqueLoci[m]);
            }
        }
        
        double mean = mean(zScores);
        double variance = variance(zScores, mean);
        double zScore = mean / Math.sqrt(variance);
        return zScore;
    }

    private double mean(double[] v) {
        double sum = 0;
        for (int k = 0; k < v.length; k++) sum += v[k];
        return (sum / (double) v.length);
    }
    
    private double variance(double[] v, double mean) {
        double ans = 0.0;
        for (int i = 0; i < v.length; i++) ans += (v[i] - mean) * (v[i] - mean);
        return ans / (v.length - 1);
    }
    
}
