package PIV;

import static org.junit.Assert.*;

import org.junit.Test;

public class PivFilterTest {
    static final int NX = 7, NY = 6;

    /** A smooth field with one outlier at vector 24. */
    static double[][] field() {
        double[][] d = new double[NX * NY][16];
        for (int i = 0; i < d.length; i++) {
            int x = i % NX, y = i / NX;
            d[i][0] = 32 + 16 * x; d[i][1] = 32 + 16 * y;
            d[i][2] = 1 + 0.1 * x; d[i][3] = -0.5 + 0.05 * y;
            d[i][4] = Math.sqrt(d[i][2] * d[i][2] + d[i][3] * d[i][3]);
        }
        d[24][2] = 9;
        return d;
    }

    @Test public void medianTestFindsAndReplacesTheOutlier() {
        PivFilter f = new PivFilter(NX, NY);
        double[][] r = f.replaceByMedian(f.normalizedMedianTest(field(), 0.2, 5));
        for (int i = 0; i < r.length; i++) assertEquals("vector " + i, i == 24 ? 1.3 : field()[i][2], r[i][2], 1e-9);
    }

    /** Neighbours of the centre: 0 and 4 alternating, so mean 2, standard deviation 2, variance 4. */
    @Test public void dynamicMeanTestUsesTheStandardDeviation() {
        for (double centre : new double[]{9.9, 10.1}) {        // limit: 6 + 1 * 2 = 8 around the mean (with the variance it was 10)
            double[][] d = new double[9][16];
            for (int i = 0; i < 9; i++) { d[i][0] = i % 3; d[i][1] = i / 3; d[i][2] = i == 4 ? centre : (i < 4 ? i : i - 1) % 2 * 4; }
            new PivFilter(3, 3).dynamicMeanTest(d, 6, 1);
            assertEquals("centre " + centre, centre > 10 ? -1 : 0, d[4][15], 0);
        }
    }
}
