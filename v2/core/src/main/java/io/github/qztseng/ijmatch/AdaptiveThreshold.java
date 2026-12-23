package io.github.qztseng.ijmatch;

import ij.process.ByteProcessor;
import ij.process.ImageProcessor;

/** Pure-Java replacement for OpenCV 4.0.1's cvAdaptiveThreshold (binary output, replicated border). */
public final class AdaptiveThreshold {
    public static final int MEAN = 0, GAUSSIAN = 1;
    private static final double[][] SMALL = {{1}, {.25, .5, .25}, {.0625, .25, .375, .25, .0625},
            {.03125, .109375, .21875, .28125, .21875, .109375, .03125}};

    private AdaptiveThreshold() { }

    /** Pixels brighter than (local average - c) become 255, all others 0. blockSize must be odd and at least 3.
     *  8-bit images only; the stored pixel values are used, not the displayed ones. */
    public static ByteProcessor apply(ImageProcessor ip, int method, int blockSize, double c) {
        if (blockSize < 3 || blockSize % 2 == 0) throw new IllegalArgumentException("Block size must be odd and at least 3");
        int w = ip.getWidth(), h = ip.getHeight();
        return new ByteProcessor(w, h, apply((byte[]) ip.getPixels(), w, h, method, blockSize, c), null);
    }

    static byte[] apply(byte[] a, int w, int h, int method, int n, double c) {
        int limit = -(int) Math.ceil(c);
        byte[] avg = method == GAUSSIAN ? gaussian(a, w, h, n) : mean(a, w, h, n), out = new byte[a.length];
        for (int i = 0; i < a.length; i++) out[i] = (byte) ((a[i] & 255) - (avg[i] & 255) > limit ? 255 : 0);
        return out;
    }

    private static byte[] mean(byte[] a, int w, int h, int n) {
        int r = n / 2;
        byte[] o = new byte[a.length];
        long[] col = new long[w];
        double scale = 1.0 / ((double) n * n);
        for (int v = -r; v <= r; v++) for (int x = 0; x < w; x++) col[x] += a[clamp(v, h) * w + x] & 255;
        for (int y = 0; y < h; y++) {
            long s = 0;
            for (int u = -r; u <= r; u++) s += col[clamp(u, w)];
            for (int x = 0; x < w; x++) {
                o[y * w + x] = (byte) (int) Math.rint(s * scale);
                s += col[clamp(x + r + 1, w)] - col[clamp(x - r, w)];
            }
            int in = clamp(y + r + 1, h) * w, gone = clamp(y - r, h) * w;
            for (int x = 0; x < w; x++) col[x] += (a[in + x] & 255) - (a[gone + x] & 255);
        }
        return o;
    }

    private static byte[] gaussian(byte[] a, int w, int h, int n) {
        int r = n / 2;
        float[] k = kernel(n), t = new float[w * h], line = new float[w];
        for (int y = 0; y < h; y++) for (int x = 0; x < w; x++) {
            float s = 0;
            for (int u = -r; u <= r; u++) s += k[u + r] * (a[y * w + clamp(x + u, w)] & 255);
            t[y * w + x] = s;
        }
        byte[] o = new byte[a.length];
        for (int y = 0; y < h; y++) {
            java.util.Arrays.fill(line, 0);
            for (int u = -r; u <= r; u++) {
                int row = clamp(y + u, h) * w;
                for (int x = 0; x < w; x++) line[x] += k[u + r] * t[row + x];
            }
            for (int x = 0; x < w; x++) o[y * w + x] = (byte) (int) Math.max(0, Math.min(255, Math.rint(line[x])));
        }
        return o;
    }

    private static float[] kernel(int n) {
        double[] d = new double[n];
        if (n <= 7) d = SMALL[n / 2];
        else {
            double sigma = ((n - 1) * 0.5 - 1) * 0.3 + 0.8, sum = 0;
            for (int i = 0; i < n; i++) { double x = i - (n - 1) * 0.5; d[i] = StrictMath.exp(-0.5 / (sigma * sigma) * x * x); sum += d[i]; }
            for (int i = 0; i < n; i++) d[i] /= sum;
        }
        float[] f = new float[n];
        for (int i = 0; i < n; i++) f[i] = (float) d[i];
        return f;
    }

    private static int clamp(int i, int n) { return i < 0 ? 0 : i >= n ? n - 1 : i; }
}
