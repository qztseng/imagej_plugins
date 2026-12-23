package io.github.qztseng.ijmatch;

import ij.process.ByteProcessor;
import ij.process.FloatProcessor;
import ij.process.ImageProcessor;
import ij.process.ShortProcessor;
import java.awt.image.BufferedImage;
import java.awt.image.Raster;
import java.util.Arrays;

/**
 * Pure-Java replacement for OpenCV's cvMatchTemplate. The normalisation, the rules for flat regions and the
 * 1/65535 scaling of 16-bit images follow OpenCV 4.0.1 as called by version 1 of these plugins, so results
 * agree within rounding (see testing/golden).
 */
public final class TemplateMatcher {
    public static final int SQDIFF = 0, SQDIFF_NORMED = 1, CCORR = 2, CCORR_NORMED = 3, CCOEFF = 4, CCOEFF_NORMED = 5;
    private static final double DBL_EPSILON = 2.220446049250313e-16, FLT_EPSILON = 1.1920928955078125e-7;

    private TemplateMatcher() { }

    /** Result size is (image - template + 1). Both images must have the same bit depth (8, 16 or 32). */
    public static FloatProcessor match(ImageProcessor image, ImageProcessor template, int method) {
        if (image.getBitDepth() != template.getBitDepth())
            throw new IllegalArgumentException("Image and template need to have the same bit depth");
        int w = image.getWidth(), h = image.getHeight(), tw = template.getWidth(), th = template.getHeight();
        if (tw > w || th > h) throw new IllegalArgumentException("The template is larger than the image");
        return new FloatProcessor(w - tw + 1, h - th + 1, match(pixels(image), w, h, pixels(template), tw, th, method), null);
    }

    /** 8-bit pixels as version 1 saw them: through getBufferedImage(), so a changed display range is applied. */
    static byte[] displayed8bit(ImageProcessor ip) {
        BufferedImage bi = ip.getBufferedImage();
        Raster r = bi.getRaster();
        int w = ip.getWidth(), h = ip.getHeight();
        byte[] b = new byte[w * h];
        int[] line = new int[w];
        for (int y = 0; y < h; y++) {
            r.getSamples(0, y, w, 1, 0, line);
            for (int x = 0; x < w; x++) b[y * w + x] = (byte) line[x];
        }
        return b;
    }

    private static float[] pixels(ImageProcessor ip) {
        float[] f;
        if (ip instanceof ByteProcessor) {
            byte[] b = displayed8bit(ip);
            f = new float[b.length];
            for (int i = 0; i < f.length; i++) f[i] = b[i] & 255;
        } else if (ip instanceof ShortProcessor) {
            short[] s = (short[]) ip.getPixels();
            f = new float[s.length];
            for (int i = 0; i < f.length; i++) f[i] = (float) ((s[i] & 0xffff) * (1 / 65535.0));
        } else if (ip instanceof FloatProcessor) {
            f = (float[]) ip.getPixels();
        } else {
            throw new IllegalArgumentException("Unsupported image type");
        }
        return f;
    }

    static float[] match(float[] img, int w, int h, float[] tpl, int tw, int th, int method) {
        int rw = w - tw + 1, rh = h - th + 1;
        float[] out = new float[rw * rh];
        double area = (double) tw * th, mean = 0, sq = 0, var = 0;
        for (float v : tpl) { mean += v; sq += (double) v * v; }
        mean /= area;
        for (float v : tpl) var += (v - mean) * (v - mean);
        var /= area;
        if (method == CCOEFF_NORMED && var < DBL_EPSILON) { Arrays.fill(out, 1f); return out; }

        double[] dot = Correlation.correlate(img, w, h, tpl, tw, th);
        if (method == CCORR) {
            for (int i = 0; i < out.length; i++) out[i] = (float) dot[i];
            return out;
        }
        boolean coeff = method == CCOEFF || method == CCOEFF_NORMED, normed = (method & 1) == 1, diff = method <= SQDIFF_NORMED;
        double tplNorm = Math.sqrt(coeff ? var * area : sq);
        // running column sums of the window rows, summed again along x: exact enough and needs little memory
        int s = w + 1;
        double[] sum = coeff ? new double[s * (h + 1)] : null, sum2 = normed || diff ? new double[s * (h + 1)] : null;
        for (int y = 0; y < h; y++) {
            double a = 0, b = 0;
            for (int x = 0; x < w; x++) {
                double v = img[y * w + x];
                int i = (y + 1) * s + x + 1;
                if (sum != null) { a += v; sum[i] = sum[i - s] + a; }
                if (sum2 != null) { b += v * v; sum2[i] = sum2[i - s] + b; }
            }
        }
        for (int y = 0; y < rh; y++) for (int x = 0; x < rw; x++) {
            int i = y * rw + x, p = y * s + x, q = p + th * s;
            double num = dot[i], win2 = 0, winMean2 = 0;
            if (coeff) {
                double t = sum[p] - sum[p + tw] - sum[q] + sum[q + tw];
                num -= t * mean;
                winMean2 = t * t / area;
            }
            if (sum2 != null) {
                win2 = sum2[p] - sum2[p + tw] - sum2[q] + sum2[q + tw];
                if (diff) num = Math.max(win2 - 2 * num + sq, 0);
            }
            if (normed) {
                double d = Math.max(win2 - winMean2, 0);
                double t = d <= Math.min(0.5, 10 * FLT_EPSILON * win2) ? 0 : Math.sqrt(d) * tplNorm;
                if (Math.abs(num) < t) num /= t;
                else if (Math.abs(num) < t * 1.125) num = num > 0 ? 1 : -1;
                else num = method == SQDIFF_NORMED ? 1 : 0;
            }
            out[i] = (float) num;
        }
        return out;
    }
}
