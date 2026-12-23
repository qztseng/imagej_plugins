package io.github.qztseng.ijmatch;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import ij.process.*;
import java.io.*;
import java.nio.*;
import java.util.*;
import java.util.zip.*;
import org.junit.Test;

/** Compares the port with what the unmodified plugins produced with OpenCV 4.0.1 (testing/golden/reference). */
public class GoldenTest {
    private static final File REF = new File(System.getProperty("golden.dir", "../../testing/golden/reference"));

    private static Map<String, String[]> index(String g) throws IOException {
        Map<String, String[]> m = new LinkedHashMap<String, String[]>();
        BufferedReader r = new BufferedReader(new InputStreamReader(new FileInputStream(new File(REF, g + ".tsv")), "UTF-8"));
        r.readLine();
        for (String l; (l = r.readLine()) != null; ) { String[] f = l.split("\t", -1); m.put(f[0], f); }
        r.close();
        return m;
    }

    private static ImageProcessor load(ZipFile z, String[] f) throws IOException {
        int w = Integer.parseInt(f[2]), h = Integer.parseInt(f[3]), bytes = f[1].equals("u8") ? 1 : f[1].equals("u16") ? 2 : 4;
        byte[] b = new byte[w * h * bytes];
        new DataInputStream(z.getInputStream(z.getEntry(f[0] + "." + f[1]))).readFully(b);
        ByteBuffer d = ByteBuffer.wrap(b).order(ByteOrder.LITTLE_ENDIAN);
        if (bytes == 1) return new ByteProcessor(w, h, b, null);
        if (bytes == 2) { short[] s = new short[w * h]; d.asShortBuffer().get(s); return new ShortProcessor(w, h, s, null); }
        float[] v = new float[w * h]; d.asFloatBuffer().get(v); return new FloatProcessor(w, h, v);
    }

    @Test public void everyMatchingMethodAgreesWithOpenCV() throws Exception {
        ZipFile z = new ZipFile(new File(REF, "match.zip"));
        Map<String, String[]> idx = index("match");
        double worst = 0; String where = ""; int n = 0;
        for (String[] f : idx.values()) {
            int k = f[0].indexOf("/method");
            if (k < 0) continue;
            String base = f[0].substring(0, k);
            int m = f[0].charAt(k + 7) - '0';
            ImageProcessor im = load(z, idx.get(base + "/image")), tp = load(z, idx.get(base + "/template"));
            String ref = f[0];
            if (base.startsWith("display_range_50_150")) {      // must not matter: same pixels, and so same result, as "textured"
                im.setMinAndMax(50, 150); tp.setMinAndMax(50, 150);
                ref = ref.replace("display_range_50_150", "textured");
            }
            float[] want = (float[]) load(z, idx.get(ref)).getPixels(), got = (float[]) TemplateMatcher.match(im, tp, m).getPixels();
            assertEquals(want.length, got.length);
            // un-normalised values are judged against the size of the terms they are computed from
            double scale = 1;
            if ((m & 1) == 0) {
                double unit = im.getBitDepth() == 16 ? 1 / 65535.0 : 1, a = 0, b = 0;
                for (int i = 0; i < im.getPixelCount(); i++) a = Math.max(a, Math.abs(im.getf(i) * unit));
                for (int i = 0; i < tp.getPixelCount(); i++) b += Math.abs(tp.getf(i) * unit);
                scale = a * b;
            }
            double err = 0;
            for (int i = 0; i < want.length; i++) err = Math.max(err, Math.abs(want[i] - got[i]) / scale);
            if (err > worst) { worst = err; where = f[0]; }
            // the exempted maps are checked by normalisedCorrelationAgreesWithExactArithmetic
            if (err > 5e-5) System.out.println(String.format("  %-50s %.3g", f[0], err));
            if (!f[0].matches("low_contrast_high_background/.*/method5")) assertTrue(f[0] + " differs by " + err, err < 5e-5);
            if (!base.matches("flat.*|.*periodic.*|.*low_contrast.*")) assertEquals("best match of " + f[0], best(want, m), best(got, m));
            n++;
        }
        System.out.println("matching: " + n + " maps, worst difference " + worst + " in " + where);
        assertTrue(n > 180);
    }

    private static int best(float[] v, int m) {
        int b = 0;
        for (int i = 1; i < v.length; i++) if (m < 2 ? v[i] < v[b] : v[i] > v[b]) b = i;
        return b;
    }

    @Test public void adaptiveThresholdAgreesWithOpenCV() throws Exception {
        ZipFile z = new ZipFile(new File(REF, "adapt.zip"));
        Map<String, String[]> idx = index("adapt");
        int n = 0, exact = 0, pixels = 0;
        for (String[] f : idx.values()) {
            java.util.regex.Matcher p = java.util.regex.Pattern.compile("(\\w+)/(mean|gaussian)_b(\\d+)_c(.+)").matcher(f[0]);
            if (!p.matches()) continue;
            byte[] want = (byte[]) load(z, f).getPixels();
            byte[] got = (byte[]) AdaptiveThreshold.apply(load(z, idx.get(p.group(1) + "/image")), p.group(2).equals("mean") ? 0 : 1,
                    Integer.parseInt(p.group(3)), Double.parseDouble(p.group(4))).getPixels();
            int d = 0;
            for (int i = 0; i < want.length; i++) if (want[i] != got[i]) d++;
            assertTrue(f[0] + ": " + d + " pixels differ", d <= want.length / 10000);
            n++; pixels += d; if (d == 0) exact++;
        }
        System.out.println("adaptive threshold: " + exact + " of " + n + " identical, " + pixels + " pixels differ in total");
        assertEquals(112, n);
    }

    /** Tiling must not change the result: compare with the plain double loop for awkward sizes. */
    @Test public void tiledCorrelationEqualsDirectSum() {
        Random r = new Random(3);
        for (int[] c : new int[][]{{61, 47, 7, 5}, {331, 97, 11, 90}, {700, 401, 9, 13}, {50, 50, 50, 50}, {200, 1, 30, 1}, {97, 260, 1, 1}}) {
            float[] a = new float[c[0] * c[1]], t = new float[c[2] * c[3]];
            for (int i = 0; i < a.length; i++) a[i] = r.nextInt(256);
            for (int i = 0; i < t.length; i++) t[i] = r.nextInt(256);
            double[] got = Correlation.correlate(a, c[0], c[1], t, c[2], c[3]);
            int rw = c[0] - c[2] + 1, rh = c[1] - c[3] + 1;
            for (int y = 0; y < rh; y += 3) for (int x = 0; x < rw; x += 3) {
                double s = 0;
                for (int v = 0; v < c[3]; v++) for (int u = 0; u < c[2]; u++) s += (double) a[(y + v) * c[0] + x + u] * t[v * c[2] + u];
                assertEquals(s, got[y * rw + x], 1e-3);
            }
        }
    }

    /** Exact rational arithmetic as referee, for the images where OpenCV's single-precision FFT loses accuracy. */
    @Test public void normalisedCorrelationAgreesWithExactArithmetic() throws Exception {
        ZipFile z = new ZipFile(new File(REF, "match.zip"));
        Map<String, String[]> idx = index("match");
        for (String base : new String[]{"low_contrast_high_background/8bit", "low_contrast_high_background/16bit", "low_contrast_high_background/32bit", "textured/32bit"}) {
            if (!idx.containsKey(base + "/image")) { System.out.println("no " + base); continue; }
            ImageProcessor im = load(z, idx.get(base + "/image")), tp = load(z, idx.get(base + "/template"));
            float[] cv = (float[]) load(z, idx.get(base + "/method5")).getPixels(), got = (float[]) TemplateMatcher.match(im, tp, 5).getPixels();
            int tw = tp.getWidth(), th = tp.getHeight(), rw = im.getWidth() - tw + 1, rh = im.getHeight() - th + 1;
            double unit = im.getBitDepth() == 16 ? 1 / 65535.0 : 1, eCv = 0, ePort = 0, flatPort = 0, flatCv = 0, minT = 1e9, maxT = -1e9;
            int checked = 0, flat = 0;
            java.math.BigDecimal n = new java.math.BigDecimal(tw * th), st = java.math.BigDecimal.ZERO, st2 = st;
            java.math.BigDecimal[] t = new java.math.BigDecimal[tw * th], a = new java.math.BigDecimal[im.getPixelCount()];
            for (int i = 0; i < t.length; i++) { t[i] = new java.math.BigDecimal((float) (tp.getf(i) * unit)); st = st.add(t[i]); st2 = st2.add(t[i].multiply(t[i])); minT = Math.min(minT, tp.getf(i)); maxT = Math.max(maxT, tp.getf(i)); }
            for (int i = 0; i < a.length; i++) a[i] = new java.math.BigDecimal((float) (im.getf(i) * unit));
            for (int y = 0; y < rh; y += 11) for (int x = 0; x < rw; x += 11) {
                java.math.BigDecimal si = java.math.BigDecimal.ZERO, si2 = si, d = si;
                for (int v = 0; v < th; v++) for (int u = 0; u < tw; u++) {
                    java.math.BigDecimal p = a[(y + v) * im.getWidth() + x + u];
                    si = si.add(p); si2 = si2.add(p.multiply(p)); d = d.add(p.multiply(t[v * tw + u]));
                }
                double num = n.multiply(d).subtract(si.multiply(st)).doubleValue();
                double den = Math.sqrt(n.multiply(si2).subtract(si.multiply(si)).doubleValue()) * Math.sqrt(n.multiply(st2).subtract(st.multiply(st)).doubleValue());
                double e = num / den;
                checked++;
                // OpenCV's rule, kept on purpose: contrast tiny compared with brightness counts as flat and scores 0
                double win2 = si2.doubleValue(), dev = n.multiply(si2).subtract(si.multiply(si)).doubleValue() / t.length;
                if (dev <= Math.min(0.5, 10 * 1.1920928955078125e-7 * win2)) {
                    flat++;
                    flatPort = Math.max(flatPort, Math.abs(got[y * rw + x]));
                    flatCv = Math.max(flatCv, Math.abs(cv[y * rw + x]));
                    continue;
                }
                eCv = Math.max(eCv, Math.abs(cv[y * rw + x] - e)); ePort = Math.max(ePort, Math.abs(got[y * rw + x] - e));
            }
            System.out.printf("exact check %s (template %s..%s): OpenCV off by %.3g, port off by %.3g; %d of %d positions count as flat, largest score there: OpenCV %.3g, port %.3g%n", base, minT, maxT, eCv, ePort, flat, checked, flatCv, flatPort);
            assertTrue(base + " port off by " + ePort, ePort < 1e-5);
        }
    }
}
