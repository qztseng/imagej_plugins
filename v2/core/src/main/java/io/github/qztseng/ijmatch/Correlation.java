package io.github.qztseng.ijmatch;

import java.util.Map;
import java.util.concurrent.ConcurrentHashMap;
import java.util.stream.IntStream;

/**
 * Sliding dot product of an image with a template at every position where the template fits.
 * The image is cut into overlapping tiles (overlap-save), so memory does not grow with the image,
 * and two tiles share one complex FFT because both image and template are real.
 */
final class Correlation {
    private static final Map<Integer, Fft> PLANS = new ConcurrentHashMap<Integer, Fft>();
    private static final int[] SIZES = sizes();
    private static final int COLS = 8;           // columns transformed together, for cache use

    private Correlation() { }

    private static int[] sizes() {
        int[] s = new int[400];
        int k = 0;
        for (int n = 1; n <= 32768; n++) if (Fft.supported(n)) s[k++] = n;
        return java.util.Arrays.copyOf(s, k);
    }

    private static Fft plan(int n) {
        Fft f = PLANS.get(n);
        if (f == null) { f = new Fft(n); PLANS.put(n, f); }
        return f;
    }

    /** Candidate FFT lengths along one axis: from the template length to the whole image length. */
    private static int[] candidates(int image, int tpl) {
        int whole = Fft.goodSize(image), k = 0;
        int[] c = new int[SIZES.length + 1];
        for (int n : SIZES) if (n >= Math.min(whole, Math.max(16, tpl + tpl / 4)) && n < whole) c[k++] = n;
        c[k++] = whole;
        return java.util.Arrays.copyOf(c, k);
    }

    static double[] correlate(final float[] img, final int w, final int h, float[] tpl, final int tw, final int th) {
        final int rw = w - tw + 1, rh = h - th + 1;
        final double[] out = new double[rw * rh];
        int bestX = 0, bestY = 0;
        double best = Double.MAX_VALUE;
        for (int nx : candidates(w, tw)) {
            int tx = (rw + nx - tw) / (nx - tw + 1);
            for (int ny : candidates(h, th)) {
                long tiles = (long) tx * ((rh + ny - th) / (ny - th + 1));
                double area = (double) nx * ny;
                double cost = ((tiles + 1) / 2 + 0.5) * area * (Math.log(area) + 3) * (area > 65536 ? 1.25 : 1);
                if (cost < best) { best = cost; bestX = nx; bestY = ny; }
            }
        }
        final int nx = bestX, ny = bestY, sx = nx - tw + 1, sy = ny - th + 1;
        final int tx = (rw + sx - 1) / sx, tiles = tx * ((rh + sy - 1) / sy);
        final Fft fx = plan(nx), fy = plan(ny);
        final double[] tr = new double[nx * ny], ti = new double[nx * ny];
        for (int y = 0; y < th; y++) for (int x = 0; x < tw; x++) tr[y * nx + x] = tpl[y * tw + x];
        Work k0 = new Work(nx, ny);
        forward(tr, ti, fx, fy, th, k0);
        final int pairs = (tiles + 1) / 2;
        IntStream range = IntStream.range(0, pairs);
        if (pairs > 1 && (double) w * h > 200000) range = range.parallel();
        final ThreadLocal<Work> work = ThreadLocal.withInitial(() -> new Work(nx, ny));
        range.forEach(p -> {
            Work k = work.get();
            java.util.Arrays.fill(k.re, 0);
            java.util.Arrays.fill(k.im, 0);
            int a = 2 * p, b = a + 1;
            int rows = load(img, w, h, k.re, nx, ny, (a % tx) * sx, (a / tx) * sy);
            if (b < tiles) rows = Math.max(rows, load(img, w, h, k.im, nx, ny, (b % tx) * sx, (b / tx) * sy));
            forward(k.re, k.im, fx, fy, rows, k);
            for (int i = 0; i < k.re.length; i++) {      // times the conjugate template spectrum
                double r = k.re[i] * tr[i] + k.im[i] * ti[i];
                k.im[i] = k.im[i] * tr[i] - k.re[i] * ti[i];
                k.re[i] = r;
            }
            inverse(k.re, k.im, fx, fy, Math.min(sy, rh), k);
            store(k.re, nx, out, rw, rh, (a % tx) * sx, (a / tx) * sy, sx, sy);
            if (b < tiles) store(k.im, nx, out, rw, rh, (b % tx) * sx, (b / tx) * sy, sx, sy);
        });
        return out;
    }

    private static final class Work {
        final double[] re, im, a, b, c, d;
        Work(int nx, int ny) {
            re = new double[nx * ny]; im = new double[nx * ny];
            int m = Math.max(nx, ny * COLS);
            a = new double[m]; b = new double[m]; c = new double[m]; d = new double[m];
        }
    }

    private static int load(float[] img, int w, int h, double[] d, int nx, int ny, int x0, int y0) {
        int cw = Math.min(nx, w - x0), ch = Math.min(ny, h - y0);
        for (int y = 0; y < ch; y++) for (int x = 0, s = (y0 + y) * w + x0, t = y * nx; x < cw; x++) d[t + x] = img[s + x];
        return ch;
    }

    private static void store(double[] d, int nx, double[] out, int rw, int rh, int x0, int y0, int sx, int sy) {
        int cw = Math.min(sx, rw - x0), ch = Math.min(sy, rh - y0);
        double n = 1.0 / d.length;
        for (int y = 0; y < ch; y++) for (int x = 0, s = y * nx, t = (y0 + y) * rw + x0; x < cw; x++) out[t + x] = d[s + x] * n;
    }

    private static void rows(double[] re, double[] im, Fft f, int count, Work k) {
        int n = f.n;
        for (int y = 0; y < count; y++) {
            System.arraycopy(re, y * n, k.a, 0, n);
            System.arraycopy(im, y * n, k.b, 0, n);
            f.transform(k.a, k.b, k.c, k.d, 1);
            System.arraycopy(k.a, 0, re, y * n, n);
            System.arraycopy(k.b, 0, im, y * n, n);
        }
    }

    private static void columns(double[] re, double[] im, int nx, Fft f, Work k) {
        int n = f.n;
        for (int x = 0; x < nx; x += COLS) {
            int m = Math.min(COLS, nx - x);
            for (int y = 0; y < n; y++) for (int i = 0, s = y * nx + x, t = y * m; i < m; i++) { k.a[t + i] = re[s + i]; k.b[t + i] = im[s + i]; }
            f.transform(k.a, k.b, k.c, k.d, m);
            for (int y = 0; y < n; y++) for (int i = 0, s = y * nx + x, t = y * m; i < m; i++) { re[s + i] = k.a[t + i]; im[s + i] = k.b[t + i]; }
        }
    }

    private static void forward(double[] re, double[] im, Fft fx, Fft fy, int usedRows, Work k) {
        rows(re, im, fx, usedRows, k);           // the remaining rows are zero
        columns(re, im, fx.n, fy, k);
    }

    /** Unscaled inverse; only the first neededRows rows are valid. Swapping re and im inverts the direction. */
    private static void inverse(double[] re, double[] im, Fft fx, Fft fy, int neededRows, Work k) {
        columns(im, re, fx.n, fy, k);
        rows(im, re, fx, neededRows, k);
    }
}
