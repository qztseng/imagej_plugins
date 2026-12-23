package io.github.qztseng.ijmatch;

/** Complex FFT in double precision for lengths of the form 2^a 3^b 5^c (Stockham autosort). Thread-safe. StrictMath makes results equal on every Java version. */
final class Fft {
    final int n;
    private final int[] factors;
    private final double[] cos, sin;

    Fft(int n) {
        this.n = n;
        int[] f = new int[32];
        int k = 0, m = n;
        for (int p : new int[]{4, 2, 3, 5}) while (m % p == 0) { f[k++] = p; m /= p; }
        if (m != 1) throw new IllegalArgumentException("unsupported FFT length " + n);
        factors = java.util.Arrays.copyOf(f, k);
        cos = new double[n];
        sin = new double[n];
        for (int i = 0; i < n; i++) {
            cos[i] = StrictMath.cos(2 * Math.PI * i / n);
            sin[i] = -StrictMath.sin(2 * Math.PI * i / n);
        }
    }

    static boolean supported(int n) {
        for (int p : new int[]{2, 3, 5}) while (n % p == 0) n /= p;
        return n == 1;
    }

    /** Smallest supported length that is at least n. */
    static int goodSize(int n) {
        while (!supported(n)) n++;
        return n;
    }

    /**
     * Transforms {@code count} interleaved sequences: element i of sequence c is at index i*count+c.
     * The unscaled inverse is obtained by swapping the re and im arguments. xr/xi are work space;
     * the result always ends in re/im.
     */
    void transform(double[] re, double[] im, double[] xr, double[] xi, int count) {
        double[] ar = re, ai = im, br = xr, bi = xi;
        int l = 1, m = n;                        // l: length already combined, m: remaining length
        for (int p : factors) {
            m /= p;
            pass(p, l, m, count, ar, ai, br, bi);
            double[] t = ar; ar = br; br = t;
            t = ai; ai = bi; bi = t;
            l *= p;
        }
        if (ar != re) {
            System.arraycopy(ar, 0, re, 0, n * count);
            System.arraycopy(ai, 0, im, 0, n * count);
        }
    }

    // decimation in time: out[(j + q*l)*m' ...] with input blocks of stride m
    private void pass(int p, int l, int m, int count, double[] ar, double[] ai, double[] br, double[] bi) {
        final int s = m * count;                 // run of equal twiddle factors
        final double c3 = -0.5, s3 = -Math.sqrt(3) / 2;
        final double c51 = StrictMath.cos(2 * Math.PI / 5), c52 = StrictMath.cos(4 * Math.PI / 5);
        final double s51 = -StrictMath.sin(2 * Math.PI / 5), s52 = -StrictMath.sin(4 * Math.PI / 5);
        for (int j = 0; j < l; j++) {
            final int in = j * p * s, w = j * m;  // twiddle exp(-2 pi i j q / (l p)) = table[j*q*m]
            final int o0 = j * s, step = l * s;
            final double w1r = cos[w], w1i = sin[w];
            if (p == 2) {
                for (int k = 0; k < s; k++) {
                    int a = in + k, b = a + s, u = o0 + k, v = u + step;
                    double r = ar[b] * w1r - ai[b] * w1i, i = ar[b] * w1i + ai[b] * w1r;
                    br[v] = ar[a] - r; bi[v] = ai[a] - i;
                    br[u] = ar[a] + r; bi[u] = ai[a] + i;
                }
            } else if (p == 4) {
                final double w2r = cos[2 * w], w2i = sin[2 * w], w3r = cos[3 * w], w3i = sin[3 * w];
                for (int k = 0; k < s; k++) {
                    int a = in + k, b = a + s, c = b + s, d = c + s, u = o0 + k;
                    double r1 = ar[b] * w1r - ai[b] * w1i, i1 = ar[b] * w1i + ai[b] * w1r;
                    double r2 = ar[c] * w2r - ai[c] * w2i, i2 = ar[c] * w2i + ai[c] * w2r;
                    double r3 = ar[d] * w3r - ai[d] * w3i, i3 = ar[d] * w3i + ai[d] * w3r;
                    double p0r = ar[a] + r2, p0i = ai[a] + i2, m0r = ar[a] - r2, m0i = ai[a] - i2;
                    double p1r = r1 + r3, p1i = i1 + i3, m1r = r1 - r3, m1i = i1 - i3;
                    br[u] = p0r + p1r; bi[u] = p0i + p1i;
                    br[u + step] = m0r + m1i; bi[u + step] = m0i - m1r;
                    br[u + 2 * step] = p0r - p1r; bi[u + 2 * step] = p0i - p1i;
                    br[u + 3 * step] = m0r - m1i; bi[u + 3 * step] = m0i + m1r;
                }
            } else if (p == 3) {
                final double w2r = cos[2 * w], w2i = sin[2 * w];
                for (int k = 0; k < s; k++) {
                    int a = in + k, b = a + s, c = b + s, u = o0 + k;
                    double r1 = ar[b] * w1r - ai[b] * w1i, i1 = ar[b] * w1i + ai[b] * w1r;
                    double r2 = ar[c] * w2r - ai[c] * w2i, i2 = ar[c] * w2i + ai[c] * w2r;
                    double pr = r1 + r2, pi = i1 + i2, mr = s3 * (r1 - r2), mi = s3 * (i1 - i2);
                    double tr = ar[a] + c3 * pr, ti = ai[a] + c3 * pi;
                    br[u] = ar[a] + pr; bi[u] = ai[a] + pi;
                    br[u + step] = tr - mi; bi[u + step] = ti + mr;
                    br[u + 2 * step] = tr + mi; bi[u + 2 * step] = ti - mr;
                }
            } else {
                final double w2r = cos[2 * w], w2i = sin[2 * w], w3r = cos[3 * w], w3i = sin[3 * w], w4r = cos[4 * w], w4i = sin[4 * w];
                for (int k = 0; k < s; k++) {
                    int a = in + k, b = a + s, c = b + s, d = c + s, e = d + s, u = o0 + k;
                    double r1 = ar[b] * w1r - ai[b] * w1i, i1 = ar[b] * w1i + ai[b] * w1r;
                    double r2 = ar[c] * w2r - ai[c] * w2i, i2 = ar[c] * w2i + ai[c] * w2r;
                    double r3 = ar[d] * w3r - ai[d] * w3i, i3 = ar[d] * w3i + ai[d] * w3r;
                    double r4 = ar[e] * w4r - ai[e] * w4i, i4 = ar[e] * w4i + ai[e] * w4r;
                    double p1r = r1 + r4, p1i = i1 + i4, m1r = r1 - r4, m1i = i1 - i4;
                    double p2r = r2 + r3, p2i = i2 + i3, m2r = r2 - r3, m2i = i2 - i3;
                    double t1r = ar[a] + c51 * p1r + c52 * p2r, t1i = ai[a] + c51 * p1i + c52 * p2i;
                    double t2r = ar[a] + c52 * p1r + c51 * p2r, t2i = ai[a] + c52 * p1i + c51 * p2i;
                    double q1r = s51 * m1r + s52 * m2r, q1i = s51 * m1i + s52 * m2i;
                    double q2r = s52 * m1r - s51 * m2r, q2i = s52 * m1i - s51 * m2i;
                    br[u] = ar[a] + p1r + p2r; bi[u] = ai[a] + p1i + p2i;
                    br[u + step] = t1r - q1i; bi[u + step] = t1i + q1r;
                    br[u + 2 * step] = t2r - q2i; bi[u + 2 * step] = t2i + q2r;
                    br[u + 3 * step] = t2r + q2i; bi[u + 3 * step] = t2i - q2r;
                    br[u + 4 * step] = t1r + q1i; bi[u + 4 * step] = t1i - q1r;
                }
            }
        }
    }
}
