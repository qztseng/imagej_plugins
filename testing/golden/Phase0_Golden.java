import ij.*;
import ij.gui.Roi;
import ij.io.Opener;
import ij.measure.ResultsTable;
import ij.plugin.PlugIn;
import ij.process.*;
import java.awt.image.IndexColorModel;
import java.io.*;
import java.lang.reflect.Method;
import java.nio.*;
import java.security.MessageDigest;
import java.util.*;
import java.util.zip.*;

/**
 * Records what the UNMODIFIED plugins (JavaCV 1.4.4 / OpenCV 4.0.1) produce, as the reference for the port.
 * Works in plain ImageJ (main) and inside Fiji (as a plugin). One group per JVM:
 * match, adapt, align, piv, piv_options, fttc, focus. Writes GROUP.zip (raw data, little endian) and GROUP.tsv (index).
 * Known bugs are recorded as they are: these files describe legacy behaviour, not correct behaviour.
 */
public class Phase0_Golden implements PlugIn {
    static File samples, out;
    static ZipOutputStream zip;
    static PrintWriter tsv;

    public static void main(String[] a) {
        Thread t = new Thread() { public void run() {   // report a start-up dialog instead of hanging on it
            IJ.wait(20000);
            if (tsv != null) return;
            for (java.awt.Window w : java.awt.Window.getWindows()) if (w.isShowing() && w instanceof java.awt.Dialog)
                for (java.awt.Component c : deep(w)) if (c instanceof ij.gui.MultiLineLabel) try {
                    java.lang.reflect.Field f = ij.gui.MultiLineLabel.class.getDeclaredField("lines"); f.setAccessible(true);
                    System.out.println("START-UP DIALOG: " + Arrays.toString((String[]) f.get(c)));
                } catch (Exception e) { e.printStackTrace(); }
            System.out.flush(); Runtime.getRuntime().halt(4);
        } };
        t.setDaemon(true); t.start();
        new ImageJ(ImageJ.NO_SHOW);
        go(a[0], a[1], a[2]);
    }

    static List<java.awt.Component> deep(java.awt.Container k) {
        List<java.awt.Component> l = new ArrayList<java.awt.Component>();
        for (java.awt.Component c : k.getComponents()) { l.add(c); if (c instanceof java.awt.Container) l.addAll(deep((java.awt.Container) c)); }
        return l;
    }

    public void run(String arg) {
        String o = Macro.getOptions();
        go(Macro.getValue(o, "group", ""), Macro.getValue(o, "samples", ""), Macro.getValue(o, "out", ""));
    }

    static String trace(Throwable t) { StringWriter w = new StringWriter(); t.printStackTrace(new PrintWriter(w)); return w.toString(); }

    /** Fiji's Windows launcher shows no output, so the result also goes to a file. */
    static void status(String group, String text) {
        System.out.println(text); System.out.flush();
        try { PrintWriter w = new PrintWriter(new File(out, group + ".status"), "UTF-8"); w.println(text); w.close(); } catch (IOException e) { e.printStackTrace(); }
    }

    static void go(String group, String s, String o) {
        final String g = group;
        int rc = 1;
        try {
            samples = new File(s); out = new File(o); out.mkdirs();
            IJ.setExceptionHandler(new IJ.ExceptionHandler() {
                public void handle(Throwable t) { status(g, "GOLDEN FAILED " + g + "\n" + trace(t)); Runtime.getRuntime().halt(3); }
            });
            zip = new ZipOutputStream(new FileOutputStream(new File(out, group + ".zip")));
            tsv = new PrintWriter(new OutputStreamWriter(new FileOutputStream(new File(out, group + ".tsv")), "UTF-8"));
            tsv.print("name\ttype\twidth\theight\tsha256\tsummary\n");
            if (group.equals("match")) match();
            else if (group.equals("adapt")) adapt();
            else if (group.equals("align")) align();
            else if (group.equals("piv") || group.equals("piv_options")) piv(group.equals("piv_options"));
            else if (group.equals("fttc")) fttc();
            else if (group.equals("focus")) focus();
            else throw new IllegalArgumentException(group);
            zip.close(); tsv.close();
            status(group, "GOLDEN OK " + group + " java=" + System.getProperty("java.version") + " ij=" + IJ.getFullVersion() + " os=" + System.getProperty("os.name") + "/" + System.getProperty("os.arch"));
            rc = 0;
        } catch (Throwable t) { status(group, "GOLDEN FAILED " + group + "\n" + trace(t)); }
        Runtime.getRuntime().halt(rc);
    }

    // ---- storage
    static String sha(byte[] b) throws Exception {
        StringBuilder sb = new StringBuilder();
        for (byte x : MessageDigest.getInstance("SHA-256").digest(b)) sb.append(String.format("%02x", x & 255));
        return sb.toString();
    }
    static void put(String name, String type, int w, int h, byte[] b, String summary, boolean store) throws Exception {
        if (store) { ZipEntry e = new ZipEntry(name + "." + type); e.setTime(1577836800000L); zip.putNextEntry(e); zip.write(b); zip.closeEntry(); }
        tsv.print(name + "\t" + type + "\t" + w + "\t" + h + "\t" + sha(b) + "\t" + summary + "\n");
    }
    static byte[] raw(ImageProcessor ip) {
        int n = ip.getWidth() * ip.getHeight();
        if (ip instanceof ByteProcessor) return ((byte[]) ip.getPixels()).clone();
        ByteBuffer b = ByteBuffer.allocate(n * (ip instanceof ShortProcessor ? 2 : 4)).order(ByteOrder.LITTLE_ENDIAN);
        if (ip instanceof ShortProcessor) b.asShortBuffer().put((short[]) ip.getPixels());
        else if (ip instanceof FloatProcessor) b.asFloatBuffer().put((float[]) ip.getPixels());
        else b.asIntBuffer().put((int[]) ip.getPixels());
        return b.array();
    }
    static String type(ImageProcessor ip) { return ip instanceof ByteProcessor ? "u8" : ip instanceof ShortProcessor ? "u16" : ip instanceof FloatProcessor ? "f32" : "rgb"; }
    static void put(String name, ImageProcessor ip, String summary, boolean store) throws Exception { put(name, type(ip), ip.getWidth(), ip.getHeight(), raw(ip), summary, store); }
    static void put(String name, ImageStack st, String summary, boolean store) throws Exception {
        ByteArrayOutputStream b = new ByteArrayOutputStream();
        for (int i = 1; i <= st.getSize(); i++) b.write(raw(st.getProcessor(i)));
        put(name, type(st.getProcessor(1)), st.getWidth(), st.getHeight() * st.getSize(), b.toByteArray(), summary, store);
    }
    static void text(String name, String s) throws Exception { put(name, "txt", 0, 0, s.getBytes("UTF-8"), "", true); }

    // ---- inputs (java.util.Random is specified exactly, so these are identical on every JVM)
    static float[] texture(int w, int h, long seed, int smooth) {
        Random r = new Random(seed);
        float[] f = new float[w * h];
        for (int i = 0; i < f.length; i++) f[i] = r.nextInt(1000);
        for (int k = 0; k < smooth; k++) {
            float[] g = new float[f.length];
            for (int y = 0; y < h; y++) for (int x = 0; x < w; x++) {
                float s = 0;
                for (int dy = -1; dy <= 1; dy++) for (int dx = -1; dx <= 1; dx++)
                    s += f[Math.min(h - 1, Math.max(0, y + dy)) * w + Math.min(w - 1, Math.max(0, x + dx))];
                g[y * w + x] = s / 9f;
            }
            f = g;
        }
        float lo = Float.MAX_VALUE, hi = -lo;
        for (float v : f) { lo = Math.min(lo, v); hi = Math.max(hi, v); }
        for (int i = 0; i < f.length; i++) f[i] = (f[i] - lo) / (hi - lo);
        return f;
    }
    static ImageProcessor make(float[] f, int w, int bits, double off, double gain) {
        int h = f.length / w;
        ImageProcessor ip = bits == 8 ? new ByteProcessor(w, h) : bits == 16 ? new ShortProcessor(w, h) : new FloatProcessor(w, h);
        for (int i = 0; i < f.length; i++) { double v = off + gain * f[i]; if (bits == 32) ip.setf(i, (float) v); else ip.set(i, (int) v); }
        return ip;
    }
    static ImageProcessor cut(ImageProcessor ip, int x, int y, int w, int h) { ip.setRoi(x, y, w, h); ImageProcessor c = ip.crop(); ip.resetRoi(); return c; }
    static ImagePlus open(String n) { ImagePlus i = new Opener().openImage(new File(samples, n).getPath()); if (i == null) throw new RuntimeException("missing " + n); return i; }
    static void closeAll() { int[] ids = WindowManager.getIDList(); if (ids != null) for (int id : ids) { ImagePlus i = WindowManager.getImage(id); i.changes = false; i.close(); } }

    // ---- template matching: every method, every bit depth
    static Method tm, pm;
    static void match() throws Exception {
        ClassLoader cl = IJ.getClassLoader();
        tm = cl.loadClass("TemplateMatching.cvMatch_Template").getMethod("doMatch", ImageProcessor.class, ImageProcessor.class, int.class, boolean.class);
        pm = cl.loadClass("PIV.cvMatchTemplate").getMethod("doMatch", ImageProcessor.class, ImageProcessor.class, int.class, boolean.class);
        pm.setAccessible(true);
        float[] tex = texture(120, 100, 11, 2), noise = texture(97, 83, 12, 0), per = new float[64 * 64], flat = new float[90 * 70];
        for (int i = 0; i < per.length; i++) per[i] = (((i % 64) % 16) * 7 % 16 + ((i / 64) % 16) * 5 % 16) / 32f;
        ImageProcessor real = open("sample_image.tif").getProcessor(), realT = open("sample_template.tif").getProcessor();
        real = cut(real, 180, 140, 300, 220);
        for (int b : new int[]{8, 16, 32}) {
            double g = b == 8 ? 200 : b == 16 ? 40000 : 3.7, o = b == 8 ? 20 : b == 16 ? 500 : -1.2;
            ImageProcessor t = make(tex, 120, b, o, g);
            all("textured", b, t, cut(t, 41, 37, 32, 24));
            ImageProcessor n = make(noise, 97, b, o, g);
            all("noise_oddsize", b, n, cut(n, 60, 11, 17, 13));
            ImageProcessor p = make(per, 64, b, o, g);
            all("periodic_ties", b, p, cut(p, 16, 16, 16, 16));
            ImageProcessor f = make(flat, 90, b, o + 0.3 * g, 0);
            all("flat_image", b, f, cut(t, 41, 37, 20, 20));
            all("flat_template", b, t, cut(f, 0, 0, 20, 20));
            all("flat_both", b, f, cut(f, 0, 0, 20, 20));
            all("template_is_image", b, cut(t, 0, 0, 40, 40), cut(t, 0, 0, 40, 40));
            ImageProcessor lo = b == 8 ? make(tex, 120, 8, 200, 3) : make(tex, 120, b, 20000, 30);
            all("low_contrast_high_background", b, lo, cut(lo, 41, 37, 32, 24));
            ImageProcessor r = b == 8 ? real : b == 16 ? real.convertToShort(false) : real.convertToFloat();
            ImageProcessor rt = b == 8 ? realT : b == 16 ? realT.convertToShort(false) : realT.convertToFloat();
            if (b == 16) { r.multiply(150); rt.multiply(150); }
            all("sample", b, r, rt);
        }
        // version 1 read 8-bit pixels through getBufferedImage(), so display settings leaked into the result
        ImageProcessor c = make(tex, 120, 8, 20, 200); c.setMinAndMax(50, 150);
        all("display_range_50_150", 8, c, cut(c, 41, 37, 32, 24));
        ImageProcessor inv = make(tex, 120, 8, 20, 200); inv.invertLut();
        all("inverted_lut", 8, inv, cut(inv, 41, 37, 32, 24));
        byte[] R = new byte[256], G = new byte[256], B = new byte[256];
        for (int i = 0; i < 256; i++) { R[i] = (byte) i; G[i] = (byte) (255 - i); B[i] = (byte) (i / 2); }
        ImageProcessor col = make(tex, 120, 8, 20, 200); col.setColorModel(new IndexColorModel(8, 256, R, G, B));
        all("colour_lut", 8, col, cut(col, 41, 37, 32, 24));
        ImageProcessor c16 = make(tex, 120, 16, 500, 40000); c16.setMinAndMax(5000, 20000);
        all("display_range_16bit", 16, c16, cut(c16, 41, 37, 32, 24));
        // window sizes PIV really uses, through PIV's own copy of the wrapper
        int[][] sz = {{256, 128}, {128, 64}, {128, 48}, {96, 32}};
        for (int[] s : sz) for (int b : new int[]{8, 16}) {
            ImageProcessor im = make(texture(s[0], s[0], 77 + s[1], 1), s[0], b, b == 8 ? 10 : 200, b == 8 ? 230 : 3000);
            ImageProcessor tp = cut(im, (s[0] - s[1]) / 2 + 3, (s[0] - s[1]) / 2 - 5, s[1], s[1]);
            one("piv_" + s[0] + "_" + s[1] + "/" + b + "bit", im, tp, 5, pm, true);
        }
    }
    static void all(String name, int bits, ImageProcessor im, ImageProcessor tp) throws Exception {
        for (int m = 0; m < 6; m++) one(name + "/" + bits + "bit", im, tp, m, tm, m == 0);
    }
    static void one(String base, ImageProcessor im, ImageProcessor tp, int m, Method f, boolean inputs) throws Exception {
        if (inputs) { put(base + "/image", im, "", true); put(base + "/template", tp, "", true); }
        FloatProcessor r = (FloatProcessor) f.invoke(null, im, tp, m, false);
        float[] v = (float[]) r.getPixels();
        int lo = 0, hi = 0;
        for (int i = 1; i < v.length; i++) { if (v[i] < v[lo]) lo = i; if (v[i] > v[hi]) hi = i; }
        int w = r.getWidth();
        put(base + "/method" + m, r, "min=" + v[lo] + "@" + lo % w + "," + lo / w + " max=" + v[hi] + "@" + hi % w + "," + hi / w, true);
    }

    // ---- adaptive threshold through the real menu command
    static void adapt() throws Exception {
        ImageProcessor real = cut(open("sample_image.tif").getProcessor(), 180, 140, 300, 220);
        float[] t = texture(160, 120, 21, 1);
        for (int i = 0; i < t.length; i++) t[i] = 0.5f * t[i] + 0.5f * (i % 160) / 160f;
        ImageProcessor syn = make(t, 160, 8, 5, 245);
        ImageProcessor[] im = {real, syn};
        String[] nm = {"sample", "gradient"}, me = {"Mean", "[Weighted mean]"};
        for (int k = 0; k < 2; k++) {
            put(nm[k] + "/image", im[k], "", true);
            for (int m = 0; m < 2; m++) for (int b : new int[]{3, 5, 7, 9, 15, 31, 101}) for (String c : new String[]{"0", "2.5", "-3", "10"})
                thr(nm[k] + "/" + (m == 0 ? "mean" : "gaussian") + "_b" + b + "_c" + c, im[k], "using=" + me[m] + " from=" + b + " then=" + c, null);
        }
        thr("gradient/even_block_14", syn, "using=Mean from=14 then=0", null);
        thr("gradient/with_roi", syn, "using=Mean from=15 then=0", new Roi(30, 30, 40, 40));
        ImageProcessor d = syn.duplicate(); d.setMinAndMax(50, 150);
        thr("gradient/display_range_50_150", d, "using=Mean from=15 then=0", null);
        thr("gradient/output_mask", syn, "using=Mean from=15 then=0 output", null);
    }
    static void thr(String name, ImageProcessor src, String opt, Roi roi) throws Exception {
        ImagePlus imp = new ImagePlus("in", src.duplicate());
        imp.getProcessor().setMinAndMax(src.getMin(), src.getMax());
        imp.show();
        if (roi != null) imp.setRoi(roi);
        IJ.run(imp, "adaptiveThr ", opt);
        ImageProcessor r = opt.contains("output") ? WindowManager.getImage("Mask").getProcessor() : imp.getProcessor();
        int[] h = r.getHistogram();
        if (roi == null && h[0] + h[255] != r.getPixelCount()) throw new RuntimeException("not binary: " + name);
        put(name, r, "white=" + h[255], true);
        closeAll();
    }

    // ---- Align slices through the real menu command
    static void align() throws Exception {
        ImageStack all = open("stack to align.tif").getStack(), s8 = new ImageStack(200, 200), s16 = new ImageStack(200, 200);
        for (int i = 1; i <= 5; i++) { s8.addSlice(all.getProcessor(i).duplicate()); ImageProcessor p = all.getProcessor(i).convertToShort(false); p.multiply(180); p.add(300); s16.addSlice(p); }
        put("input_8bit", s8, "5 slices", true);
        put("input_16bit", s16, "5 slices", true);
        for (int b : new int[]{8, 16}) for (int m = 0; m < 6; m++) for (int sw : new int[]{0, 20}) for (int mode = 0; mode < 3; mode++)
            al(b, b == 8 ? s8 : s16, m, sw, mode, 1);
        al(8, s8, 5, 0, 0, 3); al(16, s16, 5, 20, 1, 3);
    }
    static void al(int b, ImageStack src, int m, int sw, int mode, int ref) throws Exception {
        ImagePlus imp = new ImagePlus("t", src.duplicate());
        imp.show();
        ResultsTable.getResultsTable().reset();
        IJ.run(imp, "Align slices in stack...", "method=" + m + " windowsizex=70 windowsizey=60 x0=60 y0=65 swindow=" + sw
                + " subpixel=" + (mode > 0) + " itpmethod=" + (mode == 2 ? 1 : 0) + " ref.slice=" + ref + " show=true");
        ResultsTable t = ResultsTable.getResultsTable();
        if (t.getCounter() != 4) throw new RuntimeException("rows " + t.getCounter());
        StringBuilder sb = new StringBuilder("slice\tdX\tdY\n");
        for (int i = 0; i < 4; i++) sb.append((int) t.getValue("Slice", i)).append('\t').append(t.getValue("dX", i)).append('\t').append(t.getValue("dY", i)).append('\n');
        String n = b + "bit/method" + m + "_search" + sw + "_" + new String[]{"whole", "subpixel_itp0", "subpixel_itp1"}[mode] + "_ref" + ref;
        text(n + "/shifts", sb.toString());
        put(n + "/aligned", imp.getStack(), "", m == 5);
        closeAll();
    }

    // ---- PIV in batch mode (the only mode without dialogs)
    static void piv(boolean options) throws Exception {
        ImagePlus s = open("PIV test image stack.tif");
        ImageStack s16 = s.getStack(), s8 = new ImageStack(s.getWidth(), s.getHeight());
        double lo = 65535, hi = 0;
        for (int i = 1; i <= 2; i++) { ImageStatistics q = s16.getProcessor(i).getStatistics(); lo = Math.min(lo, q.min); hi = Math.max(hi, q.max); }
        for (int i = 1; i <= 2; i++) { ImageProcessor p = s16.getProcessor(i), o = new ByteProcessor(p.getWidth(), p.getHeight()); for (int k = 0; k < p.getPixelCount(); k++) o.set(k, (int) ((p.get(k) - lo) * 255 / (hi - lo))); s8.addSlice(o); }
        put("input_8bit", s8, "2 slices, derived from the 16-bit sample", true);
        String three = "piv1=128 sw1=256 vs1=64 piv2=64 sw2=128 vs2=32 piv3=48 sw3=128 vs3=16 correlation=0.6";
        if (options) {
            pv("ncc3_16bit_nmt", s16, three + " postprocessing=NMT postprocessing_0=0.2 postprocessing_1=5");
            pv("ncc3_16bit_dmt", s16, three + " postprocessing=DMT postprocessing_0=3 postprocessing_1=1");
            pv("ncc3_16bit_advanced_check", s16, three + " use");
            pv("ncc3_16bit_nocheck_noreplace", s16, three + " disable don't");
            pv("ncc3_16bit_threshold0.8", s16, three.replace("0.6", "0.8"));
            return;
        }
        pv("ncc3_16bit", s16, three + " postprocessing=None");
        pv("ncc3_8bit", s8, three);
        pv("ncc1_16bit", s16, "piv1=32 sw1=96 vs1=16 piv2=0 sw2=0 vs2=0 piv3=0 sw3=0 vs3=0 correlation=0.6");
        pv("xcorr3_16bit", s16, "piv1=128 sw1=128 vs1=64 piv2=64 sw2=64 vs2=32 piv3=32 sw3=32 vs3=16 correlation=0.6");
        pv("xcorr3_8bit", s8, "piv1=128 sw1=128 vs1=64 piv2=64 sw2=64 vs2=32 piv3=32 sw3=32 vs3=16 correlation=0.6");
    }
    static void pv(String name, ImageStack src, String opt) throws Exception {
        File d = new File(out, "tmp_" + name); d.mkdirs();
        ImagePlus imp = new ImagePlus("in", src.duplicate());
        imp.show();
        IJ.run(imp, "iterative PIV(Advanced)...", opt + " batch path=[" + d.getPath().replace('\\', '/') + "/]");
        File[] fs = d.listFiles(); Arrays.sort(fs);
        int n = 0;
        for (File f : fs) {
            byte[] b = java.nio.file.Files.readAllBytes(f.toPath());
            if (f.getName().endsWith(".txt")) { n++; put(name + "/" + f.getName().replace(".txt", ""), "txt", 0, 0, b, "vectors=" + new String(b, "UTF-8").split("\n").length, true); }
            f.delete();
        }
        d.delete();
        if (n == 0) throw new RuntimeException("no PIV output for " + name);
        closeAll();
    }

    // ---- FTTC, fed with a displacement file recorded by the PIV group
    static void fttc() throws Exception {
        File d = new File(out, "tmp_fttc"); d.mkdirs();
        ZipFile z = new ZipFile(new File(out, "piv.zip"));
        String[][] in = {{"odd_grid", "ncc3_16bit/in_PIV3_disp.txt"}, {"even_grid", "xcorr3_16bit/in_PIV3_disp.txt"}};
        for (String[] k : in) for (String l : new String[]{"0", "0.000000001", "0.00000001"}) {
            File f = new File(d, "disp.txt");
            InputStream i = z.getInputStream(z.getEntry(k[1])); FileOutputStream o = new FileOutputStream(f);
            byte[] buf = new byte[65536]; int n; while ((n = i.read(buf)) > 0) o.write(buf, 0, n); o.close();
            IJ.run("FTTC ", "pixel=0.1 poisson=0.5 young's=5000 regularization=" + l + " select=[" + f.getPath().replace('\\', '/') + "]");
            File r = new File(d, "Traction_disp.txt");
            byte[] b = java.nio.file.Files.readAllBytes(r.toPath());
            put(k[0] + "/lambda" + l, "txt", 0, 0, b, "input=" + k[1] + " rows=" + new String(b, "UTF-8").split("\n").length, true);
            for (File x : d.listFiles()) x.delete();
            closeAll();
        }
        d.delete();
    }

    // ---- Find focused slices
    static void focus() throws Exception {
        ImageStack all = open("stack to align.tif").getStack();
        for (int b : new int[]{8, 16, 32}) {
            ImageStack st = new ImageStack(200, 200);
            int[] blur = {3, 2, 1, 0, 1, 2};
            for (int i = 0; i < 6; i++) {
                ImageProcessor p = all.getProcessor(1).duplicate();
                for (int k = 0; k < blur[i]; k++) p.smooth();
                if (b == 16) { p = p.convertToShort(false); p.multiply(150); }
                if (b == 32) { p = p.convertToFloat(); p.multiply(0.01); }
                st.addSlice("s" + (i + 1), p);
            }
            put(b + "bit/input", st, "6 slices", true);
            for (String o : new String[]{"select=80 variance=0 select_only", "select=10 variance=0 select_only", "select=10 variance=0 edge", "select=60 variance=0"}) {
                ImagePlus imp = new ImagePlus("t", st.duplicate());
                imp.show();
                IJ.run(imp, "Find focused slices", o + " log");
                ImagePlus r = null;    // by title: which window is current depends on the window system's timing
                int[] ids = WindowManager.getIDList();
                if (ids != null) for (int id : ids) if (WindowManager.getImage(id).getTitle().startsWith("Focused slices")) r = WindowManager.getImage(id);
                if (r == null) throw new RuntimeException("no output");
                StringBuilder sb = new StringBuilder();
                for (int i = 1; i <= r.getStackSize(); i++) sb.append(r.getStack().getSliceLabel(i)).append(' ');
                ResultsTable t = ResultsTable.getResultsTable("Find_Focus");
                if (t != null) for (int i = 0; i < t.getCounter(); i++) sb.append("\n").append((int) t.getValue("Slice", i)).append('\t').append(t.getValue("Variance", i));
                text(b + "bit/" + o.replace(' ', '_').replace('=', '-') + "/order_and_variance", sb.toString());
                closeAll();
            }
        }
    }
}
