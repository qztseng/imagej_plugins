package PIV;

import ij.IJ;
import ij.ImagePlus;
import ij.Macro;
import ij.gui.GenericDialog;
import ij.gui.MultiLineLabel;
import ij.gui.NonBlockingGenericDialog;
import ij.gui.OvalRoi;
import ij.gui.Overlay;
import ij.gui.Roi;
import ij.process.ColorProcessor;
import ij.util.Tools;
import java.awt.Checkbox;
import java.awt.Color;
import java.awt.Component;
import java.awt.Dimension;
import java.awt.Label;
import java.awt.Rectangle;
import java.awt.TextField;
import java.awt.event.ItemEvent;
import java.awt.event.ItemListener;
import java.awt.event.TextEvent;
import java.awt.event.TextListener;

/**
 * Settings, calculation and dialog of the PIV post-processing. The result is always calculated from the original data,
 * so changing a setting never adds to an earlier attempt and nothing has to be restored.
 */
final class PostProcess {
    static final class Settings {
        boolean nmt, dmt, highlight = true;
        double noise = 0.2, threshold = 5, c1 = 3, c2 = 1;
        int repeat = 1;

        public String toString() {
            String s = "";
            if (nmt) s += "normalized median test (noise " + noise + ", threshold " + threshold + ")";
            if (dmt) s += (nmt ? ", then " : "") + "dynamic mean test (C1 " + c1 + ", C2 " + c2 + ")";
            if (s.isEmpty()) return "none";
            return repeat > 1 ? s + ", " + repeat + " times" : s;
        }
    }

    /** Values of the last interactive use. Macros start from the documented defaults instead. */
    private static Settings last = new Settings();

    private PostProcess() { }

    /** Returns a new array; the input is not changed. Rows need at least 16 columns. */
    static double[][] apply(double[][] piv, int nx, int ny, Settings s) {
        double[][] r = new double[piv.length][];
        for (int i = 0; i < r.length; i++) r[i] = piv[i].clone();
        PivFilter f = new PivFilter(nx, ny);
        for (int n = 0; n < s.repeat; n++) {
            if (s.nmt) r = f.replaceByMedian(f.normalizedMedianTest(r, s.noise, s.threshold));
            if (s.dmt) r = f.replaceByMedian(f.dynamicMeanTest(r, s.c1, s.c2));
        }
        return r;
    }

    static boolean replaced(double[] before, double[] after) {
        return before[2] != after[2] || before[3] != after[3];
    }

    static int countReplaced(double[][] before, double[][] after) {
        int n = 0;
        for (int i = 0; i < before.length; i++) if (replaced(before[i], after[i])) n++;
        return n;
    }

    static String summary(double[][] before, double[][] after) {
        int n = countReplaced(before, after);
        return n + " of " + before.length + " vectors replaced (" + IJ.d2s(100.0 * n / before.length, 1) + "%)";
    }

    /** Vector plot in the colours of the PIV plugin; a displacement of maxDisp gets the longest arrow. */
    static ColorProcessor plot(double[][] piv, int width, int height, double maxDisp) {
        ColorProcessor ip = new ColorProcessor(width, height);
        int[] dim = plot_.getDimensions(piv);
        plot_.colorMax = maxDisp;
        plot_.loadLut("S_Pet");
        plot_.drawVectors(ip, dim, piv, plot_.get2DElement(piv, dim[0], dim[1], 4), 24 / maxDisp, plot_.colors);
        return ip;
    }

    private static Overlay marks(double[][] before, double[][] after) {
        Overlay o = new Overlay();
        double r = Math.max(4, Math.abs(before.length > 1 ? before[1][0] - before[0][0] + before[1][1] - before[0][1] : 16) * 0.4);
        for (int i = 0; i < before.length; i++) if (replaced(before[i], after[i])) {
            Roi c = new OvalRoi(before[i][0] - r, before[i][1] - r, 2 * r, 2 * r);
            c.setStrokeColor(Color.cyan);
            o.add(c);
        }
        return o;
    }

    /**
     * Shows the dialog and keeps the given plot window (may be null) up to date while the user changes the settings.
     * In a macro, reads the settings from the macro options.
     * @return the settings, or null if the user does not want to save a result
     */
    static Settings ask(final double[][] piv, final int nx, final int ny, final ImagePlus plot, final double maxDisp, String note) {
        String options = Macro.getOptions();
        final Settings s = options == null ? last : new Settings();
        final GenericDialog gd = new NonBlockingGenericDialog("PIV post-processing");
        gd.addMessage("Find wrong vectors and replace them by the median of their neighbours.\n"
                + (plot == null ? "" : "The plot shows the result while you change the settings.") + (note == null ? "" : "\n" + note));
        gd.addCheckbox("Normalized_median_test", s.nmt);
        gd.addNumericField("Noise level", s.noise, 2, 6, "pixels");
        gd.addNumericField("Threshold", s.threshold, 2, 6, "(lower = stricter)");
        gd.addCheckbox("Dynamic_mean_test", s.dmt);
        gd.addNumericField("C1", s.c1, 2, 6, "pixels");
        gd.addNumericField("C2", s.c2, 2, 6, "x standard deviation");
        gd.addMessage("A vector fails if it differs from the mean of its\nneighbours by more than C1 + C2 x standard deviation.");
        gd.addNumericField("Repeat tests", s.repeat, 0, 6, "times");
        gd.addCheckbox("Highlight replaced vectors", s.highlight);
        gd.addMessage("0 of " + piv.length + " vectors replaced (100.0%)");
        final Component status = gd.getMessage();
        gd.setOKLabel("Save result");
        gd.setCancelLabel("Don't save");
        final Settings now = new Settings();
        if (options == null) {
            listen(gd, new Runnable() {
                public void run() {
                    boolean ok = preview(gd, now);
                    gd.getButtons()[0].setEnabled(ok);
                    if (ok) show(piv, nx, ny, now, plot, maxDisp, status);
                }
            });
            if (plot != null && plot.getWindow() != null) {         // beside the plot, as far as the screen allows
                gd.pack();
                Rectangle w = plot.getWindow().getBounds();
                Dimension d = gd.getSize(), screen = IJ.getScreenSize();
                gd.setLocation(Math.max(0, Math.min(w.x + w.width + 10, screen.width - d.width)), Math.max(0, Math.min(w.y, screen.height - d.height)));
            }
        }
        gd.showDialog();
        if (plot != null) plot.setOverlay(null);
        if (gd.wasCanceled()) return null;
        read(gd, now);
        if (options != null) readOldMacro(options, now);
        else last = now;
        return now;
    }

    /** Does the running macro choose a test with the keys of this dialog? */
    static boolean inMacro() {
        String o = Macro.getOptions();
        return o != null && (" " + o + " ").matches("(?s).*\\s(normalized_median_test|dynamic_mean_test)\\s.*");
    }

    /**
     * Runs the action now and after every change. Not a DialogListener: with one, ImageJ clears the options recorded so
     * far, and the recorded macro would lose the settings of the PIV dialog that came before this one.
     */
    private static void listen(GenericDialog gd, final Runnable action) {
        TextListener text = new TextListener() { public void textValueChanged(TextEvent e) { action.run(); } };
        ItemListener item = new ItemListener() { public void itemStateChanged(ItemEvent e) { action.run(); } };
        for (Object f : gd.getNumericFields()) ((TextField) f).addTextListener(text);
        for (Object b : gd.getCheckboxes()) ((Checkbox) b).addItemListener(item);
        action.run();
    }

    /** Reads the fields without recording them. */
    private static boolean preview(GenericDialog gd, Settings s) {
        double[] v = new double[5];
        for (int i = 0; i < v.length; i++) v[i] = Tools.parseDouble(((TextField) gd.getNumericFields().get(i)).getText());
        boolean[] b = new boolean[3];
        for (int i = 0; i < b.length; i++) b[i] = ((Checkbox) gd.getCheckboxes().get(i)).getState();
        return set(s, b, v);
    }

    /** Reads the fields when the dialog is closed, or the macro options. */
    private static boolean read(GenericDialog gd, Settings s) {
        double[] v = new double[5];
        for (int i = 0; i < v.length; i++) v[i] = gd.getNextNumber();
        return set(s, new boolean[]{gd.getNextBoolean(), gd.getNextBoolean(), gd.getNextBoolean()}, v);
    }

    private static boolean set(Settings s, boolean[] b, double[] v) {
        s.nmt = b[0]; s.dmt = b[1]; s.highlight = b[2];
        s.noise = v[0]; s.threshold = v[1]; s.c1 = v[2]; s.c2 = v[3]; s.repeat = (int) v[4];
        for (int i = 0; i < 4; i++) if (!(v[i] >= 0)) return false;
        return v[4] >= 1 && v[4] <= 100;
    }

    /** Macros recorded with version 1 have what=[Normalized median test ...] instead of the check boxes. */
    static void readOldMacro(String options, Settings s) {
        String what = Macro.getValue(options, "what", "");
        if (what.startsWith("Normalized")) s.nmt = true;
        if (what.startsWith("Dynamic")) s.dmt = true;
    }

    private static void show(double[][] piv, int nx, int ny, Settings s, ImagePlus plot, double maxDisp, Component status) {
        double[][] r = apply(piv, nx, ny, s);
        if (status instanceof Label) ((Label) status).setText(summary(piv, r));
        if (status instanceof MultiLineLabel) ((MultiLineLabel) status).setText(summary(piv, r));      // depends on the ImageJ version
        if (plot == null) return;
        plot.setProcessor(plot(r, plot.getWidth(), plot.getHeight(), maxDisp));
        plot.setOverlay(s.highlight ? marks(piv, r) : null);
    }
}
