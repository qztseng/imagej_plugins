package PIV;

import ij.IJ;
import ij.ImagePlus;
import ij.Macro;
import ij.gui.GenericDialog;
import ij.io.FileSaver;
import ij.plugin.PlugIn;
import java.io.BufferedReader;
import java.io.File;
import java.io.FileInputStream;
import java.io.IOException;
import java.io.InputStreamReader;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/** Applies the PIV post-processing to a saved PIV file, or with the same settings to all PIV files of a folder. */
public class PIV_PostProcess implements PlugIn {
    private static final String SUFFIX = "_post";
    private static String input = "", output = "", filter = "_disp.txt";
    private static boolean savePlots = false;

    public void run(String arg) {
        boolean macro = Macro.getOptions() != null;
        GenericDialog gd = new GenericDialog("Post-process saved PIV");
        gd.addMessage("Choose one PIV text file, or type or drop a folder to process all its PIV files\nwith the same settings.");
        gd.addFileField("Input file or folder", macro ? "" : input, 35);
        gd.addStringField("Files in folder that end with", macro ? "_disp.txt" : filter, 15);
        gd.addDirectoryField("Output folder", macro ? "" : output, 35);
        gd.addMessage("Leave the output folder empty to save next to the input. Results get \"" + SUFFIX + "\" added to\ntheir name; the input files are not changed.");
        gd.addCheckbox("Save_plots", !macro && savePlots);
        gd.showDialog();
        if (gd.wasCanceled()) return;
        String in = gd.getNextString().trim(), end = gd.getNextString().trim(), out = gd.getNextString().trim();
        boolean plots = gd.getNextBoolean();
        if (!macro) { input = in; filter = end; output = out; savePlots = plots; }

        File f = new File(in);
        if (in.isEmpty() || !f.exists()) { IJ.error("Post-process saved PIV", "File or folder not found:\n" + in); return; }
        List<File> files = new ArrayList<File>();
        if (f.isDirectory()) {
            File[] all = f.listFiles();
            if (all != null) {
                Arrays.sort(all);
                for (File x : all) if (x.isFile() && x.getName().endsWith(end) && !base(x).endsWith(SUFFIX)) files.add(x);
            }
        } else files.add(f);
        if (files.isEmpty()) { IJ.error("Post-process saved PIV", "No file name ends with \"" + end + "\" in\n" + in); return; }
        File dir = out.isEmpty() ? (f.isDirectory() ? f : f.getAbsoluteFile().getParentFile()) : new File(out);
        if (!dir.isDirectory() && !dir.mkdirs()) { IJ.error("Post-process saved PIV", "Cannot create the output folder:\n" + dir); return; }

        // the first readable file is the example for the preview
        PostProcess.Settings s = null;
        int done = 0;
        for (int i = 0; i < files.size(); i++) {
            File x = files.get(i);
            try {
                Data d = load(x);
                if (s == null) {
                    ImagePlus plot = null;
                    if (!macro) { plot = new ImagePlus(x.getName(), PostProcess.plot(d.piv, d.width, d.height, d.max)); plot.show(); }
                    s = PostProcess.ask(d.piv, d.nx, d.ny, plot, d.max, files.size() > 1 ? "Example: " + x.getName() + " (1 of " + files.size() + " files)" : null);
                    if (plot != null) { plot.changes = false; plot.close(); }
                    if (s == null) return;
                    IJ.log("PIV post-processing: " + s);
                }
                double[][] r = PostProcess.apply(d.piv, d.nx, d.ny, s);
                String text = iterative_PIV.generatePIVToPrint(d.trim(r)).toString();
                if (!iterative_PIV.write2File(dir.getPath() + File.separator, base(x) + SUFFIX + ".txt", text)) return;
                if (plots) new FileSaver(new ImagePlus(base(x), PostProcess.plot(r, d.width, d.height, d.max))).saveAsTiff(new File(dir, base(x) + SUFFIX + "_vPlot.tif").getPath());
                IJ.log(x.getName() + ": " + PostProcess.summary(d.piv, r));
                done++;
            } catch (IOException e) {
                IJ.log(x.getName() + ": skipped, " + e.getMessage());
            }
            IJ.showProgress(i + 1, files.size());
        }
        IJ.log(done + " of " + files.size() + " files saved in " + dir.getPath());
        if (done == 0) IJ.error("Post-process saved PIV", "No file could be processed. See the Log window.");
    }

    private static String base(File f) {
        String n = f.getName();
        int dot = n.lastIndexOf('.');
        return dot > 0 ? n.substring(0, dot) : n;
    }

    /** One PIV file, widened to the 16 columns the tests need. */
    static final class Data {
        double[][] piv;
        int columns, nx, ny, width, height;
        double max;

        /** Back to the columns of the file. */
        double[][] trim(double[][] r) {
            double[][] t = new double[r.length][];
            for (int i = 0; i < t.length; i++) t[i] = Arrays.copyOf(r[i], columns);
            return t;
        }
    }

    static Data load(File f) throws IOException {
        List<double[]> rows = new ArrayList<double[]>();
        Data d = new Data();
        BufferedReader r = new BufferedReader(new InputStreamReader(new FileInputStream(f), "UTF-8"));
        try {
            for (String l; (l = r.readLine()) != null; ) {
                l = l.trim();
                if (l.isEmpty()) continue;
                String[] c = l.split("[\\s,;]+");
                if (rows.isEmpty()) d.columns = c.length;
                if (c.length < 4 || c.length != d.columns) throw new IOException("not a PIV file (line " + (rows.size() + 1) + " has " + c.length + " columns)");
                double[] v = new double[Math.max(16, c.length)];
                for (int i = 0; i < c.length; i++) try {
                    v[i] = c[i].equals("\uFFFD") || c[i].equals("?") ? Double.NaN : Double.parseDouble(c[i]);
                } catch (NumberFormatException e) { throw new IOException("not a PIV file (line " + (rows.size() + 1) + ": \"" + c[i] + "\")"); }
                if (c.length == 4) v[4] = Math.sqrt(v[2] * v[2] + v[3] * v[3]);
                rows.add(v);
            }
        } finally { r.close(); }
        if (rows.size() < 4) throw new IOException("not a PIV file (fewer than 4 vectors)");
        d.piv = rows.toArray(new double[0][]);
        int[] dim = plot_.getDimensions(d.piv);
        boolean columnsFirst = d.piv[0][0] == d.piv[1][0];
        d.nx = columnsFirst ? dim[1] : dim[0];           // vectors per run of consecutive rows in the file
        d.ny = columnsFirst ? dim[0] : dim[1];
        if (d.nx * d.ny != d.piv.length) throw new IOException("the vectors do not form a complete grid");
        double[] end = d.piv[d.piv.length - 1];
        d.width = (int) Math.round(end[0] + d.piv[0][0]);        // the grid has the same margin on both sides
        d.height = (int) Math.round(end[1] + d.piv[0][1]);
        for (double[] v : d.piv) if (v[4] > d.max) d.max = v[4];
        if (d.max == 0) d.max = 1;
        return d;
    }
}
