import ij.*;
import ij.gui.*;
import ij.measure.ResultsTable;
import ij.plugin.PlugIn;
import ij.process.*;
import java.io.*;
import java.util.Random;

/**
 * Runs one unmodified plugin command inside a real Fiji/ImageJ, twice, and writes a full report
 * (versions, which jar JavaCPP came from, stack traces, results) to a file, then exits.
 * The second run matters: a failed static initialiser reports a different error the second time.
 * Usage from a macro: run("Phase0 Probe", "test=align|adapt|focus out=[/path/report.txt]");
 */
public class Phase0_Probe implements PlugIn {
    private PrintWriter w;

    public void run(String arg) {
        String o = Macro.getOptions();
        String test = Macro.getValue(o, "test", "align");
        final String out = Macro.getValue(o, "out", "phase0.txt");
        try {
            w = new PrintWriter(new OutputStreamWriter(new FileOutputStream(out), "UTF-8"), true);
            w.println("test=" + test + " java=" + System.getProperty("java.version") + " os=" + System.getProperty("os.name")
                    + " arch=" + System.getProperty("os.arch") + " ij=" + IJ.getFullVersion());
            w.println("Loader from: " + where("org/bytedeco/javacpp/Loader.class"));
            w.println("opencv_core from: " + where("org/bytedeco/javacpp/opencv_core.class"));
            IJ.setExceptionHandler(new IJ.ExceptionHandler() {
                public void handle(Throwable t) { w.println("EXCEPTION"); t.printStackTrace(w); w.flush(); }
            });
            String cls = test.equals("align") ? "TemplateMatching.Align_slices" : test.equals("adapt") ? "adaptiveThr_" : "Find_focused_slices";
            try {
                w.println("plugin class: loaded " + IJ.getClassLoader().loadClass(cls));
            } catch (Throwable t) {
                w.println("plugin class: NOT LOADABLE " + t);
            }
            watchdog();
            for (int i = 1; i <= 2; i++) {
                w.println("-- run " + i);
                IJ.redirectErrorMessages(true);
                try {
                    one(test);
                } catch (Throwable t) {
                    w.println("THROWN");
                    t.printStackTrace(w);
                }
                for (java.awt.Frame f : java.awt.Frame.getFrames())   // ImageJ shows plugin errors in a text window
                    if (f instanceof ij.text.TextWindow && f.isShowing() && f.getTitle().contains("Exception")) {
                        w.println("EXCEPTION WINDOW\n" + ((ij.text.TextWindow) f).getTextPanel().getText());
                        ((ij.text.TextWindow) f).close();
                    }
            }
            String log = IJ.getLog();
            w.println("-- log\n" + (log == null ? "" : log));
            w.println("END");
        } catch (Throwable t) {
            t.printStackTrace();
        } finally {
            if (w != null) w.close();
            Runtime.getRuntime().halt(0);
        }
    }

    /** A modal error dialog would block forever: report the open windows and stop. */
    private void watchdog() {
        Thread t = new Thread() {
            public void run() {
                IJ.wait(25000);
                w.println("BLOCKED after 25 s; open windows:");
                for (java.awt.Window x : java.awt.Window.getWindows())
                    if (x.isShowing()) w.println("  " + x.getClass().getName() + " " + (x instanceof java.awt.Dialog ? "[" + ((java.awt.Dialog) x).getTitle() + "]" : ""));
                w.println("log: " + IJ.getLog());
                w.println("END");
                w.close();
                Runtime.getRuntime().halt(0);
            }
        };
        t.setDaemon(true);
        t.start();
    }

    private String where(String res) {
        java.net.URL u = IJ.getClassLoader().getResource(res);
        return u == null ? "absent" : u.toString().replaceAll("^.*/((jars|plugins)/.*)!.*$", "$1");
    }

    private void one(String test) {
        int n = 160;
        Random r = new Random(1);
        byte[] base = new byte[(n + 20) * (n + 20)];
        for (int i = 0; i < base.length; i++) base[i] = (byte) (60 + r.nextInt(120));
        ImageStack st = new ImageStack(n, n);
        for (int s = 0; s < 3; s++) {
            ByteProcessor bp = new ByteProcessor(n, n);
            for (int y = 0; y < n; y++) for (int x = 0; x < n; x++) bp.set(x, y, base[(y + 3 * s) * (n + 20) + x + 5 * s] & 255);
            st.addSlice("s" + s, bp);
        }
        if (test.equals("align")) {
            ImagePlus imp = new ImagePlus("t", st);
            imp.show();
            IJ.run(imp, "Align slices in stack...", "method=5 windowsizex=50 windowsizey=50 x0=50 y0=50 swindow=0 subpixel=false itpmethod=0 ref.slice=1 show=true");
            ResultsTable t = ResultsTable.getResultsTable();
            boolean ok = t != null && t.getCounter() == 2 && t.getValue("dX", 1) == 10 && t.getValue("dY", 1) == 6;
            w.println(ok ? "PASS" : "FAIL rows=" + (t == null ? -1 : t.getCounter()));
            if (t != null) t.reset();
            imp.changes = false; imp.close();
        } else if (test.equals("adapt")) {
            ImagePlus imp = new ImagePlus("t", st.getProcessor(1));
            imp.show();
            IJ.run(imp, "adaptiveThr ", "using=Mean from=15 then=0");
            int[] h = imp.getProcessor().getHistogram();
            boolean ok = h[0] + h[255] == n * n && h[255] > 0;
            w.println(ok ? "PASS white=" + h[255] : "FAIL image not binary");
            imp.changes = false; imp.close();
        } else {
            ImagePlus imp = new ImagePlus("t", st);
            imp.show();
            int before = WindowManager.getImageCount();
            IJ.run(imp, "Find focused slices", "select=80 variance=0.000 select_only");
            w.println(WindowManager.getImageCount() == before + 1 ? "PASS" : "FAIL no output image");
        }
    }
}
