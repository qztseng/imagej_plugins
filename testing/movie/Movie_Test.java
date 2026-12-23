import ij.*;
import ij.gui.*;
import ij.plugin.PlugIn;
import ij.process.*;
import java.awt.*;
import java.io.*;

/** Writes a small movie with every codec and container of "Save as Movie", imports it again and compares. Works with versions 1 and 2. */
public class Movie_Test implements PlugIn {
    static PrintWriter log;
    static final int W = 160, H = 96, N = 40;

    public static void main(String[] a) { new ImageJ(ImageJ.NO_SHOW); go(a[0]); }
    public void run(String arg) { go(Macro.getValue(Macro.getOptions(), "out", "")); }

    static void go(String out) {
        int rc = 1;
        Thread dog = new Thread() { public void run() { IJ.wait(100000); say("TIMEOUT; windows:"); for (Window w : Window.getWindows()) if (w.isShowing()) say("  " + (w instanceof Dialog ? ((Dialog) w).getTitle() : w.toString())); log.flush(); Runtime.getRuntime().halt(5); } };
        dog.setDaemon(true);
        try {
            final File d = new File(out); d.mkdirs();
            log = new PrintWriter(new OutputStreamWriter(new FileOutputStream(new File(d, "movie.txt")), "UTF-8"), true);
            dog.start();
            say("java=" + System.getProperty("java.version") + " os=" + System.getProperty("os.name") + "/" + System.getProperty("os.arch") + " ij=" + IJ.getFullVersion());
            IJ.setExceptionHandler(new IJ.ExceptionHandler() { public void handle(Throwable t) { StringWriter s = new StringWriter(); t.printStackTrace(new PrintWriter(s)); say("EXCEPTION " + s); } });
            String imp = Menus.getCommands().containsKey("Movie(ffmpeg)...") ? "Movie(ffmpeg)..." : "Import Movie(ffmpeg)";
            int ok = 0, all = 0;
            ImagePlus rgb = scene(true);
            for (String codec : new String[]{"MPEG4", "RAW", "FLV", "WMV7", "H.264"}) for (String c : new String[]{".avi", ".mov", ".mp4"}) {
                String ct = codec.equals("FLV") ? "flv" : codec.equals("RAW") ? "avi" : codec.equals("H.264") ? "mov" : codec.equals("WMV7") && !c.equals(".avi") ? "wmv" : c.substring(1);
                all++; if (trip(d, codec + "_" + c.substring(1), ct, rgb, rgb, "container=" + c + " using=" + codec + " video=excellent", imp, "", 1, N)) ok++;
            }
            // other kinds of input; the expected picture is what ImageJ displays
            ImagePlus shown = scene(true); shown.show();   // this mode steps through the slices of the image window
            all++; if (trip(d, "low_memory", "avi", shown, rgb, "container=.avi using=MPEG4 video=excellent use", imp, "", 1, N)) ok++;
            shown.changes = false; shown.close();
            ImagePlus dim = scene(false); dim.setDisplayRange(0, 200); dim.setOverlay(new Overlay(green())); dim.show();
            ImagePlus dimRgb = scene(false); dimRgb.setDisplayRange(0, 200); new StackConverter(dimRgb).convertToRGB();
            for (int i = 1; i <= N; i++) { ImageProcessor ip = dimRgb.getStack().getProcessor(i); ip.setColor(Color.green); ip.fill(green()); }
            all++; if (trip(d, "low_memory_overlay_range", "avi", dim, dimRgb, "container=.avi using=MPEG4 video=excellent use", imp, "", 1, N)) ok++;
            dim.changes = false; dim.close();
            all++; if (trip(d, "custom_bitrate", "mp4", rgb, rgb, "container=.mp4 using=MPEG4 video=custom custom=4000", imp, "", 1, N)) ok++;
            all++; if (trip(d, "range_11_to_30", "avi", rgb, rgb, "container=.avi using=MPEG4 video=excellent", imp, "starting=11 endnig=30", 11, 30)) ok++;
            ImagePlus gray = scene(false); gray.setDisplayRange(0, 200);
            ImagePlus grayRgb = gray.duplicate(); new StackConverter(grayRgb).convertToRGB();
            all++; if (trip(d, "8bit_input_gray_import", "avi", gray, grayRgb, "container=.avi using=MPEG4 video=excellent", imp, "convert", 1, N)) ok++;
            ImagePlus s16 = scene(false); new StackConverter(s16).convertToGray16();
            ImagePlus s16Rgb = s16.duplicate(); new StackConverter(s16Rgb).convertToRGB();
            all++; if (trip(d, "16bit_input", "avi", s16, s16Rgb, "container=.avi using=MPEG4 video=excellent", imp, "", 1, N)) ok++;
            ImagePlus ov = scene(true); Roi box = new Roi(20, 10, 40, 30); box.setFillColor(Color.green); ov.setOverlay(new Overlay(box));
            ImagePlus flat = scene(true); for (int i = 1; i <= N; i++) { ImageProcessor ip = flat.getStack().getProcessor(i); ip.setColor(Color.green); ip.fill(box); }
            all++; if (trip(d, "overlay", "avi", ov, flat, "container=.avi using=MPEG4 video=excellent", imp, "", 1, N)) ok++;
            // 40 pictures and a sound track; the file name has no extension
            File sound = new File(d, "movie_with_sound");
            if (sound.exists()) {
                all++;
                IJ.run(imp, "import=[" + sound.getPath().replace('\\', '/') + "] starting=11 endnig=30");
                ImagePlus m = WindowManager.getImage("movie_with_sound");
                int got = m == null ? 0 : m.getStackSize();
                say("movie_with_sound: " + got + " frames, 20 expected"); if (got == 20) ok++;
                if (m != null) { m.changes = false; m.close(); }
            }
            say("MOVIE " + ok + " of " + all + " correct");
            rc = ok == all ? 0 : 2;
        } catch (Throwable t) { StringWriter s = new StringWriter(); t.printStackTrace(new PrintWriter(s)); say("FAILED " + s); }
        log.flush();
        Runtime.getRuntime().halt(rc);
    }

    static Roi green() { Roi r = new Roi(20, 10, 40, 30); r.setFillColor(Color.green); return r; }
    static void say(String s) { System.out.println(s); if (log != null) log.println(s); }

    static ImagePlus scene(boolean colour) {
        ImageStack s = new ImageStack(W, H);
        for (int n = 0; n < N; n++) {
            ImageProcessor ip = colour ? new ColorProcessor(W, H) : new ByteProcessor(W, H);
            for (int y = 0; y < H; y++) for (int x = 0; x < W; x++) { int v = 60 + x / 2; ip.set(x, y, colour ? v << 16 | (40 + y) << 8 | 90 : v); }
            ip.setColor(colour ? Color.yellow : Color.white); ip.fillOval(5 + 3 * n, 30, 30, 30);
            s.addSlice(ip);
        }
        return new ImagePlus("scene", s);
    }

    static boolean trip(File d, String name, String ext, ImagePlus src, ImagePlus want, String opt, String importCommand, String iopt, int first, int last) {
        File f = new File(d, name + "." + ext);
        String e = "";
        try {
            IJ.run(src, "Save as Movie", "frame=10 " + opt + " save=[" + f.getPath().replace('\\', '/') + "]");
            if (!f.exists() || f.length() == 0) { say(String.format("%-24s FAIL no file written %s", name, logged())); return false; }
            if (iopt.indexOf("starting") < 0) iopt = "starting=1 endnig=" + N + " " + iopt;
            WindowManager.setTempCurrentImage(null);
            int before = WindowManager.getImageCount();
            IJ.run(importCommand, "import=[" + f.getPath().replace('\\', '/') + "] " + iopt);
            ImagePlus got = WindowManager.getCurrentImage();
            if (got == null || WindowManager.getImageCount() == before) { say(String.format("%-24s FAIL nothing imported, %d bytes %s", name, f.length(), logged())); return false; }
            int n = got.getStackSize(), expect = last - first + 1, best = 0; double sum = 0, worst = 0, fps = got.getCalibration().fps;
            for (int i = 1; i <= Math.min(n, expect); i++) { double m = diff(got.getStack().getProcessor(i), want.getStack().getProcessor(first + i - 1)); sum += m; worst = Math.max(worst, m); }
            got.changes = false; got.close();
            boolean ok = n == expect && worst < 12 && Math.abs(fps - 10) < 0.01;
            say(String.format("%-24s %s frames %d/%d fps %.3f mean colour error %.2f worst frame %.2f, %d bytes %s", name, ok ? "ok  " : "FAIL", n, expect, fps, sum / Math.max(1, Math.min(n, expect)), worst, f.length(), ok ? "" : logged()));
            return ok;
        } catch (Throwable t) { say(String.format("%-24s FAIL %s", name, t)); return false; }
    }

    static String logged() { String l = IJ.getLog(); return l == null ? "" : "| log: " + l.replace('\n', ' '); }

    static double diff(ImageProcessor a, ImageProcessor b) {
        ImageProcessor p = a.convertToRGB(), q = b.convertToRGB();
        if (a instanceof ByteProcessor) q = b.convertToByte(false).convertToRGB();
        double s = 0;
        for (int i = 0; i < p.getPixelCount(); i++) { int u = p.get(i), v = q.get(i); for (int k = 0; k < 24; k += 8) s += Math.abs((u >> k & 255) - (v >> k & 255)); }
        return s / 3 / p.getPixelCount();
    }
}
