package TemplateMatching;

import ij.*;
import ij.process.*;
import ij.gui.*;
import java.awt.Color;
import ij.plugin.*;
import ij.plugin.filter.MaximumFinder;
import ij.measure.ResultsTable;
import io.github.qztseng.ijmatch.TemplateMatcher;


/*
 * This plugin implements the template matching methods of the OpenCV library in pure Java (see TemplateMatcher).
 * The detailed algorithm of each matching method can be found at opencv's documentation page:
 * http://opencv.willowgarage.com/documentation/object_detection.html?highlight=matchtemplate#cvMatchTemplate
 * It supports 8 bit and 16 bit grayscale only. 
 * 
 * 2013/05/14 Add support for 32bit grayscale
 * 2015/02/06 Update to latest javacv v0.10
 * 2019/03/17 Update to work with javacv 1.4.4
 * 2026/12/23 Version 2: pure Java, OpenCV and JavaCV are no longer needed
 * 
 * By TSENG Qingzong (qztseng /at/ gmail dot com) 
 */
public class cvMatch_Template implements PlugIn {

    private static String title1 = "";
    private static String title2 = "";
    private static String[] methods = {"Square difference", "Normalized square difference", "Cross correlation", "Normalized cross correlation", "Correlation coefficient", "Normalized correlation coefficient"};
    private static String[] titles;
    private static int method = -1;
    private static boolean showR = true;
    private static boolean multiM = false;
    private static boolean showRT = true;
    private static boolean log = false;
    private static double mmt = 0.1;
    private static double mmth = 0.0;
    int[] dxdy = new int[2];
    private static ImagePlus img1, img2;
    private int[] wList;

    @Override
    public void run(String arg) {

        if (arg.equals("about")) {
            showAbout();
            return;
        }
        /*
         ** check how many existing images
         */
        wList = WindowManager.getIDList();
        if (wList == null) {
            IJ.noImage();
            return;
        }
        int wCount = WindowManager.getImageCount();
        if (wCount < 2) {
            IJ.error("we need two images to do template matching");
            return;
        }
        /*
         ** show Dialog and get user input parameters
         */
        if (!getParams()) {
            return;
        }
        /*
         ** check parameter compatibility
         */
        if ((method == 0 || method == 1) && multiM) {
            IJ.error("Multiple match is not compatible with the square difference method");
            return;
        }
        if (img1.getBitDepth() != img2.getBitDepth()) {
            IJ.error("Images need to have the same type (bit depth)");
            return;
        }
        if (img1.getBitDepth() == 24) {
            IJ.error("Template Matching", "Colour images are not supported.\nConvert the image and the template to 8-bit, 16-bit or 32-bit first.");
            return;
        }
        if (img2.getWidth() > img1.getWidth() || img2.getHeight() > img1.getHeight()) {
            IJ.error("Template Matching", "The template must not be larger than the image.");
            return;
        }
        /*
         ** start matching
         */
	long startTime = System.currentTimeMillis();
        FloatProcessor rFp = doMatch(img1, img2, method, showR);
        long elapsedTime = System.currentTimeMillis() - startTime;

        if (multiM) {

            MaximumFinder fd = new MaximumFinder();
            ByteProcessor fdB = fd.findMaxima(rFp, mmt, mmth, 4, false, false);
            ResultsTable rt = ResultsTable.getResultsTable();

            int tmpW = img2.getWidth();
            int tmpH = img2.getHeight();
            int npoints = rt.getCounter();
            int[] xpoints = new int[npoints];
            int[] ypoints = new int[npoints];
            Overlay ol = new Overlay();

            for (int i = 0; i < npoints; i++) {
                xpoints[i] = (int) rt.getValue("X", i);
                ypoints[i] = (int) rt.getValue("Y", i);

                Roi r = new Roi(xpoints[i], ypoints[i], tmpW, tmpH);
                r.setStrokeColor(Color.green);
                ol.add(r);
            }
            img1.setOverlay(ol);

            if (log) {
                IJ.log(npoints > 0 ? "Best match found at= " + xpoints[0] + "," + ypoints[0] : "No match above the threshold");
            }
        } else {
            if (method == 0 || method == 1) {
                dxdy = findMin(rFp, 0);
            } else {
                dxdy = findMax(rFp, 0);
            }
            if (showRT) {
                ResultsTable rt = new ResultsTable();
                rt.getResultsTable();
                rt.reset();
                rt.incrementCounter();
                rt.addValue("X", dxdy[0]);
                rt.addValue("Y", dxdy[1]);
                rt.updateResults();
                rt.show("Results");
            }
            if (log) {
                IJ.log("match found at= " + dxdy[0] + "," + dxdy[1]);
            }
            img1.setRoi(dxdy[0], dxdy[1], img2.getWidth(), img2.getHeight());
        }

        if (showR) {
            new ImagePlus("Match result", rFp).show();
        }

        IJ.showStatus("Matching done in " + elapsedTime + "msec");
        //IJ.log("Matching done in "+elapsedTime+"msec");

        return;
    }

    private boolean getParams() {

        titles = new String[wList.length];
        for (int i = 0; i < wList.length; i++) {
            ImagePlus imp = WindowManager.getImage(wList[i]);
            if (imp != null) {
                titles[i] = imp.getTitle();
            } else {
                titles[i] = "";
            }
        }

        GenericDialog gd = new GenericDialog("MatchTemplate", IJ.getInstance());
        String defaultItem;

        if (title1.equals("")) {
            defaultItem = titles[0];
        } else {
            defaultItem = title1;
        }

        gd.addChoice("Image:", titles, defaultItem);

        if (method == -1) {
            defaultItem = methods[3];
        } else {
            defaultItem = methods[method];
        }

        gd.addChoice("Method:", methods, defaultItem);    //default method is set to normalized cross correlation

        if (title2.equals("")) {
            defaultItem = titles[1];
        } else {
            defaultItem = title2;
        }

        gd.addChoice("Template:", titles, defaultItem);
        gd.addCheckbox("Output in resultTable ?", showRT);
        gd.addCheckbox("log result?", log);
        gd.addCheckbox("Show correlation map image?", showR);
        gd.addCheckbox("Multiple match?", multiM);
        gd.addNumericField("tolerence for Multi match ", mmt, 2);   //as in imageJ built-in find maxima
        gd.addNumericField("threshold for Multi match ", mmth, 2);   //minimum value for a maxima
        gd.showDialog();
        if (gd.wasCanceled()) {
            return false;
        }
        int index1 = gd.getNextChoiceIndex();
        title1 = titles[index1];
        method = gd.getNextChoiceIndex();
        int index2 = gd.getNextChoiceIndex();
        title2 = titles[index2];
        img1 = WindowManager.getImage(wList[index1]);
        img2 = WindowManager.getImage(wList[index2]);
        showRT = gd.getNextBoolean();
        log = gd.getNextBoolean();
        showR = gd.getNextBoolean();
        multiM = gd.getNextBoolean();
        mmt = gd.getNextNumber();
        mmth = gd.getNextNumber();

        return true;
    }

    public static FloatProcessor doMatch(ImagePlus src, ImagePlus tpl, int method, boolean showR) {
        
        return doMatch(src.getProcessor(), tpl.getProcessor(), method, showR);

    }

    public static FloatProcessor doMatch(ImageProcessor src, ImageProcessor tpl, int method, boolean showR) {

        return TemplateMatcher.match(src, tpl, method);
    }

    public static int[] findMax(ImageProcessor ip, int sW) {
        int[] coord = new int[2];
        float max = Float.NEGATIVE_INFINITY;
        int sWh, sWw;

        if (sW == 0) {
            sWh = ip.getHeight();
            sWw = ip.getWidth();
        } else {
            sWh = sW;
            sWw = sW;
        }

        for (int j = (ip.getHeight() - sWh) / 2; j < (ip.getHeight() + sWh) / 2; j++) {
            for (int i = (ip.getWidth() - sWw) / 2; i < (ip.getWidth() + sWw) / 2; i++) {
                if (ip.getf(i, j) > max) {
                    max = ip.getf(i, j);
                    coord[0] = i;
                    coord[1] = j;
                }
            }
        }
        return (coord);
    }

    public static int[] findMin(ImageProcessor ip, int sW) {
        int[] coord = new int[2];
        float min = Float.POSITIVE_INFINITY;
        int sWh, sWw;

        if (sW == 0) {
            sWh = ip.getHeight();
            sWw = ip.getWidth();
        } else {
            sWh = sW;
            sWw = sW;
        }

        for (int j = (ip.getHeight() - sWh) / 2; j < (ip.getHeight() + sWh) / 2; j++) {
            for (int i = (ip.getWidth() - sWw) / 2; i < (ip.getWidth() + sWw) / 2; i++) {
                if (ip.getf(i, j) < min) {
                    min = ip.getf(i, j);
                    coord[0] = i;
                    coord[1] = j;
                }
            }
        }
        return (coord);
    }
    
    /*
     *  The 2D array from ImageJ is [x][y], while the cvMat is in [y][x]
     */
    private static double[] float2DtoDouble1DArray(float[][] arr2d, int column, int row) {

        double[] arr1d = new double[column * row];
        for (int y = 0; y < row; y++) {
            for (int x = 0; x < column; x++) {
                arr1d[y * column + x] = (double) arr2d[x][y];
            }
        }

        return arr1d;
    }

    public void showAbout() {
        IJ.showMessage("cvMatch Template", "This plugin implements the tempalte matching function from\n"
                + "the OpenCV library. It will try to find an object (template)\n"
                + "within a given image (image).Six different matching algorithms\n"
                + "(methods)could be used. The matching result could be printed\n"
                + "in the log window or the result table. \n"
                + "You can also decide to display the correlation map. The coordinates\n"
                + "of the maximum (or minimum for the square difference methods)\n"
                + "correspond to the best match.\n"
                + "By checking the multimatch option, not only the best match will\n"
                + "be shown, but also all the similar pattern above the defined\n"
                + "threshold will be shown (Find maximum function on the correlation map)\n"
                + "More details on \nhttps://sites.google.com/site/qingzongtseng/template-matching-ij-plugin");
    }
}
