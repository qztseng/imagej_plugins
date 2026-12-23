
import ij.*;
import ij.process.*;
import ij.gui.*;
import java.awt.*;
import ij.plugin.filter.*;
import ij.measure.*;

/** Select focused slices from a Z stack. Based on the autofocus algorithm "Normalized Variance" (Groen et al., 1985; Yeo et
 * al., 1993). However, the images are first treated by a sobel edge filter. This provided a better result for fluorescent bead images.
 * Code modified from the "Select Frames With Best Edges" plugin from Jennifer West (http://www.umanitoba.ca/faculties/science/astronomy/jwest/plugins.html)
 * First version 2009-9-27
 * Second version 2010-11-27
 * Third version 2011-2-15
 * Forth version 2011-3-2
 * Fifth version 2020-2-17 output to result table
 * By TSENG Qingzong; qztseng at gmail.com
 */
 
public class Find_focused_slices implements PlugInFilter, Measurements {

    ImagePlus imp;
    boolean abort = false;
    double percent, vThr;
    boolean consecutive, verbose, edge, log, tableOnly;
    ResultsTable rt;

    public int setup(String arg, ImagePlus imp) {
        this.imp = imp;
        return DOES_ALL;
    }

    public void run(ImageProcessor ip) {
        
        if(imp.isHyperStack()){
        	IJ.error("HyperStack is not supported.\nPlease split channels or time frames\nthen do the find focus seperately");
            return;
        }
        
        ImageStack stack = imp.getStack();
        int width = imp.getWidth();
        int height = imp.getHeight();
        String name = imp.getTitle();
        ImageStack stack2 = new ImageStack(width, height, imp.getProcessor().getColorModel());
        int fS = 0;

        int size = stack.getSize();
        if (size == 1){
        	IJ.error("Stack required.");
            return;
        }

        double vMax = 0;
        double[] varA = new double[size];

        if (!getParam()) {
            return;
        }

        if (verbose) {
            IJ.log("\n" + "Processing: " + name);
        }
        
        if (log) {
            rt = new ResultsTable();
        }
        
        for (int slice = 1; slice <= size; slice++) {
            imp.setSlice(slice);
            IJ.showStatus(" " + slice + "/" + size);
            ip = imp.getProcessor();
            varA[slice - 1] = calVar(ip);
            if (verbose) {
                IJ.log("Slice: " + slice + "\t\t Variance: " + varA[slice - 1]);
            }
            if (varA[slice - 1] > vMax) {
                vMax = varA[slice - 1];
                fS = slice;
            }

        }
        if (fS == 0) {
            IJ.error("Find focused slices", "No slice has any contrast, so there is no best slice.");
            return;
        }
        if (vMax < vThr) {
            IJ.error("All slices are below the variance threshold value");
            return;
        }
        if (verbose) {
            IJ.log("Slices selected: ");
        }
		
		int nn = 0; 
		//go through the slices before the best focus slice
        boolean con = true;
        for (int slice = fS-1; slice >0; slice--) {
            if (varA[slice - 1] / vMax >= percent / 100 && varA[slice - 1] > vThr && con == true) {
                imp.setSlice(slice);
                ip = imp.getProcessor();
                ip.resetRoi();
                ip = ip.crop();
                String label = stack.getSliceLabel(slice);
                if (label == null) {
                    label = "Z";
                }
                stack2.addSlice(label + "_" + slice, ip,0);
                nn++;            // the slices after the best one follow behind these
                if (verbose) {
                    IJ.log("" + slice);
                }
                if (log) {
					rt.incrementCounter();
					rt.addValue("Slice", slice);
					rt.addValue("Variance", varA[slice - 1]);
					//rt.updateResults();
				}
            }else{
            	if(consecutive)	con = false;	
            }
        }
		//go through the slices after the best focus slice 
		con = true;             
        for (int slice = fS; slice <= size; slice++) {
            if (varA[slice - 1] / vMax >= percent / 100 && varA[slice - 1] > vThr && con == true) {
                imp.setSlice(slice);
                ip = imp.getProcessor();
                ip.resetRoi();
                ip = ip.crop();
                String label = stack.getSliceLabel(slice);
                if (label == null) {
                    label = "Z";
                }
                stack2.addSlice(label + "_" + slice, ip,nn);
                nn++;
                if (verbose) {
                    IJ.log("" + slice);
                }
                if (log) {
					rt.incrementCounter();
					rt.addValue("Slice", slice);
					rt.addValue("Variance", varA[slice - 1]);
					//rt.updateResults();
				}
            }else{
            	if(consecutive)	con = false;	
            }
        }

		if(log){
			rt.sort("Slice");
			rt.show("Find_Focus");
		}
		
        if (tableOnly) {
            return;
        }
        ImagePlus focusstack = imp.createImagePlus();
        focusstack.setStack("Focused slices of " + name + "_" + percent + "%", stack2);
        focusstack.setCalibration(imp.getCalibration());
        if (focusstack.getStackSize() == 1) {
            focusstack.setProperty("Label", "Z_" + fS);
        }
        focusstack.show();

    }

    /** Normalised variance of the pixels in the ROI, or of the whole slice without one. Colour images: of the brightness. */
    double calVar(ImageProcessor ip) {

        Rectangle r = ip.getRoi();
        ImageProcessor mask = ip.getMask();
        ImageProcessor edged = ip.duplicate();
        if (edge) edged.findEdges();
        edged.setRoi(r);
        edged.setMask(mask);
        double mean = ImageStatistics.getStatistics(edged, MEAN, null).mean;
        boolean rgb = edged instanceof ColorProcessor;
        double a = 0;
        int n = 0;
        for (int y = r.y; y < (r.y + r.height); y++) {
            for (int x = r.x; x < (r.x + r.width); x++) {
                if (mask != null && mask.get(x - r.x, y - r.y) == 0) continue;
                a += Math.pow((rgb ? edged.getPixelValue(x, y) : edged.getf(x, y)) - mean, 2);
                n++;
            }
        }
        return (1 / (n * mean)) * a;

    }

    private boolean getParam() {
        GenericDialog gd = new GenericDialog("Find focused slices", IJ.getInstance());

        gd.addNumericField("Select images with at least", 80, 1, 4, "% of maximum variance.");
        gd.addNumericField("Variance threshold: ", 0, 3);
        gd.addCheckbox("Edge filter?", false);
        gd.addCheckbox("Select_only consecutive slices?", true);
        gd.addCheckbox("verbose mode?", true);
        gd.addCheckbox("Log using result windows", true);
        gd.addCheckbox("Table_only (no image of the focused slices)", false);
        gd.showDialog();
        if (gd.wasCanceled()) {
            return false;
        }

        percent = gd.getNextNumber();
        vThr = gd.getNextNumber();
        edge = gd.getNextBoolean();
        consecutive = gd.getNextBoolean();
        verbose = gd.getNextBoolean();
        log = gd.getNextBoolean();
        tableOnly = gd.getNextBoolean();
        if (tableOnly) log = true;

        return true;

    }
}
