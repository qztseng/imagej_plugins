package PIV;

import ij.ImagePlus;
import ij.process.FloatProcessor;
import ij.process.ImageProcessor;
import io.github.qztseng.ijmatch.TemplateMatcher;

/** Kept so that scripts written for version 1 still work. */
public class cvMatchTemplate {
    public static FloatProcessor doMatch(ImagePlus src, ImagePlus tpl, int method, boolean showR) {
        return doMatch(src.getProcessor(), tpl.getProcessor(), method, showR);
    }

    public static FloatProcessor doMatch(ImageProcessor src, ImageProcessor tpl, int method, boolean showR) {
        return TemplateMatcher.match(src, tpl, method);
    }
}
