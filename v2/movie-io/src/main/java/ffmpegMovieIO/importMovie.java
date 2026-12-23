package ffmpegMovieIO;

import ij.IJ;
import ij.ImagePlus;
import ij.ImageStack;
import ij.gui.GenericDialog;
import ij.io.OpenDialog;
import ij.measure.Calibration;
import ij.plugin.PlugIn;
import ij.process.ByteProcessor;
import ij.process.ColorProcessor;
import java.awt.image.BufferedImage;
import org.bytedeco.javacv.*;
import org.bytedeco.javacv.FFmpegFrameGrabber;
import org.bytedeco.javacv.FrameGrabber;

/**This is a video output plugin for ImageJ. The video encoding function is using the opencv, and ffmpeg libraries through javacv and javacpp. 
 * Currently only MPEG4 (MPEG-4 part 2),FLV (Flash Video (FLV) / Sorenson Spark / Sorenson H.263), WMV(Windows Media Video 7), 
 * and H.264(libx264 H.264 / AVC / MPEG-4 AVC / MPEG-4 part 10) codecs as well as uncompressed rawvideo are implemented.
 *   
 * First version 2012/6/12
 * Second version 2012/6/17  add H.264 support
 * Third version 2012/7/17 add option to reduce memory usage
 * v4	2015/02/06 update to the latest javacv 0.10
 * v5   2019/03/18 update to work with javacv 1.4.4
 * v6   2026/12/23 use the FFmpeg that comes with Fiji; OpenCV is no longer needed
 * @author Qingzong TSENG, qztseng "at" gmail com. 
 */

public class importMovie
  implements PlugIn
{
  String dir;
  String file;
  String title;
  int width;
  int height;
  int pix_fmt;
  int nFrame;
  int startFrame;
  int endFrame;
  int counter;
  double frameRate;
  boolean virtual;
  boolean convertGray;

  public void run(String arg)
  {
    if (arg.equals("about")) { showAbout(); return; }
    if (!FFmpegCheck.available()) return;
    if (!showDialog()) return;

    FFmpegFrameGrabber fG = new FFmpegFrameGrabber(this.dir + this.file);
	BufferedImage bi;

    this.counter = 1;
    try
    {
      fG.start();
	  Frame cFrame = null;
	  
      this.width = fG.getImageWidth();
      this.height = fG.getImageHeight();
      this.pix_fmt = fG.getPixelFormat();
      this.nFrame = fG.getLengthInFrames();
      this.frameRate = fG.getFrameRate();

      if (!sDialog2()) {
        fG.release();
        return;
      }

      ImageStack is = new ImageStack(this.width, this.height);

      while (this.counter <= this.endFrame) {
        this.counter += 1;
        try {
          cFrame = fG.grabImage();          // not grab(): that also returns the sound, which counted as frames
          if (cFrame == null) {
            break;
          }
          if (this.counter > this.startFrame)
          {
            bi = new Java2DFrameConverter().convert(cFrame);

            if (bi.getType() == 10) {
              ByteProcessor bp = new ByteProcessor(bi);

              is.addSlice(bp);
            }
            else if (!this.convertGray) {
              ColorProcessor cp = new ColorProcessor(bi);

              is.addSlice(cp);
            } else {
              is.addSlice(toGray(bi));
            }
          }
        }
        catch (Exception e)
        {
          IJ.log("Movie import: frame " + (this.counter - 1) + " could not be read (" + e + ")");
        }
      }
      if (is.getSize() == 0) {
        fG.release();
        IJ.error("Import Movie", "No frame could be read in this range.");
        return;
      }
      ImagePlus imp = new ImagePlus(this.title, is);
      imp.show();
      if (this.frameRate != 0.0D) {
        Calibration cal = imp.getCalibration();
        cal.fps = this.frameRate;
        imp.setCalibration(cal);
      }
      fG.release();
    }
    catch (Exception e) {
      IJ.error("Error:" + e);
    }
  }

  /** 8-bit luminance with the same integer weights as OpenCV's BGR to gray conversion, used by version 1. */
  static ByteProcessor toGray(BufferedImage bi)
  {
    int w = bi.getWidth(), h = bi.getHeight();
    int[] rgb = bi.getRGB(0, 0, w, h, null, 0, w);
    byte[] g = new byte[w * h];
    for (int i = 0; i < g.length; i++) {
      int c = rgb[i];
      g[i] = (byte)((((c >> 16) & 255) * 4899 + ((c >> 8) & 255) * 9617 + (c & 255) * 1868 + 8192) >> 14);
    }
    return new ByteProcessor(w, h, g, null);
  }

  private boolean showDialog()
  {
    OpenDialog od = new OpenDialog("Import Movie...", "");
    if (od.getFileName() == null) {
      return false;
    }

    this.dir = od.getDirectory();
    this.file = od.getFileName();
    int dot = this.file.indexOf(".", 1);
    this.title = dot > 0 ? this.file.substring(0, dot) : this.file;

    return true;
  }

  private boolean sDialog2()
  {
    GenericDialog gd = new GenericDialog("Import Movie", IJ.getInstance());
    gd.addMessage("Total " + this.nFrame + " frames in the movie.\nSpecify the range of frames you want to import.");
    gd.addNumericField("Starting frame:", 1.0D, 0);
    gd.addNumericField("Endnig frame:", this.nFrame, 0);

    gd.addCheckbox("Convert RGB to 8bit grayscale?", false);
    gd.showDialog();
    if (gd.wasCanceled()) return false;

    this.startFrame = ((int)gd.getNextNumber());
    this.endFrame = ((int)gd.getNextNumber());

    this.convertGray = gd.getNextBoolean();

    return true;
  }

  private void showAbout()
  {
    IJ.showMessage("This is a video import plugin for ImageJ. The video decoding function is using the opencv ,\nand ffmpeg libraries through javacv and javacpp. Theoratically, all the format supported\nby ffmpeg could be imported. Nevertheless, since the setTimeFrame function in ffmpeg is not\nvery stable yet, the support for virtual stack becomes difficult. As as a result, large\nvideos exceeding the memory capacity will have problems. The solution would be import them\npiecewise or use the built-in avi reader by using the avi format. \nPlease send any comment to qztseng /at/ gmail dot com");
  }
}
