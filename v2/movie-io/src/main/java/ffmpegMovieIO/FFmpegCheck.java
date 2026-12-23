package ffmpegMovieIO;

import ij.IJ;

/** Fiji comes with FFmpeg; plain ImageJ does not. */
final class FFmpegCheck {
    private FFmpegCheck() { }

    /** Shows what to do, and returns false, if the FFmpeg libraries are missing or do not load. */
    static boolean available() {
        Throwable t;
        try {
            Class.forName("org.bytedeco.ffmpeg.global.avcodec");
            return true;
        } catch (ClassNotFoundException e) { t = e;
        } catch (LinkageError e) { t = e; }
        IJ.log("FFmpeg could not be loaded: " + t);
        IJ.error("Movie import/export", "This plugin uses the FFmpeg library that comes with Fiji, but could not load it.\n \n"
                + "In Fiji: run Help > Update... to restore the original jars/ffmpeg and jars/javacpp files.\n"
                + "In plain ImageJ: please use Fiji for this plugin.");
        return false;
    }
}
