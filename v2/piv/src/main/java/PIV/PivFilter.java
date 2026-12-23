package PIV;

import java.util.Arrays;

/**
 * Outlier tests and replacement for PIV results, moved here from iterative_PIV. Data: one row per vector
 * {x, y, dx, dy, magnitude, ... , flag in column 15}, stored line by line with nx vectors in each of ny lines.
 */
final class PivFilter {
    private final int nx, ny;

    PivFilter(int nx, int ny) {
        this.nx = nx;
        this.ny = ny;
    }

    /** Modified from the JPiv package (http://www.jpiv.vennemann-online.de/)
     * Mark vectors as invalid using the normalized median test proposed by
     * Jerry Westerweel and Fulvio Scarano (Experiments in Fluids (2005) 39: 1096-1100).
     * The velocity data remains unchanged, but the value in the fifth column
     * (generally the peak height) is set to -1.
     * @param noiseLevel Noise Level of the velocity data in pixel units.
     * @param threshold Data above this threshold will be discarted (the default is 2).
     */
    double[][] normalizedMedianTest(double[][] pivData, double noiseLevel, double threshold) {

        double[] nb;
        double normResidu;
        int flag = 15;
        // loop over data points
        for (int i = 0; i < pivData.length; ++i) {
            // loop over velocity components x and y
            for (int c = 2; c < 4; c++) {
                nb = getNeighbours(pivData, i, c, flag);
                if (nb != null) {
                    normResidu = Math.abs(pivData[i][c] - getMedian(nb))
                            / (getMedian(getResidualsOfMedian(nb)) + noiseLevel);
                    if (normResidu > threshold) {
                        pivData[i][flag] = -1;
                    }
                } else {
                    pivData[i][flag] = -1;
                }
            }
        }

        return pivData;
    }

    /**
     * Implemented as described in "Raffel M. (2007). Particle image velocimetry: a practical guide. 2nd ed. Springer"
     */
    double[][] dynamicMeanTest(double[][] pivData, double c1, double c2) {

        double[] nb;
        double thr;
        double meanNb, stdNb;
        int flag = 15;
        // loop over data points
        for (int i = 0; i < pivData.length; ++i) {
            // loop over velocity components x and y
            for (int c = 2; c < 4; c++) {
                nb = getNeighbours(pivData, i, c, flag);
                if (nb != null) {
                    meanNb = getMean(nb);
                    stdNb = calcStd(nb, meanNb);
                    thr = c1 + c2 * stdNb;
                    if (Math.abs(pivData[i][c] - meanNb) > thr) {
                        pivData[i][flag] = -1;
                    }
                } else {
                    pivData[i][flag] = -1;
                }
            }
        }

        return pivData;
    }

    /** 
     * Modified from the JPiv package (http://www.jpiv.vennemann-online.de/)
     * Gets the neigbhouring values of a vector component.
     * The values are returned in ascending index order.
     * @param cnt The index of the center vector
     * @param col The vector component to return
     * @return An array of up to nine values from column <code>col</code>
     * or <code>null</null> if no neighbours could be found.
     */
    double[] getNeighbours(double[][] pivData, int cnt, int col, int _pos) {
        double[] nb = new double[9];
        int i = cnt / nx;
        int j = cnt - i * nx;
        int numOfNb = 0;
        int n = 0;
        // first row neighbours
        n = cnt - nx - 1;
        if (i - 1 >= 0
                && j - 1 >= 0
                && (pivData[n][_pos] != -1 )) {
            numOfNb++;
            nb[numOfNb - 1] = pivData[n][col];
        }
        n = cnt - nx;
        if (i - 1 >= 0
                && (pivData[n][_pos] != -1 )) {
            numOfNb++;
            nb[numOfNb - 1] = pivData[n][col];
        }
        n = cnt - nx + 1;
        if (i - 1 >= 0
                && j + 1 < nx
                && (pivData[n][_pos] != -1 )) {
            numOfNb++;
            nb[numOfNb - 1] = pivData[n][col];
        }
        // secont row neighbours
        n = cnt - 1;
        if (j - 1 >= 0
                && (pivData[n][_pos] != -1 )) {
            numOfNb++;
            nb[numOfNb - 1] = pivData[n][col];
        }
        
        n = cnt + 1;
        if (j + 1 < nx
                && (pivData[n][_pos] != -1 )) {
            numOfNb++;
            nb[numOfNb - 1] = pivData[n][col];
        }
        // third row neighbours
        n = cnt + nx - 1;
        if (i + 1 < ny
                && j - 1 >= 0
                && (pivData[n][_pos] != -1 )) {
            numOfNb++;
            nb[numOfNb - 1] = pivData[n][col];
        }
        n = cnt + nx;
        if (i + 1 < ny
                && (pivData[n][_pos] != -1 )) {
            numOfNb++;
            nb[numOfNb - 1] = pivData[n][col];
        }
        n = cnt + nx + 1;
        if (i + 1 < ny
                && j + 1 < nx
                && (pivData[n][_pos] != -1 )) {
            numOfNb++;
            nb[numOfNb - 1] = pivData[n][col];
        }
        if (numOfNb > 0) {
            double[] ret = new double[numOfNb];
            System.arraycopy(nb, 0, ret, 0, numOfNb);
            return (ret);
        } else {
            return (null);
        }
    }

    /*Get the values having at least one valid neighbor */
    double[] getNeighbours2(double[][] pivData, int cnt, int col, int _pos) {
        double[] nb = new double[9];
        int i = cnt / nx;
        int j = cnt - i * nx;
        int numOfNb = 0;
        int n = 0;
        // first row neighbours
        n = cnt - nx - 1;
        if (i - 1 >= 0
                && j - 1 >= 0
                && (pivData[n][_pos] != -2)) {
            numOfNb++;
            nb[numOfNb - 1] = pivData[n][col];
        }
        n = cnt - nx;
        if (i - 1 >= 0
                && (pivData[n][_pos] != -2)) {
            numOfNb++;
            nb[numOfNb - 1] = pivData[n][col];
        }
        n = cnt - nx + 1;
        if (i - 1 >= 0
                && j + 1 < nx
                && (pivData[n][_pos] != -2)) {
            numOfNb++;
            nb[numOfNb - 1] = pivData[n][col];
        }
        // secont row neighbours
        n = cnt - 1;
        if (j - 1 >= 0
                && (pivData[n][_pos] != -2)) {
            numOfNb++;
            nb[numOfNb - 1] = pivData[n][col];
        }

        n = cnt + 1;
        if (j + 1 < nx
                && (pivData[n][_pos] != -2)) {
            numOfNb++;
            nb[numOfNb - 1] = pivData[n][col];
        }
        // third row neighbours
        n = cnt + nx - 1;
        if (i + 1 < ny
                && j - 1 >= 0
                && (pivData[n][_pos] != -2)) {
            numOfNb++;
            nb[numOfNb - 1] = pivData[n][col];
        }
        n = cnt + nx;
        if (i + 1 < ny
                && (pivData[n][_pos] != -2)) {
            numOfNb++;
            nb[numOfNb - 1] = pivData[n][col];
        }
        n = cnt + nx + 1;
        if (i + 1 < ny
                && j + 1 < nx
                && (pivData[n][_pos] != -2)) {
            numOfNb++;
            nb[numOfNb - 1] = pivData[n][col];
        }
        if (numOfNb > 0) {
            double[] ret = new double[numOfNb];
            System.arraycopy(nb, 0, ret, 0, numOfNb);
            return (ret);
        } else {
            return (null);
        }
    }

    /** Copied from the JPiv package (http://www.jpiv.vennemann-online.de/)
     * Gets the median of an array of double values.
     * @param val The data
     * @return The median value. If the number of data elements is even the
     * artithmetic mean of the two median values is returned.
     */
    double getMedian(double[] val) {
        Arrays.sort(val);
        int mid = val.length / 2;
        // uneven
        if ((val.length % 2) > 0) {
            return (val[mid]);
        } // even
        else {
            return ((val[mid] + val[mid - 1]) / 2);
        }
    }

    double getMean(double[] val) {
        double sum = 0;
        for (int i = 0; i < val.length; i++) {
            sum += val[i];
        }
        return sum / val.length;
    }

    double calcStd(double[] val, double mean) {
        double sum = 0;
        for (int i = 0; i < val.length; i++) {
            sum += (val[i] - mean) * (val[i] - mean);
        }
        return Math.sqrt(sum / val.length);
    }

    /** Copied from the JPiv package (http://www.jpiv.vennemann-online.de/)
     * Gets the residuals r of the median x_m of an array of
     * double values x_i ( r_i = |x_i - x_m| ).
     * @param val The data x_i.
     * @return The residuals r_i of the median value.
     */
    double[] getResidualsOfMedian(double[] val) {
        double median = getMedian(val);
        for (int i = 0; i < val.length; i++) {
            val[i] = Math.abs(val[i] - median);
        }
        return val;
    }

    /** Modified from the JPiv package (http://www.jpiv.vennemann-online.de/)
     *
     * Replaces invalid vectors by the median of their surrounding vectors.
     * A vector is considered to be invalid if its fifth column (peak height)
     * is negative or null.
     * @param all If all is set <code>true</code> every data-point is replaced by
     * the median of a 3x3 array inclusive center point (median filtering).
     * @param includeInvalid set <code>false</code> to exclude invalid vectors
     * in the median calculation.
     */
    double[][] replaceByMedian(double[][] pivData) {

        //int _p = 6;
        int _flag = 15;
        double[][] newPIV = new double[pivData.length][pivData[0].length];
        // deep-copy of pivData
        for (int i = 0; i < newPIV.length; i++) {
            System.arraycopy(pivData[i], 0, newPIV[i], 0, pivData[i].length);
        }
        // median filtering
        double[] nb;
        for (int i = 0; i < newPIV.length; ++i) {
            if (newPIV[i][_flag] == -1 ) {
                for (int c= 2; c <= 3; c++) {
                    nb = getNeighbours(pivData, i, c, _flag);
                    if (nb != null) {
                        newPIV[i][c] = getMedian(nb);
                        newPIV[i][_flag] = 999;
                    } else {
                        newPIV[i][c] = 0.0d;
                        newPIV[i][_flag] = -2;
                    }
                }
                if(newPIV[i][_flag] != -2){
                    newPIV[i][4] = Math.sqrt(newPIV[i][2]*newPIV[i][2]+newPIV[i][3]*newPIV[i][3]);
                }
            }
        }

        return newPIV;
    }

    double[][] replaceByMedian2(double[][] pivData) {

        int _flag = 15;
        double[][] newPIV = new double[pivData.length][pivData[0].length];
        // deep-copy of pivData
        for (int i = 0; i < newPIV.length; i++) {
            System.arraycopy(pivData[i], 0, newPIV[i], 0, pivData[i].length);
        }
        // median filtering
        double[] nb;
        for (int i = 0; i < newPIV.length; ++i) {
            if (newPIV[i][_flag] == -2) {
                for (int c= 2; c <= 3; c++) {
                    nb = getNeighbours2(pivData, i, c, _flag);
                    if (nb != null) {
                        newPIV[i][c] = getMedian(nb);
                        newPIV[i][_flag] = 9999;
                    } else {
                        newPIV[i][c] = 0.0d;
                        newPIV[i][_flag] = -22;
                    }
                }
                if(newPIV[i][_flag] != -22){
                    newPIV[i][4] = Math.sqrt(newPIV[i][2]*newPIV[i][2]+newPIV[i][3]*newPIV[i][3]);
                }
            }
        }

        return newPIV;
    }
}
