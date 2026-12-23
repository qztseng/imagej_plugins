package PIV;

/** Bilinear interpolation on a regular grid of points {x, y, value0, value1, ...}, extrapolating outside the grid. */
final class GridInterpolator {
    private GridInterpolator() { }

    /** Returns the first {@code count} values at (x, y). The grid needs at least 2 x 2 points. */
    static double[] interpolate(double[][][] data, double x, double y, int count) {
        double x0 = data[0][0][0], y0 = data[0][0][1];
        double[] end = data[data.length - 1][data[0].length - 1];
        double dx = (end[0] - x0) / (data.length - 1), dy = (end[1] - y0) / (data[0].length - 1);
        int i = Math.min(data.length - 2, Math.max(0, (int) ((x - x0) / dx)));
        int j = Math.min(data[0].length - 2, Math.max(0, (int) ((y - y0) / dy)));
        double t = (x - data[i][j][0]) / dx, u = (y - data[i][j][1]) / dy;
        double[] r = new double[count];
        for (int k = 0; k < count; k++) {
            int c = k + 2;
            r[k] = (1 - t) * (1 - u) * data[i][j][c] + t * (1 - u) * data[i + 1][j][c]
                    + t * u * data[i + 1][j + 1][c] + (1 - t) * u * data[i][j + 1][c];
        }
        return r;
    }
}
