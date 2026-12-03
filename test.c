#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define M_SUBGRID 3

double f(double x) {
    return 1.0/x;
}

int locate(int n, double *xi, double x) {

    int idx;
    double a, b, dx;

    /* assign edge values of interpolation interval */
    a = xi[0];
    b = xi[n-1];

    /* Check that x \in [a,b] */
    if (x < a || x > b) {
        printf("ERROR: Point lies outside the grid.\n");
        return -1;
    }

    /* Calculate step size */
    dx = (b-a)/(n - 1);

    /* Special treatment if x=b (endpoint belongs to last segment) */
    if (x == b) {
        idx = n - 2;
        return idx;
    } else if (x == a) {
        idx = 0;
        return idx;
    }

    /* Find index assuming uniform grid */
    idx = floor((x-a)/dx);

    return idx;
}

/* Given an array xi of n grid points, calculate
 * the k-th Lagrange polynomial of degree n-1 that
 * has roots at each grid point except for xi[k]
 * and that is normalised so that its value on
 * xi[k] is 1.0. */
double Lagrange_Nk(int n, int k, double *xi, double x) {

    double prod = 1.0;

    /* For loop that calculates the product
     * of Eq.(7) from the Lecture Notes */
    for (int i=0;i<n;i++) {
        if (i==k) continue;
        prod *= (x - xi[i])/(xi[k] - xi[i]);
    }

    return prod;
}

/* Given an array xi of n grid points, and an array
 * yi of n values, calculate the Lagrange interpolant
 * that passes from all data points (xi[i],yi[i]) and
 * return its value at a given point x in [xi[0],xi[n-1]]. */
double Lagrange_N(int n, double *xi, double *yi, double x) {

    int k;
    double sum = 0.0;

    /* Perform the linear superposition of all L_Nk(x) */
    for (k=0;k<n;k++) {
        sum += yi[k] * Lagrange_Nk(n, k, xi, x);
    }

    return sum;
}


int main(int argc, char *argv[]) {

    /* Set default values for grid */
    int N = 20;  // number of grid segments
    double a, b; // endpoints of grid
    a = 2.0;
    b = 4.0;

    double x;    // where we want to evaluate the interpolant
    x = 3.127;


    /* Parse command-line arguments (optional) */
    /* Read x from command line (1st optional argument) */
    if (argc > 1) x = atof(argv[1]);

    /* Read N from command line (2nd optional argument) */
    if (argc > 2) N = atoi(argv[2]);

    /* Read a, b from command line (3rd and 4th optional arguments) */
    if (argc > 4) {
        a = atof(argv[3]);
        b = atof(argv[4]);
    }


    double xi[N+1];
    double dx = (b-a)/N;

    /* Populate array with grid coordinates */
    for (int i=0; i<=N; i++) {
        xi[i] = a + i*dx;
    }

    double yi[N+1];

    /* Evaluate function on grid */
    for (int i=0; i<=N; i++) {
        yi[i] = f(xi[i]);
    }

    /* Variables to store L_N(x) and its relative error (L_N(x) - f(x))/f(x) */
    double Lx, Rfx;

    Lx = Lagrange_N(N+1, xi, yi, x);
    Rfx = fabs(Lx/f(x) - 1.0);
    printf("Full grid: L_N(%lf) = %lf | R_f = %.3le\n", x, Lx, Rfx);

    int M = M_SUBGRID; // number of segments in the subgrid (M+1 subgrid points)

    /* ADD YOUR CODE FROM HERE */

    int m = locate(N, xi, x);
    double subxi[M + 1];
    int istart = m - M/2;

    if ((M + 1) % 2 != 0) {
        for (int i=0; i <= M; i++) {
            subxi[i] = xi[m - (int)(floor((M + 1) / 2)) + i];
        }
    } else if ((M + 1) % 2 == 0) {
        for (int i=0; i <= M; i++) {
            subxi[i] = xi[m - ((M + 1) / 2) + i + 1];
        }
    }

    double subyi[M+1];

    /* Evaluate function on grid */
    for (int i=0; i<=M; i++) {
        subyi[i] = f(subxi[i]);
    }

    Lx = Lagrange_N(M+1, subxi, subyi, x);


    /* UNTIL HERE */

    Rfx = fabs(Lx/f(x) - 1.0);
    printf("Located x in [x_%d,x_%d] = [%.2lf,%.2lf]\n", m, m+1, xi[m], xi[m+1]);
    printf("M=%d subgrid starting at i=%d\n", M, istart);
    printf("M=%d Local subgrid: L_N(%lf) = %lf | R_f = %.3le\n", M, x, Lx, Rfx);

    return 0;
}
