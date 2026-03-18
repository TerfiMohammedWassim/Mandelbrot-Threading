#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <errno.h>
#include <mpi.h>

#define OUTFILE "mandelbrot4.out"

double XMIN = -2;
double YMIN = -2;
double XMAX = 2;
double YMAX = 2;
double RESOLUTION = 0.001;
int NITERMAX = 1500;

void calcule_points(int xstart, int xend, int nbpixely, int *local_tab) {
    for (int xpixel = xstart; xpixel < xend; xpixel++) {
        for (int ypixel = 0; ypixel < nbpixely; ypixel++) {
            double xinit = XMIN + xpixel * RESOLUTION;
            double yinit = YMIN + ypixel * RESOLUTION;
            double x = xinit;
            double y = yinit;
            int iter;
            for (iter = 0; iter < NITERMAX; iter++) {
                double prevx = x, prevy = y;
                if ((x * x + y * y) > 4)
                    break;
                x = prevx * prevx - prevy * prevy + xinit;
                y = 2 * prevx * prevy + yinit;
            }
            local_tab[(xpixel - xstart) * nbpixely + ypixel] = iter;
        }
    }
}

int main(int argc, char **argv) {
    int rank, size;

    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    int nbpixelx = ceil((XMAX - XMIN) / RESOLUTION);
    int nbpixely = ceil((YMAX - YMIN) / RESOLUTION);

    int base  = nbpixelx / size;
    int extra = nbpixelx % size;

    int local_xcount = base + (rank < extra ? 1 : 0);
    int xstart = rank * base + (rank < extra ? rank : extra);
    int xend   = xstart + local_xcount;

    int *local_tab = malloc(sizeof(int) * local_xcount * nbpixely);
    if (local_tab == NULL) {
        fprintf(stderr, "[rank %d] ERREUR malloc local_tab: %s\n", rank, strerror(errno));
        MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
    }

    double t_start = MPI_Wtime();
    calcule_points(xstart, xend, nbpixely, local_tab);
    double t_end = MPI_Wtime();
    printf("[rank %d] computed rows %d-%d in %.3f s\n", rank, xstart, xend - 1, t_end - t_start);

    int *recvcounts = NULL;
    int *displs     = NULL;
    int *itertab    = NULL;

    if (rank == 0) {
        recvcounts = malloc(sizeof(int) * size);
        displs     = malloc(sizeof(int) * size);
        itertab    = malloc(sizeof(int) * nbpixelx * nbpixely);
        if (!recvcounts || !displs || !itertab) {
            fprintf(stderr, "[rank 0] ERREUR malloc gather buffers\n");
            MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
        }

        int offset = 0;
        for (int i = 0; i < size; i++) {
            int cnt     = base + (i < extra ? 1 : 0);
            recvcounts[i] = cnt * nbpixely;
            displs[i]     = offset;
            offset       += recvcounts[i];
        }
    }

    MPI_Gatherv(
        local_tab,              
        local_xcount * nbpixely,
        MPI_INT,
        itertab,                
        recvcounts,             
        displs,                 
        MPI_INT,
        0,                      
        MPI_COMM_WORLD
    );

    /*if (rank == 0) {
        FILE *file = fopen(OUTFILE, "w");
        if (file == NULL) {
            fprintf(stderr, "Erreur ouverture fichier: %s\n", strerror(errno));
            MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
        }

        for (int xpixel = 0; xpixel < nbpixelx; xpixel++) {
            for (int ypixel = 0; ypixel < nbpixely; ypixel++) {
                double x = XMIN + xpixel * RESOLUTION;
                double y = YMIN + ypixel * RESOLUTION;
                fprintf(file, "%f %f %d\n", x, y,
                        itertab[xpixel * nbpixely + ypixel]);
            }
            fprintf(file, "\n");
        }

        fclose(file);
        free(recvcounts);
        free(displs);
        free(itertab);

        printf("Output written to %s\n", OUTFILE);
    }*/

    free(local_tab);
    MPI_Finalize();
    return EXIT_SUCCESS;
}
