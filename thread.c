#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <errno.h>
#include <pthread.h>

#define OUTFILE "mandelbrot2.out"
#define number_threads 6


double XMIN = -2;
double YMIN = -2;
double XMAX = 2;
double YMAX = 2;
double RESOLUTION = 0.001;
int NITERMAX = 1500;

struct data_thread {
    int xinit;
    int yinit;
    int xpixel;
    int ypixel;
    int nbpixelx;
    int nbpixely;
    int start_x;
    int end_x;
    int *itertab;
};

void* calcule_points (void* args){
    struct data_thread *data = args;
    for (data->xpixel= data->start_x; data->xpixel < data->end_x; data->xpixel++)
        for (data->ypixel = 0; data->ypixel < data->nbpixely; data->ypixel++)
        {
            double xinit = XMIN + data-> xpixel * RESOLUTION;
            double yinit = YMIN + data-> ypixel * RESOLUTION;
            double x = xinit;
            double y = yinit;
            int iter = 0;
            for (iter = 0; iter < NITERMAX; iter++)
            {
                double prevy = y, prevx = x;
                if ((x * x + y * y) > 4)
                    break;
                x = prevx * prevx - prevy * prevy + xinit;
                y = 2 * prevx * prevy + yinit;
            }
            data->itertab[data->xpixel * data->nbpixely + data->ypixel] = iter;
        }
    
    pthread_exit(NULL);
}


int main(int argc, char **argv)
{
    int *itertab;
    int nbpixelx;
    int nbpixely;
    int xpixel = 0, ypixel = 0;
    FILE *file;
    /*calcul du nombre de pixel*/
    nbpixelx = ceil((XMAX - XMIN) / RESOLUTION);
    nbpixely = ceil((YMAX - YMIN) / RESOLUTION);


    pthread_t threads[number_threads];

    struct data_thread threads_data_tab [number_threads];

    /*allocation du tableau de pixel*/
    if ((itertab = malloc(sizeof(int) * nbpixelx * nbpixely)) == NULL)
    {
        printf("ERREUR d'allocation de itertab, errno : %d(%s) .\n",errno,strerror(errno));
        return EXIT_FAILURE;
    }

    int chunk_size = nbpixelx/number_threads;

    for (size_t i = 0; i < number_threads; i++)
    {

        threads_data_tab[i].itertab=itertab;
        threads_data_tab[i].nbpixelx=nbpixelx;
        threads_data_tab[i].nbpixely=nbpixely;
        
        threads_data_tab[i].xpixel=xpixel;
        threads_data_tab[i].ypixel=ypixel;
        threads_data_tab[i].start_x = i * chunk_size;
        threads_data_tab[i].end_x = (i == number_threads - 1) ? nbpixelx : (i + 1) * chunk_size;
        threads_data_tab[i].xinit = xpixel ;

        threads_data_tab[i].yinit = ypixel;
        
        pthread_create(&threads[i],NULL,calcule_points,&threads_data_tab[i]);
        
    }

    for (int i = 0; i < number_threads; i++) {
        pthread_join(threads[i], NULL);
    }

    /*output des resultats compatible gnuplot*/
    if ((file = fopen(OUTFILE, "w")) == NULL)
    {
        printf("Erreur à l'ouverture du fichier de sortie : errno %d (%s) .\n", errno, strerror(errno));
        return EXIT_FAILURE;
    }
    for (xpixel = 0; xpixel < nbpixelx; xpixel++)
    {
        for (ypixel = 0; ypixel < nbpixely; ypixel++)
        {
            double x = XMIN + xpixel * RESOLUTION;
            double y = YMIN + ypixel * RESOLUTION;
            fprintf(file, "%f %f %d\n", x, y,
                    itertab[xpixel * nbpixely + ypixel]);
        }
        fprintf(file, "\n");
    }
    fclose(file);
    /*sortie du programme*/
    return EXIT_SUCCESS;
}