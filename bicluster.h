#ifndef BICLUSTER_H
#define BICLUSTER_H

typedef struct {
    int *rows;
    int nrows;

    int *cols;
    int ncols;

    double quality;
} Bicluster;

typedef struct {
    Bicluster *list;
    int count;
} BiclusterSet;

BiclusterSet load_bibit(const char *filename);
void free_biclusters(BiclusterSet *set);

#endif