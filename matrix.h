#ifndef MATRIX_H
#define MATRIX_H

typedef struct {
    int nrows;
    int ncols;
    double *data;
} Matrix;

Matrix load_matrix_csv(const char *filename);
void free_matrix(Matrix *M);

#define MAT(M, i, j) ((M)->data[(i)*((M)->ncols) + (j)])

#endif