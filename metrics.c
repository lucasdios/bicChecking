#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "metrics.h"

int MI_BINS = 5;

/* =========================================================
   AUXILIARES GENERALES
   ========================================================= */

typedef struct {
    double value;
    int index;
} RankItem;

static int cmp_rank_item(const void *a, const void *b)
{
    double va = ((const RankItem *)a)->value;
    double vb = ((const RankItem *)b)->value;

    if (va < vb) return -1;
    if (va > vb) return 1;
    return 0;
}

static double pearson_arrays(const double *x, const double *y, int n)
{
    double mean_x = 0.0, mean_y = 0.0;

    for (int i = 0; i < n; i++) {
        mean_x += x[i];
        mean_y += y[i];
    }

    mean_x /= n;
    mean_y /= n;

    double num = 0.0, den_x = 0.0, den_y = 0.0;

    for (int i = 0; i < n; i++) {
        double dx = x[i] - mean_x;
        double dy = y[i] - mean_y;

        num += dx * dy;
        den_x += dx * dx;
        den_y += dy * dy;
    }

    if (den_x == 0.0 || den_y == 0.0)
        return 0.0;

    return num / sqrt(den_x * den_y);
}

static void compute_ranks(const double *x, int n, double *ranks)
{
    RankItem *items = malloc(sizeof(RankItem) * n);
    if (!items) {
        perror("Error reservando memoria para ranks");
        exit(EXIT_FAILURE);
    }

    for (int i = 0; i < n; i++) {
        items[i].value = x[i];
        items[i].index = i;
    }

    qsort(items, n, sizeof(RankItem), cmp_rank_item);

    int i = 0;
    while (i < n) {
        int j = i + 1;

        while (j < n && items[j].value == items[i].value)
            j++;

        double avg_rank = ((double)(i + 1) + (double)j) / 2.0;

        for (int k = i; k < j; k++) {
            ranks[items[k].index] = avg_rank;
        }

        i = j;
    }

    free(items);
}

static double spearman_pair(const double *x, const double *y, int n)
{
    double *rx = malloc(sizeof(double) * n);
    double *ry = malloc(sizeof(double) * n);

    if (!rx || !ry) {
        perror("Error reservando memoria para Spearman");
        free(rx);
        free(ry);
        exit(EXIT_FAILURE);
    }

    compute_ranks(x, n, rx);
    compute_ranks(y, n, ry);

    double result = pearson_arrays(rx, ry, n);

    free(rx);
    free(ry);

    return result;
}

/* =========================================================
   PEARSON
   ========================================================= */

static double bicluster_quality_pearson(
    const Matrix *M,
    const Bicluster *B,
    int use_abs)
{
    int r = B->nrows;
    int c = B->ncols;

    if (r < 2 || c < 2) return 0.0;

    double *means = malloc(sizeof(double) * r);
    double *norms = malloc(sizeof(double) * r);
    double *centered = malloc(sizeof(double) * r * c);

    if (!means || !norms || !centered) {
        perror("Error reservando memoria en Pearson");
        free(means);
        free(norms);
        free(centered);
        exit(EXIT_FAILURE);
    }

    #define CENT(a, k) centered[(a) * c + (k)]

    for (int a = 0; a < r; a++) {
        int row = B->rows[a];
        double sum = 0.0;

        for (int k = 0; k < c; k++) {
            int col = B->cols[k];
            sum += MAT(M, row, col);
        }

        means[a] = sum / c;
    }

    for (int a = 0; a < r; a++) {
        int row = B->rows[a];
        double sum_sq = 0.0;

        for (int k = 0; k < c; k++) {
            int col = B->cols[k];
            double z = MAT(M, row, col) - means[a];
            CENT(a, k) = z;
            sum_sq += z * z;
        }

        norms[a] = sqrt(sum_sq);
    }

    double total = 0.0;
    long pairs = 0;

    for (int i = 0; i < r; i++) {
        if (norms[i] == 0.0) continue;

        for (int j = i + 1; j < r; j++) {
            if (norms[j] == 0.0) continue;

            double dot = 0.0;

            for (int k = 0; k < c; k++) {
                dot += CENT(i, k) * CENT(j, k);
            }

            double corr = dot / (norms[i] * norms[j]);

            if (use_abs)
                corr = fabs(corr);

            total += corr;
            pairs++;
        }
    }

    #undef CENT

    free(means);
    free(norms);
    free(centered);

    if (pairs == 0) return 0.0;

    return total / pairs;
}

/* =========================================================
   SPEARMAN
   ========================================================= */

static double bicluster_quality_spearman(
    const Matrix *M,
    const Bicluster *B,
    int use_abs)
{
    int r = B->nrows;
    int c = B->ncols;

    if (r < 2 || c < 2) return 0.0;

    double *rank_matrix = malloc(sizeof(double) * r * c);
    double *tmp_values  = malloc(sizeof(double) * c);
    double *norms       = malloc(sizeof(double) * r);
    double *means       = malloc(sizeof(double) * r);

    if (!rank_matrix || !tmp_values || !norms || !means) {
        perror("Error reservando memoria para Spearman");
        free(rank_matrix);
        free(tmp_values);
        free(norms);
        free(means);
        exit(EXIT_FAILURE);
    }

    #define RANK(a, k) rank_matrix[(a) * c + (k)]

    for (int a = 0; a < r; a++) {
        int row = B->rows[a];

        for (int k = 0; k < c; k++) {
            int col = B->cols[k];
            tmp_values[k] = MAT(M, row, col);
        }

        compute_ranks(tmp_values, c, &RANK(a, 0));
    }

    for (int a = 0; a < r; a++) {
        double sum = 0.0;
        for (int k = 0; k < c; k++) {
            sum += RANK(a, k);
        }

        means[a] = sum / c;

        double sum_sq = 0.0;
        for (int k = 0; k < c; k++) {
            double z = RANK(a, k) - means[a];
            sum_sq += z * z;
        }

        norms[a] = sqrt(sum_sq);
    }

    double total = 0.0;
    long pairs = 0;

    for (int i = 0; i < r; i++) {
        if (norms[i] == 0.0) continue;

        for (int j = i + 1; j < r; j++) {
            if (norms[j] == 0.0) continue;

            double dot = 0.0;

            for (int k = 0; k < c; k++) {
                double zi = RANK(i, k) - means[i];
                double zj = RANK(j, k) - means[j];
                dot += zi * zj;
            }

            double corr = dot / (norms[i] * norms[j]);

            if (use_abs)
                corr = fabs(corr);

            total += corr;
            pairs++;
        }
    }

    #undef RANK

    free(rank_matrix);
    free(tmp_values);
    free(norms);
    free(means);

    if (pairs == 0) return 0.0;

    return total / pairs;
}

/* =========================================================
   KENDALL
   ========================================================= */

static double kendall_pair(const double *x, const double *y, int n)
{
    long concordant = 0;
    long discordant = 0;
    long ties_x = 0;
    long ties_y = 0;

    for (int i = 0; i < n - 1; i++) {
        for (int j = i + 1; j < n; j++) {
            double dx = x[i] - x[j];
            double dy = y[i] - y[j];

            if (dx == 0.0 && dy == 0.0) {
                continue;
            } else if (dx == 0.0) {
                ties_x++;
            } else if (dy == 0.0) {
                ties_y++;
            } else {
                double prod = dx * dy;

                if (prod > 0.0)
                    concordant++;
                else if (prod < 0.0)
                    discordant++;
            }
        }
    }

    double num = (double)(concordant - discordant);
    double den = sqrt((double)(concordant + discordant + ties_x) *
                      (double)(concordant + discordant + ties_y));

    if (den == 0.0)
        return 0.0;

    return num / den;
}

static double bicluster_quality_kendall(
    const Matrix *M,
    const Bicluster *B,
    int use_abs)
{
    int r = B->nrows;
    int c = B->ncols;

    if (r < 2 || c < 2) return 0.0;

    double *xi = malloc(sizeof(double) * c);
    double *xj = malloc(sizeof(double) * c);

    if (!xi || !xj) {
        perror("Error reservando memoria para Kendall");
        free(xi);
        free(xj);
        exit(EXIT_FAILURE);
    }

    double total = 0.0;
    long pairs = 0;

    for (int a = 0; a < r; a++) {
        int row_i = B->rows[a];

        for (int k = 0; k < c; k++) {
            int col = B->cols[k];
            xi[k] = MAT(M, row_i, col);
        }

        for (int b = a + 1; b < r; b++) {
            int row_j = B->rows[b];

            for (int k = 0; k < c; k++) {
                int col = B->cols[k];
                xj[k] = MAT(M, row_j, col);
            }

            double s = kendall_pair(xi, xj, c);

            if (use_abs)
                s = fabs(s);

            total += s;
            pairs++;
        }
    }

    free(xi);
    free(xj);

    if (pairs == 0) return 0.0;

    return total / pairs;
}

/* =========================================================
    MI (Mutual Information)
    ========================================================= */

static int discretize(double v, double min, double max, int nbins)
{
    if (max == min) return 0;
    int b = (int)((v - min) / (max - min) * nbins);
    if (b >= nbins) b = nbins - 1;
    if (b < 0) b = 0;
    return b;
}

static double mutual_information_pair(const double *x, const double *y, int n)
{
    int B = MI_BINS;

    int *hist_xy = calloc(B * B, sizeof(int));
    int *hist_x  = calloc(B, sizeof(int));
    int *hist_y  = calloc(B, sizeof(int));

    if (!hist_xy || !hist_x || !hist_y) {
        perror("Error reservando memoria para MI");
        free(hist_xy);
        free(hist_x);
        free(hist_y);
        exit(EXIT_FAILURE);
    }

    double min_x = x[0], max_x = x[0];
    double min_y = y[0], max_y = y[0];

    for (int i = 1; i < n; i++) {
        if (x[i] < min_x) min_x = x[i];
        if (x[i] > max_x) max_x = x[i];
        if (y[i] < min_y) min_y = y[i];
        if (y[i] > max_y) max_y = y[i];
    }

    for (int i = 0; i < n; i++) {
        int bx = discretize(x[i], min_x, max_x, B);
        int by = discretize(y[i], min_y, max_y, B);

        hist_xy[bx * B + by]++;
        hist_x[bx]++;
        hist_y[by]++;
    }

    double mi = 0.0;

    for (int i = 0; i < B; i++) {
        for (int j = 0; j < B; j++) {
            int count = hist_xy[i * B + j];
            if (count == 0) continue;

            double pxy = (double)count / n;
            double px  = (double)hist_x[i] / n;
            double py  = (double)hist_y[j] / n;

            mi += pxy * log(pxy / (px * py));
        }
    }

    free(hist_xy);
    free(hist_x);
    free(hist_y);

    return mi;
}

static double bicluster_quality_mi(
    const Matrix *M,
    const Bicluster *B)
{
    int r = B->nrows;
    int c = B->ncols;

    if (r < 2 || c < 2) return 0.0;

    double *xi = malloc(sizeof(double) * c);
    double *xj = malloc(sizeof(double) * c);

    double total = 0.0;
    long pairs = 0;

    for (int a = 0; a < r; a++) {
        int row_i = B->rows[a];

        for (int k = 0; k < c; k++) {
            xi[k] = MAT(M, row_i, B->cols[k]);
        }

        for (int b = a + 1; b < r; b++) {
            int row_j = B->rows[b];

            for (int k = 0; k < c; k++) {
                xj[k] = MAT(M, row_j, B->cols[k]);
            }

            total += mutual_information_pair(xi, xj, c);
            pairs++;
        }
    }

    free(xi);
    free(xj);

    if (pairs == 0) return 0.0;

    return total / pairs;
}


/* =========================================================
    LogOdds
    ========================================================= */

static double log_odds_pair(const double *x, const double *y, int n)
{
    int B = MI_BINS;

    double min_x = x[0], max_x = x[0];
    double min_y = y[0], max_y = y[0];

    for (int i = 1; i < n; i++) {
        if (x[i] < min_x) min_x = x[i];
        if (x[i] > max_x) max_x = x[i];
        if (y[i] < min_y) min_y = y[i];
        if (y[i] > max_y) max_y = y[i];
    }

    int same = 0;
    int diff = 0;

    for (int i = 0; i < n; i++) {
        int bx = discretize(x[i], min_x, max_x, B);
        int by = discretize(y[i], min_y, max_y, B);

        if (bx == by)
            same++;
        else
            diff++;
    }

    const double eps = 1e-9;

    return log((same + eps) / (diff + eps));
}

static double bicluster_quality_logodds(
    const Matrix *M,
    const Bicluster *B)
{
    int r = B->nrows;
    int c = B->ncols;

    if (r < 2 || c < 2) return 0.0;

    double *xi = malloc(sizeof(double) * c);
    double *xj = malloc(sizeof(double) * c);

    double total = 0.0;
    long pairs = 0;

    for (int a = 0; a < r; a++) {
        int row_i = B->rows[a];

        for (int k = 0; k < c; k++)
            xi[k] = MAT(M, row_i, B->cols[k]);

        for (int b = a + 1; b < r; b++) {
            int row_j = B->rows[b];

            for (int k = 0; k < c; k++)
                xj[k] = MAT(M, row_j, B->cols[k]);

            total += log_odds_pair(xi, xj, c);
            pairs++;
        }
    }

    free(xi);
    free(xj);

    if (pairs == 0) return 0.0;

    return total / pairs;
}


/* =========================================================
    MCC
    ========================================================= */

static void binarize(const double *x, int *bx, int n)
{
    double mean = 0.0;

    for (int i = 0; i < n; i++)
        mean += x[i];

    mean /= n;

    for (int i = 0; i < n; i++)
        bx[i] = (x[i] > mean) ? 1 : 0;
}

static double mcc_pair(const double *x, const double *y, int n)
{
    int *bx = malloc(sizeof(int) * n);
    int *by = malloc(sizeof(int) * n);

    if (!bx || !by) {
        perror("Error reservando memoria para MCC");
        free(bx);
        free(by);
        exit(EXIT_FAILURE);
    }

    binarize(x, bx, n);
    binarize(y, by, n);

    int TP = 0, TN = 0, FP = 0, FN = 0;

    for (int i = 0; i < n; i++) {
        if (bx[i] == 1 && by[i] == 1) TP++;
        else if (bx[i] == 0 && by[i] == 0) TN++;
        else if (bx[i] == 0 && by[i] == 1) FP++;
        else if (bx[i] == 1 && by[i] == 0) FN++;
    }

    free(bx);
    free(by);

    double num = (double)(TP * TN - FP * FN);
    double den = sqrt((double)(TP + FP) *
                      (TP + FN) *
                      (TN + FP) *
                      (TN + FN));

    if (den == 0.0)
        return 0.0;

    return num / den;
}

static double bicluster_quality_mcc(
    const Matrix *M,
    const Bicluster *B)
{
    int r = B->nrows;
    int c = B->ncols;

    if (r < 2 || c < 2) return 0.0;

    double *xi = malloc(sizeof(double) * c);
    double *xj = malloc(sizeof(double) * c);

    if (!xi || !xj) {
        perror("Error reservando memoria para MCC bicluster");
        free(xi);
        free(xj);
        exit(EXIT_FAILURE);
    }

    double total = 0.0;
    long pairs = 0;

    for (int a = 0; a < r; a++) {
        int row_i = B->rows[a];

        for (int k = 0; k < c; k++)
            xi[k] = MAT(M, row_i, B->cols[k]);

        for (int b = a + 1; b < r; b++) {
            int row_j = B->rows[b];

            for (int k = 0; k < c; k++)
                xj[k] = MAT(M, row_j, B->cols[k]);

            total += mcc_pair(xi, xj, c);
            pairs++;
        }
    }

    free(xi);
    free(xj);

    if (pairs == 0) return 0.0;

    return total / pairs;
}

MetricType parse_metric(const char *name)
{
    if (strcmp(name, "pearson") == 0) return METRIC_PEARSON;
    if (strcmp(name, "pearson_abs") == 0) return METRIC_PEARSON_ABS;
    if (strcmp(name, "spearman") == 0) return METRIC_SPEARMAN;
    if (strcmp(name, "spearman_abs") == 0) return METRIC_SPEARMAN_ABS;
    if (strcmp(name, "kendall") == 0) return METRIC_KENDALL;
    if (strcmp(name, "kendall_abs") == 0) return METRIC_KENDALL_ABS;
    if (strcmp(name, "mi") == 0) return METRIC_MI;
    if (strcmp(name, "logodds") == 0) return METRIC_LOGODDS;
    if (strcmp(name, "mcc") == 0) return METRIC_MCC;
    return METRIC_UNKNOWN;
}

const char *metric_to_string(MetricType metric)
{
    switch (metric) {
        case METRIC_PEARSON: return "pearson";
        case METRIC_PEARSON_ABS: return "pearson_abs";
        case METRIC_SPEARMAN: return "spearman";
        case METRIC_SPEARMAN_ABS: return "spearman_abs";
        case METRIC_KENDALL: return "kendall";
        case METRIC_KENDALL_ABS: return "kendall_abs";
        case METRIC_MI: return "mi";
        case METRIC_LOGODDS: return "logodds";
        case METRIC_MCC: return "mcc";
        default: return "unknown";
    }
}

double bicluster_quality(
    const Matrix *M,
    const Bicluster *B,
    MetricType metric)
{
    switch (metric) {
        case METRIC_PEARSON:
            return bicluster_quality_pearson(M, B, 0);

        case METRIC_PEARSON_ABS:
            return bicluster_quality_pearson(M, B, 1);

        case METRIC_SPEARMAN:
            return bicluster_quality_spearman(M, B, 0);

        case METRIC_SPEARMAN_ABS:
            return bicluster_quality_spearman(M, B, 1);

        case METRIC_KENDALL:
            return bicluster_quality_kendall(M, B, 0);

        case METRIC_KENDALL_ABS:
            return bicluster_quality_kendall(M, B, 1);

        case METRIC_MI:
            return bicluster_quality_mi(M, B);
        
        case METRIC_LOGODDS:
            return bicluster_quality_logodds(M, B);
        
        case METRIC_MCC:
            return bicluster_quality_mcc(M, B);

        default:
            fprintf(stderr, "Metrica no reconocida.\n");
            return 0.0;
    }
}