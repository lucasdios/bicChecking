#ifndef METRICS_H
#define METRICS_H

#include "matrix.h"
#include "bicluster.h"

typedef enum {
    METRIC_PEARSON,
    METRIC_PEARSON_ABS,
    METRIC_SPEARMAN,
    METRIC_SPEARMAN_ABS,
    METRIC_KENDALL,
    METRIC_KENDALL_ABS,
    METRIC_MI,
    METRIC_LOGODDS,
    METRIC_MCC,
    METRIC_UNKNOWN
} MetricType;

extern int MI_BINS;

MetricType parse_metric(const char *name);
const char *metric_to_string(MetricType metric);

double bicluster_quality(
    const Matrix *M,
    const Bicluster *B,
    MetricType metric
);

#endif