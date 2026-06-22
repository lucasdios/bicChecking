#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>
#include "matrix.h"
#include "bicluster.h"
#include "metrics.h"

#define MAX_METRICS 16

typedef struct {
    MetricType metric;
    int bins;
} MetricConfig;

typedef enum {
    COMB_AND,
    COMB_OR
} CombinationMode;

static void read_string(const char *prompt, char *buffer, size_t size)
{
    printf("%s", prompt);

    if (fgets(buffer, (int)size, stdin) == NULL) {
        fprintf(stderr, "Error leyendo entrada.\n");
        exit(EXIT_FAILURE);
    }

    buffer[strcspn(buffer, "\r\n")] = '\0';
}

static int read_int(const char *prompt)
{
    char buffer[256];
    char *endptr;
    long value;

    while (1) {
        read_string(prompt, buffer, sizeof(buffer));
        value = strtol(buffer, &endptr, 10);

        if (endptr != buffer && *endptr == '\0')
            return (int)value;

        printf("Entrada no valida. Intenta de nuevo.\n");
    }
}

static double read_double(const char *prompt)
{
    char buffer[256];
    char *endptr;
    double value;

    while (1) {
        read_string(prompt, buffer, sizeof(buffer));
        value = strtod(buffer, &endptr);

        if (endptr != buffer && *endptr == '\0')
            return value;

        printf("Entrada no valida. Intenta de nuevo.\n");
    }
}

static int metric_needs_bins(MetricType metric)
{
    return (metric == METRIC_MI || metric == METRIC_LOGODDS);
}

static MetricType ask_metric(void)
{
    char metric_name[256];
    MetricType metric = METRIC_UNKNOWN;

    while (metric == METRIC_UNKNOWN) {
        printf("\nMetricas disponibles:\n");
        printf("  - pearson\n");
        printf("  - pearson_abs\n");
        printf("  - spearman\n");
        printf("  - spearman_abs\n");
        printf("  - kendall\n");
        printf("  - kendall_abs\n");
        printf("  - mi\n");
        printf("  - logodds\n");
        printf("  - mcc\n\n");

        read_string("Introduce la metrica a utilizar: ", metric_name, sizeof(metric_name));
        metric = parse_metric(metric_name);

        if (metric == METRIC_UNKNOWN)
            printf("Metrica no reconocida. Intenta de nuevo.\n");
    }

    return metric;
}

static MetricConfig ask_metric_config(int idx)
{
    MetricConfig cfg;
    cfg.metric = ask_metric();
    cfg.bins = 5;

    if (metric_needs_bins(cfg.metric)) {
        cfg.bins = read_int("Introduce el numero de bins para la discretizacion: ");
        while (cfg.bins <= 0) {
            printf("El numero de bins debe ser mayor que 0.\n");
            cfg.bins = read_int("Introduce el numero de bins para la discretizacion: ");
        }
    }

    printf("Metrica %d seleccionada: %s\n", idx + 1, metric_to_string(cfg.metric));
    if (metric_needs_bins(cfg.metric))
        printf("Bins: %d\n", cfg.bins);

    return cfg;
}

static CombinationMode ask_combination_mode(void)
{
    char mode[32];

    while (1) {
        read_string("Introduce el modo de combinacion (AND / OR): ", mode, sizeof(mode));

        if (strcmp(mode, "AND") == 0 || strcmp(mode, "and") == 0)
            return COMB_AND;

        if (strcmp(mode, "OR") == 0 || strcmp(mode, "or") == 0)
            return COMB_OR;

        printf("Modo no valido. Escribe AND u OR.\n");
    }
}

static void ensure_csv_extension(char *filename, size_t size)
{
    size_t len = strlen(filename);

    if (len >= 4 && strcmp(filename + len - 4, ".csv") == 0)
        return;

    if (len + 4 < size)
        strcat(filename, ".csv");
}

static void write_bicluster(FILE *f, const Bicluster *B)
{
    for (int i = 0; i < B->nrows; i++) {
        fprintf(f, "%d", B->rows[i] + 1);
        if (i < B->nrows - 1) fprintf(f, ",");
    }

    fprintf(f, ";");

    for (int j = 0; j < B->ncols; j++) {
        fprintf(f, "%d", B->cols[j] + 1);
        if (j < B->ncols - 1) fprintf(f, ",");
    }

    fprintf(f, "\n");
}

static int bicluster_passes_metric(const Matrix *M,
                                   const Bicluster *B,
                                   MetricConfig cfg,
                                   double tau,
                                   double *quality_out)
{
    if (metric_needs_bins(cfg.metric))
        MI_BINS = cfg.bins;

    double q = bicluster_quality(M, B, cfg.metric);

    if (quality_out)
        *quality_out = q;

    return (q >= tau);
}

int main(int argc, char **argv)
{
    if (argc < 3) {
        printf("Uso:\n");
        printf("%s matriz.csv biclusters.csv\n", argv[0]);
        return 1;
    }

    double t_total0 = omp_get_wtime();

    double t_load0 = omp_get_wtime();
    Matrix M = load_matrix_csv(argv[1]);
    BiclusterSet B = load_bibit(argv[2]);
    double t_load1 = omp_get_wtime();

    printf("Matriz: %d x %d\n", M.nrows, M.ncols);
    printf("Biclusters cargados: %d\n", B.count);

    if (B.count > 0) {
        printf("Primer bicluster: filas=%d columnas=%d\n",
               B.list[0].nrows,
               B.list[0].ncols);
    }

    int mode_choice = read_int("\nQuieres usar 1 metrica o varias? (1 / 2): ");
    while (mode_choice != 1 && mode_choice != 2) {
        printf("Opcion no valida.\n");
        mode_choice = read_int("Quieres usar 1 metrica o varias? (1 / 2): ");
    }

    double tau = read_double("Introduce el valor de tau: ");

    int num_threads = read_int("Introduce el numero de hilos a utilizar: ");
    while (num_threads <= 0) {
        printf("El numero de hilos debe ser mayor que 0.\n");
        num_threads = read_int("Introduce el numero de hilos a utilizar: ");
    }

    omp_set_dynamic(0);
    omp_set_num_threads(num_threads);

    char output_filename[512];
    read_string("Introduce el nombre del archivo de salida: ", output_filename, sizeof(output_filename));
    ensure_csv_extension(output_filename, sizeof(output_filename));

    FILE *out = fopen(output_filename, "w");
    if (!out) {
        perror("Error abriendo archivo de salida");
        free_matrix(&M);
        free_biclusters(&B);
        return 1;
    }

    double t_comp0 = omp_get_wtime();

    int written = 0;

    if (mode_choice == 1) {
        MetricConfig cfg = ask_metric_config(0);

        double min_q = 1e9;
        double max_q = -1e9;
        double sum_q = 0.0;

        double *qualities = malloc(sizeof(double) * B.count);
        int *accepted = malloc(sizeof(int) * B.count);

        if (!qualities || !accepted) {
            perror("Error reservando memoria para el modo paralelo");
            free(qualities);
            free(accepted);
            fclose(out);
            free_matrix(&M);
            free_biclusters(&B);
            return 1;
        }

        if (metric_needs_bins(cfg.metric))
            MI_BINS = cfg.bins;

        #pragma omp parallel for schedule(dynamic,10) reduction(+:sum_q,written) reduction(min:min_q) reduction(max:max_q)
        for (int k = 0; k < B.count; k++) {
            double q = bicluster_quality(&M, &B.list[k], cfg.metric);
            int pass = (q >= tau);

            qualities[k] = q;
            accepted[k] = pass;

            if (q < min_q) min_q = q;
            if (q > max_q) max_q = q;
            sum_q += q;

            if (pass)
                written++;
        }

        for (int k = 0; k < B.count; k++) {
            if (accepted[k]) {
                write_bicluster(out, &B.list[k]);
            }
        }

        printf("\n=== RESULTADOS ===\n");
        printf("Modo: una metrica\n");
        printf("Metrica: %s\n", metric_to_string(cfg.metric));
        if (metric_needs_bins(cfg.metric))
            printf("Bins: %d\n", cfg.bins);
        printf("Tau: %.6f\n", tau);
        printf("Hilos: %d\n", num_threads);
        printf("Quality min: %.6f\n", min_q);
        printf("Quality max: %.6f\n", max_q);
        printf("Quality avg: %.6f\n", sum_q / B.count);

        free(qualities);
        free(accepted);
    }
    else {
        int num_metrics = read_int("Cuantas metricas quieres usar? ");
        while (num_metrics < 2 || num_metrics > MAX_METRICS) {
            printf("Introduce un numero entre 2 y %d.\n", MAX_METRICS);
            num_metrics = read_int("Cuantas metricas quieres usar? ");
        }

        MetricConfig configs[MAX_METRICS];
        for (int i = 0; i < num_metrics; i++) {
            printf("\n--- Configuracion de la metrica %d ---\n", i + 1);
            configs[i] = ask_metric_config(i);
        }

        CombinationMode comb_mode = ask_combination_mode();

        int accepted_per_metric[MAX_METRICS];
        for (int i = 0; i < num_metrics; i++)
            accepted_per_metric[i] = 0;

        int *accepted = malloc(sizeof(int) * B.count);
        if (!accepted) {
            perror("Error reservando memoria para ensemble");
            fclose(out);
            free_matrix(&M);
            free_biclusters(&B);
            return 1;
        }

        #pragma omp parallel
        {
            int local_metric_pass[MAX_METRICS];
            int local_counts[MAX_METRICS] = {0};
            int local_written = 0;

            #pragma omp for schedule(dynamic,10)
            for (int k = 0; k < B.count; k++) {

                for (int i = 0; i < num_metrics; i++)
                    local_metric_pass[i] = 0;

                int keep = (comb_mode == COMB_AND) ? 1 : 0;

                if (comb_mode == COMB_AND) {
                    for (int i = 0; i < num_metrics; i++) {
                        MetricConfig cfg = configs[i];

                        if (metric_needs_bins(cfg.metric))
                            MI_BINS = cfg.bins;

                        double q = bicluster_quality(&M, &B.list[k], cfg.metric);
                        local_metric_pass[i] = (q >= tau);

                        if (local_metric_pass[i]) {
                            local_counts[i]++;
                        } else {
                            keep = 0;
                            break;
                        }
                    }
                } else {
                    for (int i = 0; i < num_metrics; i++) {
                        MetricConfig cfg = configs[i];

                        if (metric_needs_bins(cfg.metric))
                            MI_BINS = cfg.bins;

                        double q = bicluster_quality(&M, &B.list[k], cfg.metric);
                        local_metric_pass[i] = (q >= tau);

                        if (local_metric_pass[i]) {
                            local_counts[i]++;
                            keep = 1;
                        }
                    }
                }

                accepted[k] = keep;

                if (keep)
                    local_written++;
            }

            #pragma omp critical
            {
                for (int i = 0; i < num_metrics; i++)
                    accepted_per_metric[i] += local_counts[i];

                written += local_written;
            }
        }

        for (int k = 0; k < B.count; k++) {
            if (accepted[k]) {
                write_bicluster(out, &B.list[k]);
            }
        }

        printf("\n=== RESULTADOS ===\n");
        printf("Modo: ensemble\n");
        printf("Combinacion: %s\n", (comb_mode == COMB_AND) ? "AND" : "OR");
        printf("Tau comun: %.6f\n", tau);
        printf("Hilos: %d\n", num_threads);

        if (comb_mode == COMB_AND) {
            for (int i = 0; i < num_metrics; i++) {
                printf("Metrica %d: %s", i + 1, metric_to_string(configs[i].metric));
                if (metric_needs_bins(configs[i].metric))
                    printf(" (bins=%d)", configs[i].bins);
                printf(" -> superaciones registradas durante la evaluacion AND: %d\n",
                       accepted_per_metric[i]);
            }
        } else {
            for (int i = 0; i < num_metrics; i++) {
                printf("Metrica %d: %s", i + 1, metric_to_string(configs[i].metric));
                if (metric_needs_bins(configs[i].metric))
                    printf(" (bins=%d)", configs[i].bins);
                printf(" -> aceptados individualmente: %d / %d (%.2f%%)\n",
                       accepted_per_metric[i],
                       B.count,
                       100.0 * (double)accepted_per_metric[i] / B.count);
            }
        }

        free(accepted);
    }

    double t_comp1 = omp_get_wtime();
    double t_total1 = omp_get_wtime();

    fclose(out);

    double ratio = (double)written / B.count;

    printf("Biclusters escritos en '%s': %d / %d (%.2f%%)\n",
           output_filename,
           written,
           B.count,
           ratio * 100.0);

    printf("Tiempo de carga: %.6f s\n", t_load1 - t_load0);
    printf("Tiempo de calculo: %.6f s\n", t_comp1 - t_comp0);
    printf("Tiempo total: %.6f s\n", t_total1 - t_total0);

    free_matrix(&M);
    free_biclusters(&B);

    return 0;
}