#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include "matrix.h"

#define LINE_BUFFER 1000000

static char detect_delimiter(const char *line)
{
    if (strchr(line, '\t')) return '\t';
    if (strchr(line, ';'))  return ';';
    return ',';
}

static void trim_newline(char *s)
{
    s[strcspn(s, "\r\n")] = '\0';
}

static void strip_outer_quotes(char *s)
{
    size_t len = strlen(s);
    if (len >= 2 && s[0] == '"' && s[len - 1] == '"') {
        memmove(s, s + 1, len - 2);
        s[len - 2] = '\0';
    }
}

static int has_letters(const char *s)
{
    while (*s) {
        if (isalpha((unsigned char)*s)) return 1;
        s++;
    }
    return 0;
}

static int count_tokens(char *line, char delimiter)
{
    int count = 0;
    char delim[2] = { delimiter, '\0' };

    char *token = strtok(line, delim);
    while (token) {
        count++;
        token = strtok(NULL, delim);
    }

    return count;
}

Matrix load_matrix_csv(const char *filename)
{
    FILE *f = fopen(filename, "r");
    if (!f) {
        perror("Error abriendo matriz");
        exit(EXIT_FAILURE);
    }

    char line[LINE_BUFFER];
    int nrows = 0;
    int ncols = 0;

    if (!fgets(line, sizeof(line), f)) {
        fprintf(stderr, "Archivo vacío\n");
        fclose(f);
        exit(EXIT_FAILURE);
    }

    trim_newline(line);
    strip_outer_quotes(line);

    char delimiter = detect_delimiter(line);

    int header = has_letters(line);

    if (!header) {
        char tmp[LINE_BUFFER];
        strcpy(tmp, line);

        int total_tokens = count_tokens(tmp, delimiter);

        ncols = total_tokens;
        nrows = 1;
    }

    while (fgets(line, sizeof(line), f)) {
        trim_newline(line);
        strip_outer_quotes(line);

        if (line[0] == '\0')
            continue;

        if (ncols == 0) {
            char tmp[LINE_BUFFER];
            strcpy(tmp, line);

            int total_tokens = count_tokens(tmp, delimiter);

            ncols = total_tokens - 1;
        }

        nrows++;
    }

    rewind(f);

    if (header) {
        fgets(line, sizeof(line), f);
    }

    Matrix M;
    M.nrows = nrows;
    M.ncols = ncols;
    M.data = malloc(sizeof(double) * nrows * ncols);

    if (!M.data) {
        perror("Error reservando memoria para la matriz");
        fclose(f);
        exit(EXIT_FAILURE);
    }

    int i = 0;
    char delim[2] = { delimiter, '\0' };

    while (fgets(line, sizeof(line), f)) {
        trim_newline(line);
        strip_outer_quotes(line);

        if (line[0] == '\0')
            continue;

        int j = 0;
        char *token = strtok(line, delim);

        if (token) {
            token = strtok(NULL, delim);
        }

        while (token && j < ncols) {
            MAT(&M, i, j) = atof(token);
            token = strtok(NULL, delim);
            j++;
        }

        if (j != ncols) {
            fprintf(stderr, "Error: número de columnas inconsistente en fila %d\n", i);
            fclose(f);
            free(M.data);
            exit(EXIT_FAILURE);
        }

        i++;
    }

    fclose(f);

    return M;
}

void free_matrix(Matrix *M)
{
    free(M->data);
    M->data = NULL;
    M->nrows = 0;
    M->ncols = 0;
}