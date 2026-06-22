#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "bicluster.h"

int parse_int_list(char *str, int **out_array)
{
    int capacity = 100;
    int count = 0;

    int *array = malloc(sizeof(int) * capacity);

    char *token = strtok(str, ",");

    while (token) {

        if (count >= capacity) {
            capacity *= 2;
            array = realloc(array, sizeof(int) * capacity);
        }

        array[count++] = atoi(token) - 1;
        token = strtok(NULL, ",");
    }

    *out_array = array;
    return count;
}

BiclusterSet load_bibit(const char *filename)
{
    FILE *f = fopen(filename, "r");

    if (!f) {
        perror("Error abriendo archivo de biclusters");
        exit(EXIT_FAILURE);
    }

    BiclusterSet set;
    set.count = 0;

    int capacity = 1000;
    set.list = malloc(sizeof(Bicluster) * capacity);

    char line[1000000];

    while (fgets(line, sizeof(line), f)) {

        if (set.count >= capacity) {
            capacity *= 2;
            set.list = realloc(set.list, sizeof(Bicluster) * capacity);
        }

        char *semicolon = strchr(line, ';');

        if (!semicolon)
            continue;

        *semicolon = '\0';

        char *rows_str = line;
        char *cols_str = semicolon + 1;

        cols_str[strcspn(cols_str, "\n")] = 0;

        Bicluster *B = &set.list[set.count];

        B->nrows = parse_int_list(rows_str, &B->rows);
        B->ncols = parse_int_list(cols_str, &B->cols);
        B->quality = 0.0;

        set.count++;
    }

    fclose(f);

    return set;
}

void free_biclusters(BiclusterSet *set)
{
    for (int i = 0; i < set->count; i++) {
        free(set->list[i].rows);
        free(set->list[i].cols);
    }

    free(set->list);
}