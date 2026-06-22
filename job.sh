#!/bin/bash
#SBATCH -J biclustering
#SBATCH -c 64
#SBATCH --mem=32G
#SBATCH -t 72:00:00
#SBATCH -o tumor_OR_64.txt
#SBATCH -D .

echo "===================================="
echo " JOB: Biclustering - OpenMP Tests"
echo "===================================="
echo "Nodo: $(hostname)"
echo "CPUs asignadas: $SLURM_CPUS_PER_TASK"
echo "Fecha inicio: $(date)"
echo ""

cd "$SLURM_SUBMIT_DIR" || exit 1

module load gcc

echo "Compilando..."
gcc -O3 main.c matrix.c bicluster.c metrics.c -lm -fopenmp -o v5
echo "Compilacion completada"
echo ""

# =========================================================
# CONFIGURACION PRINCIPAL
# =========================================================

# Modo de ejecucion:
#   single   -> una sola métrica
#   ensemble -> varias métricas
MODE="ensemble"

# Dataset y biclusters
DATASET="../expressionData/tumor_DEGs.csv"
BICLUSTERS="../resultsBiclusters/biclustersTumor/biclusters_tumor_mnc_22.csv"

# Umbral común
TAU="0.07"

# Hilos a probar
THREADS_LIST=(64)

# -------------------------
# Configuración modo single
# -------------------------
SINGLE_METRIC="kendall"
SINGLE_BINS=5

# ---------------------------
# Configuración modo ensemble
# ---------------------------
# Métricas a usar en ensemble
ENSEMBLE_METRICS=(pearson spearman mcc kendall)

# Bins asociados a cada métrica
# Pon 0 si la métrica no usa bins
ENSEMBLE_BINS=(0 0 0 0)

# Modo de combinación
ENSEMBLE_COMBINATION="OR"

# Prefijo opcional para diferenciar experimentos
TAG="tumor_OR"

# =========================================================
# FUNCIONES AUXILIARES
# =========================================================

metric_needs_bins() {
    local metric="$1"
    if [ "$metric" = "mi" ] || [ "$metric" = "logodds" ]; then
        return 0
    else
        return 1
    fi
}

check_files() {
    if [ ! -f "$DATASET" ]; then
        echo "ERROR: no existe el dataset: $DATASET"
        exit 1
    fi

    if [ ! -f "$BICLUSTERS" ]; then
        echo "ERROR: no existe el fichero de biclusters: $BICLUSTERS"
        exit 1
    fi
}

check_ensemble_config() {
    local n_metrics=${#ENSEMBLE_METRICS[@]}
    local n_bins=${#ENSEMBLE_BINS[@]}

    if [ "$n_metrics" -ne "$n_bins" ]; then
        echo "ERROR: ENSEMBLE_METRICS y ENSEMBLE_BINS deben tener la misma longitud"
        exit 1
    fi

    if [ "$ENSEMBLE_COMBINATION" != "AND" ] && [ "$ENSEMBLE_COMBINATION" != "OR" ]; then
        echo "ERROR: ENSEMBLE_COMBINATION debe ser AND u OR"
        exit 1
    fi
}

print_config() {
    echo "===================================="
    echo " CONFIGURACION"
    echo "===================================="
    echo "Modo: $MODE"
    echo "Dataset: $DATASET"
    echo "Biclusters: $BICLUSTERS"
    echo "Tau: $TAU"
    echo "Hilos: ${THREADS_LIST[*]}"
    echo "Tag: $TAG"

    if [ "$MODE" = "single" ]; then
        echo "Single metric: $SINGLE_METRIC"
        if metric_needs_bins "$SINGLE_METRIC"; then
            echo "Single bins: $SINGLE_BINS"
        fi
    fi

    if [ "$MODE" = "ensemble" ]; then
        echo "Ensemble metrics: ${ENSEMBLE_METRICS[*]}"
        echo "Ensemble bins: ${ENSEMBLE_BINS[*]}"
        echo "Combination: $ENSEMBLE_COMBINATION"
    fi

    echo ""
}

run_single() {
    local threads="$1"
    local outfile="result_${TAG}_${SINGLE_METRIC}_${threads}_threads.txt"
    #local csvout="salida_${TAG}_${SINGLE_METRIC}_${threads}_hilos"

    echo "Ejecutando modo single con $threads hilos"

    if metric_needs_bins "$SINGLE_METRIC"; then
        printf "1\n%s\n%d\n%s\n%s\n%d\n" \
            "$TAU" "$threads" "$csvout" "$SINGLE_METRIC" "$SINGLE_BINS" \
            | ./v5 "$DATASET" "$BICLUSTERS" > "$outfile"
    else
        printf "1\n%s\n%d\n%s\n%s\n" \
            "$TAU" "$threads" "$csvout" "$SINGLE_METRIC" \
            | ./v5 "$DATASET" "$BICLUSTERS" > "$outfile"
    fi

    echo "Resultado guardado en $outfile"
}

run_ensemble() {
    local threads="$1"
    local num_metrics=${#ENSEMBLE_METRICS[@]}
    local outfile="result_${TAG}_ensemble_${ENSEMBLE_COMBINATION}_${threads}_threads.txt"
    #local csvout="salida_${TAG}_ensemble_${ENSEMBLE_COMBINATION}_${threads}_hilos"

    echo "Ejecutando modo ensemble con $threads hilos"

    local input=""
    input+="2\n"
    input+="$TAU\n"
    input+="$threads\n"
    input+="$csvout\n"
    input+="$num_metrics\n"

    for ((i=0; i<num_metrics; i++)); do
        local metric="${ENSEMBLE_METRICS[$i]}"
        local bins="${ENSEMBLE_BINS[$i]}"

        input+="$metric\n"

        if metric_needs_bins "$metric"; then
            input+="$bins\n"
        fi
    done

    input+="$ENSEMBLE_COMBINATION\n"

    printf "%b" "$input" | ./v5 "$DATASET" "$BICLUSTERS" > "$outfile"

    echo "Resultado guardado en $outfile"
}

# =========================================================
# EJECUCION
# =========================================================

check_files

if [ "$MODE" = "ensemble" ]; then
    check_ensemble_config
fi

print_config

echo "===================================="
echo " INICIO DE EXPERIMENTOS"
echo "===================================="

for t in "${THREADS_LIST[@]}"
do
    echo ""
    echo "==============================="
    echo "Ejecutando con $t hilos"
    echo "==============================="

    if [ "$MODE" = "single" ]; then
        run_single "$t"
    elif [ "$MODE" = "ensemble" ]; then
        run_ensemble "$t"
    else
        echo "ERROR: MODE debe ser 'single' o 'ensemble'"
        exit 1
    fi
done

echo ""
echo "===================================="
echo " FIN DE EXPERIMENTOS"
echo "===================================="
echo "Fecha fin: $(date)"
