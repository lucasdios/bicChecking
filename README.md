# bicChecking

Herramienta en C para la validación de biclusters mediante múltiples métricas estadísticas y ejecución paralela con OpenMP.

Este proyecto forma parte del Trabajo Fin de Grado **"Validación de biclusters en sistemas paralelos de memoria compartida"**.

## Descripción

`bicChecking` permite evaluar biclusters previamente generados mediante BiBit sobre matrices de expresión génica. La herramienta calcula la calidad de cada bicluster utilizando distintas métricas y filtra aquellos que superan un umbral definido por el usuario.

El sistema soporta:

* Evaluación mediante una única métrica.
* Evaluación *ensemble* mediante estrategias AND y OR.
* Paralelización mediante OpenMP.
* Ejecución tanto en entorno local como en sistemas HPC.
* Generación de estadísticas de calidad y tiempos de ejecución.

## Métricas implementadas

La herramienta incorpora las siguientes métricas de validación:

* Pearson Correlation
* Spearman Correlation
* Kendall Tau
* Mutual Information (MI)
* LogOdds
* Matthews Correlation Coefficient (MCC)

## Requisitos

Para compilar y ejecutar el proyecto se necesita:

* GCC (versión con soporte para OpenMP)
* Biblioteca matemática (`libm`)
* Sistema Linux, macOS o Windows (MinGW/MSYS2)
* Opcionalmente, acceso a un sistema HPC con SLURM

### Compilación manual

```bash
gcc -O3 -fopenmp *.c -lm -o bicchecking
```

## Ejecución

La aplicación se ejecuta desde terminal:

```bash
./bicchecking
```

Durante la ejecución se solicitarán de forma interactiva distintos parámetros:

* Fichero de matriz de expresión génica.
* Fichero de biclusters generado por BiBit.
* Tipo de evaluación (single o ensemble).
* Métrica o métricas a utilizar.
* Umbral de aceptación.
* Número de hilos OpenMP.
* Nombre del fichero de salida.

## Formato de entrada

### Matriz de expresión

Archivo CSV con valores numéricos reales:

```csv
8.12,7.45,6.98
5.34,6.11,7.02
9.01,8.76,8.55
```

### Fichero de biclusters

Formato generado por BiBit:

```text
1,2,3,4;1,2,3
5,7,9;2,4,6
```

Cada línea representa un bicluster:

```text
filas;columnas
```

## Formato de salida

El programa genera un fichero CSV con los biclusters aceptados, manteniendo el mismo formato de entrada.

## Configuración de OpenMP

El número de hilos puede definirse mediante la variable de entorno:

### Linux

```bash
export OMP_NUM_THREADS=8
```

### Windows PowerShell

```powershell
$env:OMP_NUM_THREADS=8
```

## Ejecución en SLURM

Ejemplo de script para sistemas HPC:

```bash
#!/bin/bash
#SBATCH -J bicchecking
#SBATCH --cpus-per-task=32
#SBATCH --time=72:00:00

export OMP_NUM_THREADS=32

./bicchecking
```

## Estructura del proyecto

```text
.
├── main.c
├── matrix.c
├── matrix.h
├── bicluster.c
├── bicluster.h
├── metrics.c
├── metrics.h
├── README.md
└── datasets/
```

## Trabajo asociado

Este software fue desarrollado en el contexto del Trabajo Fin de Grado:

**Validación de biclusters en sistemas paralelos de memoria compartida**

Grado en Ciencia e Ingeniería de Datos
Facultade de Informática
Universidade da Coruña

## Autor

Lucas Dios Touriñán

## Licencia

Proyecto desarrollado con fines académicos y de investigación.
