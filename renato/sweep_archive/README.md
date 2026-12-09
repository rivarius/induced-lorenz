# Bifurcación y máximo exponente de Lyapunov del sistema de Lorenz inducido

El barrido usa `sigma = 10`, `b = 0.1` y `h = 1`. Cada valor de `r` parte de las mismas tres condiciones iniciales fijas. La malla contiene 5001 valores en `[0, 100]`, con incremento de `0.02`.

| Fila de la matriz de CIs | Condición inicial `(x0, y0, z0)` | Color |
|---|---|---|
| 1 | `(2.5, 2.5, 59)` | Negro |
| 2 | `(-2.5, -2.5, 59)` | Amarillo |
| 3 | `(1, 1, 30)` | Verde |

El color identifica la condición inicial para todo el barrido. El estado alcanzado por una CI puede variar con `r`.

## Graficar

Extrae todo el ZIP. Desde la carpeta extraída ejecuta estos comandos con Python 3. En Windows puedes usar `py` en lugar de `python`.

```sh
python -m pip install numpy matplotlib
python graficar.py
```

El script genera `figuras/lorenz_bifurcacion_lyapunov.pdf`. Usa `pdflatex` con el paquete PGF de una instalación de LaTeX, como MiKTeX o TeX Live. Añade `--formato ambos` si quieres también un PNG de 350 dpi. La conversión a PNG con LaTeX usa Poppler o Ghostscript. Para una vista previa en un equipo sin LaTeX puedes ejecutar `python graficar.py --formato png --sin-latex` con las fuentes incluidas en Matplotlib.

El panel superior superpone los máximos de `y(t)`. El panel inferior presenta el máximo exponente de Lyapunov en la misma malla de `r`. Las líneas grises verticales sitúan los umbrales de Hopf. El recuadro interior inferior sigue el formato de las figuras de Duffing del 25 de enero de 2026, con fondo transparente y borde gris. Incluye los parámetros del modelo, el método, los pasos, los tiempos de integración y la renormalización del vector tangente.

## Archivos de datos

| Archivo en `datos/` | Contenido |
|---|---|
| `CIs.dat` | Matriz numérica de 3 filas por 3 columnas. Cada fila contiene `x0 y0 z0`. |
| `CI1.dat`, `CI2.dat`, `CI3.dat` | Dos columnas `r y_max` separadas por espacio y sin encabezado. Puede haber varios máximos para un mismo valor de `r`. |
| `lyapunov_max.csv` | Una fila por valor de `r` y tres columnas de estimaciones en el orden de las CIs. |
| `estado.csv` | Estado al final de la integración, última posición, cuentas de máximos y exponentes estimados por separado en las dos mitades de la observación. |
| `maximos_en_convergencia.csv` | Extremos detectados en trayectorias que se aproximaron a un equilibrio al final de la observación. |
| `configuracion.json` | Parámetros del modelo y de integración que lee el script. |
| `verificacion.csv` | Comprobación en `r = 60, 65, 80, 82` con dos pasos temporales y dos ventanas de observación. |

Para usar las matrices en NumPy basta con `np.loadtxt("datos/CI1.dat")`. En Mathematica, `Import["datos/CI1.dat", "Table"]` devuelve las dos columnas.

## Método numérico

Se integra el campo `(10(y-x), x(r-z)-y, (z+1)(xy-0.1z))` mediante RK4 con paso fijo de `0.001`. Se descartan las primeras 600 unidades de tiempo y se observan las siguientes 150. Los máximos de `y` se estiman por interpolación cuadrática en tres muestras consecutivas. El umbral de diferencia de muestras figura en la configuración.

En una trayectoria que permanece a distancia euclídea menor o igual a `1e-6` de un mismo equilibrio durante las últimas 30 unidades, el diagrama registra una sola ordenada analítica de ese equilibrio. Los máximos detectados durante la aproximación se conservan en `maximos_en_convergencia.csv`. El estado `sin_maximo_observado` indica que la ventana no produjo un máximo con el criterio usado ni se cumplió la tolerancia de aproximación a un equilibrio.

Para estimar el máximo exponente, se integra la ecuación variacional con el jacobiano del campo y las mismas etapas de RK4. El vector tangente se alinea durante las últimas 150 unidades del transitorio y se renormaliza cada unidad de tiempo. La estimación divide la suma de logaritmos de los factores de expansión de la ventana de observación entre su duración. Estos exponentes son estimaciones de tiempo finito. Los dos valores por mitades permiten revisar su variación en presencia de transitorios largos.

La transformación `(x,y,z) -> (-x,-y,z)` lleva la CI 1 a la CI 2. Se obtienen los máximos de `y` de la CI 2 cambiando el signo de los mínimos de la CI 1. Las estimaciones de Lyapunov de ambas CIs coinciden porque la transformación conserva la norma del vector tangente. La comprobación de paso reducido integra de forma independiente la CI 2 y emplea su vector tangente inicial reflejado.

## Regenerar el barrido

```sh
g++ -O3 -std=c++17 -fopenmp sweep.cpp -o sweep
./sweep datos_nuevos
```

La compilación sin `-fopenmp` ejecuta el barrido en serie. El archivo `sweep.cpp` amplía el barrido anterior con la integración variacional y la escritura de las matrices. Para reproducir una comprobación puntual con paso reducido y un tiempo de observación de 450, usa el comando siguiente.

```sh
./sweep comprobacion_60 60 60 0.0005 450 independiente
```
