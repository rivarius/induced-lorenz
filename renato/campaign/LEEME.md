# Cálculos de las secciones 3 a 5

El documento principal es `main.tex` en la raíz del paquete. Se compila con pdfLaTeX. Los archivos de esta carpeta son independientes de la compilación. La figura 2 se incluye directamente desde el PDF aportado.

## Coeficientes y ciclos

Para ejecutar los programas desde esta carpeta se necesitan Python 3, NumPy y SciPy. Matplotlib y LaTeX se usan solo si se desea volver a dibujar el barrido.

```sh
python -m pip install numpy scipy matplotlib
python hopf.py
python ciclos.py > puntos.csv
python ramas.py >> puntos.csv
```

El archivo ya incluido `ciclos.csv` reúne 10 puntos próximos a los umbrales y 62 puntos adicionales de las dos ramas. Las columnas son el parámetro r, la amplitud a en la sección, el periodo T, la altura relativa eta (dz), los multiplicadores estable, trivial e inestable y el residuo de cierre en norma infinito. Se usa la condición inicial (gamma+a, gamma+a, r-1+eta) y la rama simétrica se obtiene por reflexión. Para iniciar el cálculo de las ramas, `ramas.py` usa el periodo y el desplazamiento de cada solución con a igual a 0.4.

## Barrido y comprobación de las cuencas

Desde este directorio, con un compilador C++17 y una terminal compatible con las órdenes siguientes, ejecute

```sh
g++ -O3 -std=c++17 -fopenmp sweep.cpp -o sweep
./sweep datos
./sweep ver60 60 60 0.0005 450 independiente
./sweep ver65 65 65 0.0005 450 independiente
./sweep cruce 80 80.16 0.0005 450 independiente
./sweep ver82 82 82 0.0005 450 independiente
python graficar.py
g++ -O3 -std=c++17 -ffp-contract=off perturbaciones.cpp -o perturbaciones
./perturbaciones ciclos.csv > comprobacion.csv
```

El primer barrido genera los ficheros de máximos, condiciones iniciales y configuración que requiere el script de la gráfica. Puede omitirse la opción -fopenmp para un cálculo secuencial. El PDF de la figura 2 y los resultados tabulados se encuentran en el paquete, por lo que no se necesita repetir ese barrido para leer el trabajo. Los archivos CSV de esta carpeta corresponden a las simulaciones empleadas en el manuscrito.

- `lyapunov_max.csv` y `estado.csv` contienen los resultados de la malla completa de 5001 valores de r.
- `verificacion.csv` compara los exponentes de las tres condiciones iniciales para r igual a 60, 65, 80 y 82. En `lyapunov_refinado.csv` y `estado_refinado.csv` se incluyen los cálculos con paso reducido entre 80 y 80.16.
- `perturbaciones.csv` contiene los 32 ensayos a ambos lados de los puntos de disparo. La columna dx se suma a x e y. El estado maximos_observados significa que hubo máximos sin convergencia detectada a un equilibrio. El exponente es una estimación de tiempo finito.
- Los mapas de cuencas y el esquema geométrico son las figuras originales del manuscrito. El programa de perturbaciones verifica destinos cerca de los ciclos y no genera esos mapas.

Los últimos dígitos, las trayectorias caóticas y el equilibrio alcanzado cerca de una frontera pueden variar con la plataforma y el paso temporal. Las tablas informan los resultados obtenidos con la configuración indicada.
