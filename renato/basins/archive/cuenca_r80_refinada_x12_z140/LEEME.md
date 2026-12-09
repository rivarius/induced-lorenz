# Cuenca refinada para r=80 en x0=y0 ∈ [-12,12] y z0 ∈ [-5,140]

Cálculo efectuado en este entorno con:
- nx = 361
- nz = 460
- dt = 0.005
- tf = 400.0
- ventana final = 50.0

## Archivos
- figura_r80_refinada_x12_z140.png : imagen generada.
- eje_x0.csv, eje_z0.csv : ejes de la malla.
- r80_matriz_clases.csv, r80_clases.npy : clases sobre la malla completa.
- r80_semimalla_positiva.npz : datos realmente integrados para x0>=0.
- resumen.json : parámetros, dominio y conteos.
- figura8_r80_refinar_x12_z140.py : script para abrir los datos o recalcular.

## Uso local
### Regenerar la figura desde los datos guardados
python figura8_r80_refinar_x12_z140.py --solo-grafica

### Recalcular con la resolución usada aquí
python figura8_r80_refinar_x12_z140.py --nx 361 --nz 460 --dt 0.005 --tf 400.0 --window 50.0

### Recalcular con una resolución mayor en tu equipo
python figura8_r80_refinar_x12_z140.py --nx 481 --nz 560 --dt 0.005 --tf 400 --window 50

Nota: el script reconstruye la malla completa por simetría exacta a partir de la semimalla positiva x0>=0.
