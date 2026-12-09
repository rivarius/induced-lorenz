# Barrido de cuencas del sistema de Renato para r > 65

## Sistema
x′=10(y−x), y′=r x−y−xz, z′=(z+1)(xy−0.1z).

Sección: (x0,y0,z0)=(u,u,z0); u∈[-8,8], z0∈[-5,1.65*r−1].

Integración mediante RK4 con `dt=0.005`, `0.004` o `0.0025` según el estudio, hasta t=400. Simetría exacta (x,y,z)↦(−x,−y,z) para reflejar la mitad negativa de la malla. La comparación cuantitativa se refiere únicamente a z0>−1.

Clases: 0 escape analítico inferior; 1 convergencia a C+ (negro), 2 convergencia a C− (amarillo), 3 no convergencia a equilibrios durante 400 unidades (verde); 4 escape numérico (diagnóstico magenta); 5 otro/no resuelto (gris).

La clase 3 NO prueba caos ni persistencia asintótica. En r=80.1 60 condiciones inicialmente clasificadas en la clase 3 pasaron a C± al extender la integración a t=1200; a r=80, 60/60 permanecieron oscilatorias hasta ese tiempo. DOP853 con tolerancias estrictas reproduce la diferencia entre r=80.06 y r=80.08 para la condición (1,1,1). No se ha determinado formalmente un valor de crisis ni demostrado la desaparición global del atractor caótico.

## Archivos
- `comparacion_cuencas_r15_80_82_90.png` compara las secciones.
- `figura_r82_alta_resolucion.png` y `figura_r90_alta_resolucion.png` representan las mallas de 420x560.
- `datos_r82_alta_resolucion.npz` y `datos_r90_alta_resolucion.npz`: arrays `classes`, `x0`, `z0` etc.; datos reales, sin interpolación numérica de clases.
- `resumen_comparativo.csv`: porcentajes por sección y metadatos.
- `fraccion_cuencas_vs_r.png`: valores exploratorios, mallas y pasos heterogéneos, no estimaciones certificadas del volumen tridimensional.
- `barrido_r_mas_alla65.py`: programa reproducible (requiere Python, NumPy, Matplotlib, Numba).

La semejanza con r=15 se refiere al entrelazamiento de las cuencas de dos equilibrios puntuales. No demuestra la misma topología de frontera ni el mismo mecanismo global.


## Actualización
- `figura_r82_alta_resolucion_sin_verde.png` y `figura_r90_alta_resolucion_sin_verde.png` eliminan de la barra la categoría del atractor extraño, porque en esos dos casos no se detectaron puntos de clase oscilatoria en la malla calculada.
- `abrir_r82_r90.py` abre los archivos `.npz` y regenera las figuras directamente desde los datos guardados.
- `barrido_r_mas_alla65.py` permite repetir el barrido y recomputar las cuencas.
