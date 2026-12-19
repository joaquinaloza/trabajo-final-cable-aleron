# trabajo-final-cable-aleron
Trabajo final de la materia Laboratorio II (UNSa). Propagación y resonancia en un cable elástico acoplado a un alerón idealizado.

**Autora:** Loza María Joaquina
**Materia:** Laboratorio II - Facultad de Ciencias Exactas, Universidad Nacional de Salta (UNSa)

## Descripción
Estudio numérico de la respuesta dinámica de un alerón rígido acoplado a un cable elástico pretensado con mando bloqueado ante ráfagas periódicas y pulsos aislados. Mediante separación de escalas temporales, el sistema se reduce a un oscilador amortiguado de un grado de libertad integrado con Runge-Kutta de cuarto orden (RK4).

## Estructura del repositorio
* `informe/`: informe final en formato PDF y en .tex (LaTeX).
* `codigo.`: implementación en python. Incluye parametros.py, modelo.py, solver.py, graficas.py, main.py.
* `figuras/`: figuras finales (incluidas en el informe).


## Requisitos y ejecución
Requiere python 3 con librerías `numpy` y `matplotlib`

Para reproducir desde la bash:
``` bash
cd codigo
python3 main.py
``` 
