# Replicación Numérica NMPC con Conciencia Energética para un Cuadricóptero UAV

**Autores:** Eduardo Pedro Maque Quispe, Jose Alfredo Charca Mamani  
**Institución:** Escuela Profesional de Ingeniería Electrónica — Universidad Nacional de San Agustín de Arequipa (UNSA)

Este repositorio contiene el código fuente, los datos de salida y los registros de ejecución correspondientes al manuscrito *"Replicación Numérica y Validación de Reproducibilidad del Control Predictivo No Lineal con Conciencia Energética para un Cuadricóptero UAV"*.

---

## 1. Contenido del Repositorio

* `config_parametros.m`: Define los parámetros físicos del cuadricóptero, el coeficiente energético común e invariante (`c_pow = 32.548 W/N^1.5`), las ganancias de PID y LQR, los pesos del NMPC y los 7 destinos de prueba.
* `resolver_nmpc_casadi.m`: Implementa la formulación del problema de programación no lineal (NLP) en CasADi/IPOPT (`tol = 1e-6`, `max_iter = 1000`, integración por Euler hacia adelante con `Ts = 0.01 s` e inicialización en caliente en vuelo estacionario).
* `main_simulacion_articulo.m`: Script principal que ejecuta los cuatro controladores (PID, LQR, NMPC directo y NMPC+MAT) en los 7 escenarios y exporta las tablas, registros y gráficas.
* `resultados_articulo/`: Carpeta con los resultados pre-generados para verificación directa sin necesidad de re-ejecutar:
  * `Tabla_III_Resultados.csv`: Consumo energético [J] y error en estado estacionario SSE [%] (Tabla IV del artículo).
  * `Metricas_IPOPT_y_Esfuerzo.csv`: Tiempos de resolución, iteraciones, estado `Solve_Succeeded`, empuje pico y ángulo máximo de inclinación (Tabla V del artículo).
  * `Log_Reproducibilidad.txt`: Registro exacto de versiones de software, ahorros promedio/acumulados y ganancias de LQR.
  * `Figura5_Energia.png`, `Figura6_Convergencia.png`, `Figura7_Trayectoria3D_y_Empuje.png`.

---

## 2. Requisitos y Cómo Ejecutar la Simulación

Por estándar de reproducibilidad y límites de tamaño de repositorio, la librería externa **CasADi** no se incluye en este directorio. Para reproducir los resultados desde cero:

1. **Software requerido:**
   * **MATLAB:** R2026a Update 3 (v26.1.0.3276743) con *Control System Toolbox* (para el cálculo de `lqr`).
   * **CasADi v3.8.1** (con solucionador **IPOPT** integrado): Descargar la versión oficial para su sistema operativo desde [CasADi 3.8.1 Releases](https://github.com/casadi/casadi/releases/tag/3.8.1) o [web.casadi.org](https://web.casadi.org/get/).
2. **Configuración en MATLAB:**
   * Descomprima CasADi 3.8.1 en su equipo y agréguelo al *path* de MATLAB ejecutando en la ventana de comandos:
     ```matlab
     addpath('C:\ruta_donde_descomprimio\casadi-3.8.1');
     ```
3. **Ejecución:**
   * Abra `main_simulacion_articulo.m` en MATLAB y ejecútelo presionando **F5** (o escriba `main_simulacion_articulo` en la consola).
   * El script regenerará automáticamente todos los archivos `.csv`, el `Log_Reproducibilidad.txt` y las 3 figuras dentro de `./resultados_articulo/`.

---

## 3. Resumen de Resultados Esperados

* **Modelo energético común:** `c_pow = 32.548 W/N^1.5` (aplicado por igual a los 4 controladores).
* **Ahorro energético NMPC+MAT vs. PID:** `19.15%` (promedio no ponderado) / `16.50%` (energía acumulada total).
* **Ahorro energético NMPC+MAT vs. LQR:** `9.74%` (promedio no ponderado) / `8.37%` (energía acumulada total).
* **Convergencia IPOPT:** `100%` de terminación exitosa (`Solve_Succeeded`) con un promedio de `11.7` iteraciones.
