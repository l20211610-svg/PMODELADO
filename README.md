[![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=l20211610-svg/PMODELADO)
# PMODELADO
Proyecto:Modelado

# Proyecto Académico — Modelado matemático e identificación simbólica de fermentación ácido-láctica

Repositorio académico de la asignatura **Modelado Matemático**, correspondiente a la **Maestría en Ciencias de la Ingeniería** del Tecnológico Nacional de México / Instituto Tecnológico de Tijuana. La práctica integra modelado compartimental, preprocesamiento de datos experimentales, regresión simbólica mediante *Eureqa*, estimación no lineal de parámetros (`fitnlm`), análisis cualitativo de sistemas dinámicos no lineales, análisis de consistencia dimensional, estabilidad local mediante eigenvalores y simulación numérica *in silico* en MATLAB.

El caso de estudio analiza un sistema autónomo de tres ecuaciones diferenciales ordinarias (EDO) no lineales con siete parámetros ($p_1, \dots, p_7$) para describir la dinámica temporal (en días) de un cultivo microbiano en lote (*batch*) para la producción de ácido láctico a partir de series de tiempo normalizadas y suavizadas.

* **Autor:** Ing. Ariel Isai Perez Manzano
* **Docente:** Dr. Paul Antonio Valle Trujillo
* **Departamento:** Ingeniería Eléctrica y Electrónica
* **Institución:** Tecnológico Nacional de México / Instituto Tecnológico de Tijuana
* **Asignatura:** Modelado Matemático
* **Programa:** Maestría en Ciencias de la Ingeniería

## Contenido

 1. [Resumen](#resumen)
 2. [Objetivos](#objetivos)
 3. [Descripción biológica y preparación de los datos](#descripción-biológica-y-preparación-de-los-datos)
 4. [Modelo matemático](#modelo-matemático)
 5. [Interpretación estructural de las ecuaciones](#interpretación-estructural-de-las-ecuaciones)
 6. [Análisis matemático y plausibilidad](#análisis-matemático-y-plausibilidad)
 7. [Identificación y estimación de parámetros](#identificación-y-estimación-de-parámetros)
 8. [Equilibrios simbólicos, matriz Jacobiana y estabilidad local](#equilibrios-simbólicos-matriz-jacobiana-y-estabilidad-local)
 9. [Métodos numéricos y simulación](#métodos-numéricos-y-simulación)
10. [Relación cualitativa entre el modelo y los datos](#relación-cualitativa-entre-el-modelo-y-los-datos)
11. [Flujo de trabajo computacional](#flujo-de-trabajo-computacional)
12. [Actividades y secciones del cuaderno MATLAB (`ProyectoModelado.mlx`)](#actividades-y-secciones-del-cuaderno-matlab-proyectomodeladomlx)
13. [Estructura del repositorio](#estructura-del-repositorio)
14. [Requisitos](#requisitos)
15. [Reproducibilidad](#reproducibilidad)
16. [Limitaciones y alcance del modelo](#limitaciones-y-alcance-del-modelo)
17. [Referencias](#referencias)

## Resumen

Este proyecto aborda el problema inverso de identificación y análisis de un sistema dinámico no lineal para un **bioproceso de fermentación ácido-láctica en lote (*batch*)**. A partir de series de tiempo experimentales suavizadas y normalizadas en un horizonte de $t \in [0, 26]$ días (`data_perez.csv`), el modelo fue identificado mediante **regresión simbólica** en el software *Eureqa* (programación genética) y ajustado mediante regresión no lineal (`fitnlm`), obteniendo un sistema acoplado de tres EDO con siete parámetros estimados ($p_1, \dots, p_7$) y un coeficiente de determinación ajustado $R^2_{\text{ajustada}} = 0.995$ ($\mathrm{RSS} = 0.024$, $\mathrm{AICc} = -177.818$).

Posteriormente, en el cuaderno computacional `ProyectoModelado.mlx`, se realiza el cálculo simbólico de los puntos de equilibrio y la matriz Jacobiana, se evalúa la consistencia dimensional y de signos, se demuestra la invarianza positiva del ortante $\mathbb{R}^3_{+,0}$, se analiza la estabilidad local mediante eigenvalores y se ejecuta la integración numérica mediante el método de Runge-Kutta de cuarto orden para contrastar las trayectorias simuladas con las observaciones experimentales.

**Palabras clave:** ácido láctico; ecuaciones diferenciales ordinarias; identificación de sistemas; MATLAB; modelado compartimental; regresión simbólica; sistemas dinámicos no lineales.

[Volver al contenido](#contenido)

## Objetivos

### Objetivo general

Aplicar herramientas de modelado matemático, regresión simbólica, análisis cualitativo de sistemas dinámicos y simulación computacional en MATLAB para interpretar y validar un modelo compartimental de fermentación microbiana en lote para la producción de ácido láctico.

### Objetivos específicos

* Describir bioquímicamente las variables de estado del bioproceso de cultivo discontinuo (*batch*).
* Analizar la estructura algebraica del sistema de EDO identificado mediante regresión simbólica.
* Clasificar los términos de las ecuaciones según su naturaleza mecanística, fenomenológica o hipotética.
* Verificar la consistencia dimensional, de signos y la no negatividad (invarianza positiva) de las soluciones.
* Calcular simbólica y numéricamente los puntos de equilibrio, la matriz Jacobiana y los eigenvalores para determinar la estabilidad local del sistema.
* Resolver numéricamente el sistema de EDO en MATLAB (`ProyectoModelado.mlx`) a partir de las condiciones iniciales experimentales.
* Contrastar cualitativamente las trayectorias simuladas con las series de tiempo suavizadas y normalizadas.
* Evaluar las limitaciones de identificabilidad estructural y plausibilidad biológica del modelo.

[Volver al contenido](#contenido)

## Descripción biológica y preparación de los datos

El sistema estudiado corresponde a un bioproceso de **fermentación ácido-láctica en cultivo discontinuo (*batch*)** mediado por bacterias ácido-lácticas homofermentativas (como *Lactobacillus casei* o *Lactobacillus delbrueckii*). Durante el cultivo, los microorganismos catabolizan una fuente de carbono fermentable (sustrato limitante) mediante la vía glucolítica para sostener el crecimiento celular y el mantenimiento metabólico, excretando ácido láctico al medio extracelular como metabolito primario acoplado al crecimiento (Doran, 2013; Luedeking & Piret, 1959).

Los registros originales (*Data Raw*, `data_perez.csv`) expresan las magnitudes de cada variable en sus escalas de medición originales ($x(t) \in [0.4, 4]$, $y(t) \in [0, 20]$ y $z(t) \in [0, 10]$) a lo largo de $t \in [0, 26]$ días ($14$ muestreos temporales cada $2$ días, $n = 42$ datos totales).

* **Figura 1 (`data_raw.pdf`).** Series de tiempo originales (*Data Raw*) de $x(t)$, $y(t)$ y $z(t)$ en el horizonte $t \in [0, 26]$ días previas al preprocesamiento.

Para la identificación del modelo en *Eureqa* y el ajuste paramétrico en MATLAB, las series fueron preprocesadas mediante suavizado gaussiano (`smoothdata(..., "gaussian", 5)`) y normalización respecto a su valor máximo (*Data Smooth & Normalize*), acotando las variables al rango adimensional $[0, 1]$.

* **Figura 2 (`data_smoothnorm.pdf`).** Series de tiempo preprocesadas (*Data Smooth & Normalize*) empleadas para la estimación de parámetros mediante regresión simbólica y ajuste no lineal.

| Variable | Descripción bioquímica | Rango crudo | Rango normalizado |
| :--- | :--- | :---: | :---: |
| $x(t)$ | **Biomasa microbiana:** densidad de masa celular en el biorreactor que experimenta fase de latencia, crecimiento exponencial y estabilización estacionaria. | $[0.4, 4]$ | $[0, 1]$ |
| $y(t)$ | **Sustrato limitante:** concentración de fuente de carbono fermentable disponible en el medio líquido, consumida progresivamente durante el cultivo. | $[0, 20]$ | $[0, 1]$ |
| $z(t)$ | **Metabolito extracelular (ácido láctico):** concentración de producto primario excretado y acumulado en el medio como resultado de la glucólisis. | $[0, 10]$ | $[0, 1]$ |

[Volver al contenido](#contenido)

## Modelo matemático

Conservando la estructura exacta obtenida mediante regresión simbólica en *Eureqa* (Modelo 2), el sistema autónomo de ecuaciones diferenciales ordinarias no lineales es:

$$
\begin{aligned}
\frac{dx}{dt} &= p_1 x + p_2 x y + x z y^3, \\
\frac{dy}{dt} &= p_3 x y z - p_4 y z x^2, \\
\frac{dz}{dt} &= p_5 z + p_6 x y z - p_7 y z x^2,
\end{aligned}
$$

sujeto a las condiciones iniciales experimentales normalizadas y suavizadas en $t = 0$:

$$
x(0) \approx 0.1469, \qquad y(0) \approx 1.0000, \qquad z(0) \approx 0.0562.
$$

En forma vectorial:

$$
\dot{X} = F(X; p), \qquad X = \begin{bmatrix} x & y & z \end{bmatrix}^T, \qquad p = \begin{bmatrix} p_1 & p_2 & p_3 & p_4 & p_5 & p_6 & p_7 \end{bmatrix}^T.
$$

[Volver al contenido](#contenido)

## Interpretación estructural de las ecuaciones

* **Biomasa microbiana ($\dot{x}$):** Factorizable como $x(p_1 + p_2 y + z y^3)$. El término bilineal $+p_2 x y$ modela **mecanísticamente** (bajo cinética de acción de masas) la proliferación celular impulsada por el sustrato disponible; el término lineal $+p_1 x$ es **fenomenológico** y actúa como tasa basal de arranque; mientras que el término de quinto orden $+x z y^3$ posee carácter **fenomenológico / hipotético**, capturando la aceleración sigmoidal intermedia cuando coexisten sustrato y metabolito.
* **Sustrato limitante ($\dot{y}$):** Factorizable como $y z x (p_3 - p_4 x)$. Esta ecuación es enteramente **fenomenológica**. Con los signos estimados ($p_3 = -1.3903 < 0$ y $p_4 = -1.0187 < 0$), el término $p_3 x y z$ ($-1.3903\,x y z$) gobierna el agotamiento del sustrato proporcional a la biomasa, mientras que $-p_4 y z x^2$ ($+1.0187\,y z x^2$) opera como compensación cuadrática en $x$ que ajusta la curvatura de caída de $y(t)$ sin recurrir a términos saturables de Monod.
* **Metabolito extracelular ($\dot{z}$):** Factorizable como $z(p_5 + p_6 x y - p_7 y x^2)$. Tiene naturaleza **fenomenológica e hipotética**: $+p_5 z$ sostiene una acumulación basal de bajo orden, $+p_6 x y z$ modela la síntesis acoplada al consumo de sustrato y $-p_7 y z x^2$ introduce una atenuación no lineal asociada a densidades celulares elevadas.

[Volver al contenido](#contenido)

## Análisis matemático y plausibilidad

### 1. Positividad e invarianza

El significado biológico requiere soluciones no negativas. Al evaluar el campo vectorial sobre los planos frontera del ortante no negativo:

$$
\left.\frac{dx}{dt}\right|_{x=0} = 0, \qquad \left.\frac{dy}{dt}\right|_{y=0} = 0, \qquad \left.\frac{dz}{dt}\right|_{z=0} = 0.
$$

Por unicidad de soluciones de sistemas polinomiales localmente Lipschitzianos en $\mathbb{R}^3$, el dominio

$$
\mathbb{R}^3_{+,0} = \{ (x, y, z) \in \mathbb{R}^3 \mid x \ge 0,\ y \ge 0,\ z \ge 0 \}
$$

es **positivamente invariante**. Toda trayectoria que inicie en el interior $\mathbb{R}^3_{+}$ permanece estrictamente positiva en su intervalo maximal de existencia.

### 2. Consistencia dimensional y de signos

* **Consistencia dimensional:** Dado que $x, y, z$ son variables adimensionales normalizadas ($[1]$) y el tiempo $t$ se mide en días ($\mathrm{d}$), las derivadas temporales tienen unidades de $\mathrm{d}^{-1}$. Al ser cada monomio $x^a y^b z^c$ adimensional, todos los parámetros $p_i$ poseen unidades homogéneas de $\mathrm{d}^{-1}$ (asumiendo coeficiente unitario dimensional en $x z y^3$), garantizando la consistencia dimensional del sistema.
* **Inconsistencias estructurales detectadas:**
  1. *Crecimiento no acotado asintótico:* Cuando $y \to 0$, las ecuaciones se reducen a $\dot{x} \approx p_1 x$ y $\dot{z} \approx p_5 z$, lo que predice crecimiento exponencial sin límite si $p_1, p_5 > 0$.
  2. *Autocatálisis en producto:* Si $z(0) = 0$, entonces $\dot{z} = 0$ para todo $t \ge 0$, impidiendo el arranque de la síntesis de ácido láctico en medio fresco.
  3. *Ausencia de inhibición por producto en $\dot{x}$:* El término $+x z y^3$ tiene signo positivo, omitiendo la inhibición ácida sobre el crecimiento bacteriano.
  4. *Compensación positiva en $\dot{y}$:* Al estimarse $p_4 < 0$, el término $-p_4 y z x^2$ resulta positivo, lo cual es un artefacto empírico de ajuste.

[Volver al contenido](#contenido)

## Identificación y estimación de parámetros

Los parámetros del sistema fueron identificados en *Eureqa* y estimados mediante regresión no lineal (`fitnlm`) sobre las series suavizadas y normalizadas ($n = 42$, $k = 7$, $\mathrm{gl} = 35$, $t_{0.975,35} = 2.030$). Todos los parámetros resultaron estadísticamente significativos ($p < 0.05$, ningún intervalo de confianza al $95\%$ cruza por cero), alcanzando una bondad de ajuste de $R^2_{\text{ajustada}} = 0.995$, $\mathrm{RSS} = 0.024$ y $\mathrm{AICc} = -177.818$.

| Parámetro | Valor estimado | Error estándar ($\mathrm{SE}$) | $\mathrm{IC}_{95\%}$ | $p$-valor | Nombre propuesto | Unidades | Clasificación |
| :---: | :---: | :---: | :---: | :---: | :--- | :---: | :--- |
| $p_1$ | $0.019558$ | $0.0026171$ | $[0.014245,\ 0.024871]$ | $9.4639 \times 10^{-9}$ | Tasa específica basal de crecimiento | $\mathrm{d}^{-1}$ | Fenomenológica |
| $p_2$ | $0.048653$ | $0.0065224$ | $[0.035412,\ 0.061894]$ | $9.8503 \times 10^{-9}$ | Coeficiente bilineal biomasa-sustrato | $\mathrm{d}^{-1}$ | Mecanística (marginal) |
| $p_3$ | $-1.3903$ | $0.13071$ | $[-1.6556,\ -1.1249]$ | $1.6464 \times 10^{-12}$ | Coeficiente de modulación lineal-sustrato-producto | $\mathrm{d}^{-1}$ | Fenomenológica |
| $p_4$ | $-1.0187$ | $0.2177$ | $[-1.4606,\ -0.5767]$ | $4.2116 \times 10^{-5}$ | Coeficiente de compensación cuadrática en biomasa | $\mathrm{d}^{-1}$ | Fenomenológica |
| $p_5$ | $0.012261$ | $0.0046419$ | $[0.0028375,\ 0.021685]$ | $0.012258$ | Tasa específica aparente de acumulación | $\mathrm{d}^{-1}$ | Fenomenológica |
| $p_6$ | $1.1162$ | $0.068101$ | $[0.97794,\ 1.2544]$ | $5.3920 \times 10^{-18}$ | Coeficiente de síntesis acoplada de metabolito | $\mathrm{d}^{-1}$ | Hipotética / Fenomenológica |
| $p_7$ | $0.82321$ | $0.16305$ | $[0.4922,\ 1.1542]$ | $1.3843 \times 10^{-5}$ | Coeficiente de atenuación por densidad celular | $\mathrm{d}^{-1}$ | Hipotética / Fenomenológica |

[Volver al contenido](#contenido)

## Equilibrios simbólicos, matriz Jacobiana y estabilidad local

### Matriz Jacobiana simbólica

Calculada mediante diferenciación simbólica en MATLAB (`jacobian([dx, dy, dz], [x, y, z])`):

$$
J(x, y, z) = \begin{pmatrix}
p_1 + p_2 y + z y^3 & x (p_2 + 3 z y^2) & x y^3 \\
y z (p_3 - 2 p_4 x) & x z (p_3 - p_4 x) & x y (p_3 - p_4 x) \\
y z (p_6 - 2 p_7 x) & x z (p_6 - p_7 x) & p_5 + p_6 x y - p_7 y x^2
\end{pmatrix}
$$

### Puntos de equilibrio y análisis de eigenvalores

Evaluando el sistema en los tres puntos de equilibrio analíticos ($e_1, e_2, e_3$) con $p_1 = -|p_1|$ y $p_5 = -|p_5|$ para explorar la convergencia asintótica en `equilibria(par)`:

| Equilibrio | Coordenadas $(x^*, y^*, z^*)$ | $\lambda_1$ | $\lambda_2$ | $\lambda_3$ | Estabilidad local |
| :---: | :---: | :---: | :---: | :---: | :--- |
| $\text{eq}_1$ | $(0.000,\ 0.000,\ 0.000)$ | $-2.0 \times 10^{-2}$ | $-1.2 \times 10^{-2}$ | $0.0$ | No identificada (eigenvalor nulo) |
| $\text{eq}_2$ | $(1.365,\ 0.402,\ 0.000)$ | $0.0$ | $0.0$ | $-1.6 \times 10^{-2}$ | No identificada (eigenvalores nulos) |
| $\text{eq}_3$ | $(1.365,\ -1.223,\ -0.0432)$ | $-3.7 \times 10^{-1}$ | $+3.7 \times 10^{-1}$ | $+5.9 \times 10^{-4}$ | Inestable (punto silla) |

[Volver al contenido](#contenido)

## Métodos numéricos y simulación

En el cuaderno `ProyectoModelado.mlx` se implementa la integración numérica del sistema de EDO utilizando el método de Heun (Euler mejorado) para el ajuste paramétrico y el método de Runge-Kutta de cuarto orden (`odesolver('Runge-Kutta', ...)`) para el análisis de trayectorias y retrato fase 3D:

```matlab
function [dx,dy,dz] = f(x,y,z,r)
    dx = p1*x + p2*x*y + x*z*y^3;
    dy = p3*x*y*z - p4*y*z*x^2;
    dz = p5*z + p6*x*y*z - p7*y*z*x^2;
end
```

La estimación de parámetros y la comparación de ajuste (`data_norm_fit_smooth_normalize.pdf`) se ejecutan en el intervalo $t \in [0, 26]$ días:

```matlab
p0 = [0.0218826407395095; 0.0157151457359603; 1.42555199013451; ...
      1.57125009614327;   0.0222403783037799; 1.52196162017201; ...
      1.86502464910023];

mdl = fitmodel(t, x, y, z, p0, true);
par = table2array(mdl.Coefficients(:,1));
[ta, xa, ya, za] = lotkavolterra(par, t, x(1), y(1), z(1));
```

Para la exploración asintótica de trayectorias en el espacio fase $\phi(x,y,z)$ (`Equilibria.pdf`), la simulación se extiende a $t \in [0, 200]$ días con paso $\Delta t = 10^{-3}$:

```matlab
dt = 1e-3; tend = 200;
rho = zeros(round(tend/dt)+1, 1);
[E1, ~] = equilibria(par);
[t, x, y, z] = odesolver('Runge-Kutta', f0, par, rho, tend, dt);
plotCCI(t, x, y, z, E1);
```

[Volver al contenido](#contenido)

## Relación cualitativa entre el modelo y los datos

La comparación entre el campo vectorial identificado y las series discretas (*Data Smooth & Normalize*, $t \in [0, 26]$ días, `data_norm_fit_smooth_normalize.pdf`) muestra tres dinámicas acopladas:

1. **Crecimiento sigmoidal de $x(t)$:** Parte de $\approx 0.15$, presenta una aceleración pronunciada entre $t \in [6, 14]$ días y se estabiliza asintóticamente cerca de $1.0$ hacia $t = 26$ días, impulsado por el acoplamiento $+x z y^3$ mientras existe sustrato disponible.
2. **Decaimiento acelerado de $y(t)$:** Inicia en $1.0$, desciende lentamente hasta $t \approx 6$ días y cae abruptamente entre $t = 6$ y $t = 16$ días hacia $0$, estabilizándose por debajo de $0.02$ a partir de $t = 18$ días.
3. **Acumulación sigmoidal de $z(t)$:** Inicia cerca de $0.06$, crece de forma acoplada al consumo de sustrato entre $t = 8$ y $t = 18$ días y tiende hacia su meseta máxima $\approx 1.0$ en $t = 26$ días.

[Volver al contenido](#contenido)

## Flujo de trabajo computacional

```mermaid
flowchart LR
    A[Series de tiempo<br>data_perez.csv] --> B[Preprocesamiento<br>data_smoothnorm.csv]
    B --> C[Regresión simbólica<br>en Eureqa]
    C --> D[Sistema de 3 EDO<br>y parámetros p1..p7]
    D --> E[Ajuste no lineal<br>fitnlm y bioestadísticos]
    D --> F[Jacobiano simbólico<br>y equilibrios]
    E --> G[Validación de ajuste<br>R2 = 0.995]
    F --> H[Estabilidad local e<br>integración RK4]
    G --> I[Gráficas 2D/3D<br>y reporte LaTeX]
    H --> I
```

[Volver al contenido](#contenido)

## Actividades y secciones del cuaderno MATLAB (`ProyectoModelado.mlx`)

El archivo `ProyectoModelado.mlx` constituye el cuaderno computacional principal de la práctica y desarrolla las siguientes etapas:

1. **Información general:** Identificación del estudiante, número de control, asignatura y docente.
2. **Definición de datos experimentales y condiciones iniciales:** Carga (`getdata`), suavizado gaussiano y normalización de las series crudas (*Data Raw*, `data_perez.csv`) y preprocesadas (*Data Smooth & Normalize*) de $x(t)$, $y(t)$ y $z(t)$ en el intervalo $t \in [0, 26]$ días.
3. **Ajuste de parámetros y bioestadísticos:** Estimación no lineal (`fitmodel` con `fitnlm`) de los siete parámetros $p_1, \dots, p_7$, cálculo de errores estándar ($\mathrm{SE}$), márgenes de error ($\mathrm{MoE}$), intervalos de confianza al $95\%$ ($\mathrm{IC}_{95\%}$), $p$-valores y criterios de bondad de ajuste ($R^2_{\text{ajustada}}$, $\mathrm{RSS}$, $\mathrm{AICc}$).
4. **Cálculo simbólico de equilibrios y matriz Jacobiana:** Obtención analítica mediante `Symbolic Math Toolbox` (`solve`, `jacobian`, `simplify`) de los puntos de equilibrio y las derivadas parciales del sistema.
5. **Análisis de estabilidad local y simulación numérica de trayectorias:** Evaluación numérica de los eigenvalores de la matriz Jacobiana (`equilibria`), integración mediante el método de Runge-Kutta de cuarto orden (`odesolver`), visualización de las series temporales y retrato fase 3D (`plotCCI`) y exportación de figuras vectoriales en PDF.

[Volver al contenido](#contenido)

## Estructura del repositorio

```text
├── README.md                              # Documentación general del repositorio
├── ProyectoModelado.mlx                   # Cuaderno computacional principal en MATLAB
├── data_perez.csv                         # Datos experimentales crudos (Data Raw)
├── Analisis_Matematico_Biologico.tex      # Documento fuente en LaTeX con el análisis matemático y biológico
├── Analisis_Matematico_Biologico.pdf      # Reporte académico compilado
├── data_raw.pdf                           # Gráfica de las series de tiempo crudas (Data Raw)
├── data_smooth.pdf                        # Gráfica de las series suavizadas
├── data_norm.pdf                          # Gráfica de las series normalizadas
├── data_smoothnorm.pdf                  # Gráfica de las series suavizadas y normalizadas
├── data_norm_fit_smooth_normalize.pdf     # Gráfica comparativa de ajuste del Modelo 2
└── Equilibria.pdf                         # Gráfica de simulación asintótica y retrato fase 3D
```

[Volver al contenido](#contenido)

## Requisitos

Para ejecutar el cuaderno computacional y compilar el documento técnico se requiere:

* **MATLAB** (con soporte para *Live Scripts* `.mlx`, `Statistics and Machine Learning Toolbox` para `fitnlm` y `Symbolic Math Toolbox` para `syms` y `jacobian`).
* **Distribución TeX / LaTeX** (TeX Live, MiKTeX u Overleaf) con los paquetes `amsmath`, `amssymb`, `booktabs`, `tabularx`, `array`, `geometry`, `hyperref` y `babel`.

[Volver al contenido](#contenido)

## Reproducibilidad

1. Abrir `ProyectoModelado.mlx` en MATLAB o MATLAB Online asegurando que `data_perez.csv` se encuentre en el directorio de trabajo actual.
2. Ejecutar todas las secciones del cuaderno de forma secuencial para reproducir el preprocesamiento de datos, la estimación paramétrica (`fitnlm`), los bioestadísticos, el cálculo simbólico del Jacobiano, el análisis de estabilidad local y la generación de las figuras vectoriales (`.pdf`).
3. Compilar `Analisis_Matematico_Biologico.tex` utilizando `pdflatex` (o `xelatex` / `lualatex` según la configuración de fuentes) para generar el informe completo con el análisis dimensional, la tabla de parámetros y la discusión bioquímica.

[Volver al contenido](#contenido)

## Limitaciones y alcance del modelo

* **No identificabilidad estructural:** La regresión simbólica optimiza el compromiso entre complejidad algebraica y error de ajuste sobre un conjunto finito de datos (Schmidt & Lipson, 2009), sin imponer balances estequiométricos ni cinética enzimática de Monod/Luedeking-Piret.
* **Validez extrapolativa acotada:** El modelo reproduce con alta precisión el horizonte experimental $t \in [0, 26]$ días ($R^2_{\text{ajustada}} = 0.995$), pero no debe extrapolarse a condiciones iniciales sin metabolito ($z(0) = 0$) ni a tiempos largos sin términos explícitos de saturación y muerte celular.
* **Trabajo futuro:** Contrastar el modelo con datos experimentales independientes en unidades físicas ($\mathrm{g}\cdot\mathrm{L}^{-1}$), incorporar mediciones de pH y ácido no disociado, y comparar su capacidad predictiva frente a modelos mecanísticos clásicos mediante criterios AIC/BIC.

[Volver al contenido](#contenido)

## Referencias

1. P. A. Valle, *Syllabus para Biología de Sistemas y Gemelos Digitales*, Tecnológico Nacional de México / Instituto Tecnológico de Tijuana, Tijuana, B.C., México, 2026.
2. M. Schmidt y H. Lipson, «Distilling free-form natural laws from experimental data», *Science*, vol. 324, n.º 5923, pp. 81–85, 2009. https://doi.org/10.1126/science.1165893
3. J. E. Bailey y D. F. Ollis, *Biochemical Engineering Fundamentals*, 2.ª ed., McGraw-Hill, 1986.
4. P. M. Doran, *Bioprocess Engineering Principles*, 2.ª ed., Academic Press, 2013. https://doi.org/10.1016/C2009-0-22348-8
5. R. Luedeking y E. L. Piret, «A kinetic study of the lactic acid fermentation. Batch process at controlled pH», *Journal of Biochemical and Microbiological Technology and Engineering*, vol. 1, n.º 4, pp. 393–412, 1959. https://doi.org/10.1002/jbmte.390010406

[Volver al contenido](#contenido)
