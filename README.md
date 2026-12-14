# Las Copas de Champagne · Simulador del Tablero de Galton

Simulación Monte Carlo, análisis estadístico de normalidad y simulador físico interactivo en navegador para el modelo del **Tablero de Galton** (*"Las copas de champagne"*), desarrollado originalmente para **Modelado, Simulación y Teoría de la Decisión (MSTD · UNLu)**.

[![Demo en Vivo](https://img.shields.io/badge/Demo%20en%20Vivo-GitHub%20Pages-e5c158?style=for-the-badge&logo=githubpages&logoColor=14161d)](https://baisa54.github.io/Simulacion_Champagne/)
[![CI Tests](https://github.com/Baisa54/Simulacion_Champagne/actions/workflows/ci.yml/badge.svg)](https://github.com/Baisa54/Simulacion_Champagne/actions/workflows/ci.yml)
[![Deploy Pages](https://github.com/Baisa54/Simulacion_Champagne/actions/workflows/deploy-pages.yml/badge.svg)](https://github.com/Baisa54/Simulacion_Champagne/actions/workflows/deploy-pages.yml)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![Licencia MIT](https://img.shields.io/badge/Licencia-MIT-green.svg)](LICENSE)

---

## Demo interactiva en vivo

Probá el simulador directamente en el navegador, sin instalar nada y con animación en tiempo real:

**[https://baisa54.github.io/Simulacion_Champagne/](https://baisa54.github.io/Simulacion_Champagne/)**

Adentro podés lanzar bolas en vivo (de a 1 en cámara lenta o hasta 5.000), cambiar la cantidad de renglones (`X = 3..15`), hacer clic sobre los triángulos del 4.º renglón para simular un desvío `70/30` o correr 1.000 réplicas Monte Carlo al instante.

---

## Resultados principales

Cada experimento lanza **N = 100 bolas** y se repite **R = 1.000 veces** mediante simulación Monte Carlo ($\alpha = 0,05$), contrastado contra las probabilidades exactas por programación dinámica.

### Etapa 1 · Mínimo de renglones para normalidad (`X_mín = 10`)

- **Resultado:** con **10 renglones (11 copas)** la distribución binomial $\text{Bin}(X, 0.5)$ alcanza una Normal $\mathcal{N}(5.0, 2.50)$ aceptable bajo los cuatro criterios juntos:
  - Regla de De Moivre-Laplace ($X \cdot p = 5.0 \ge 5$) y curtosis acotada ($|\gamma_2| \le 0.20$).
  - Al menos 6 clases válidas tras agrupar colas con la **regla de Cochran** ($E_i \ge 5$).
  - Aceptación $\ge 90\%$ en el test **$\chi^2$ contra Normal discretizada** (**95,0%**, $p_{\text{med}} = 0.515$) y en **D'Agostino-Pearson $K^2$** (**96,4%**).
- **Por qué falla Shapiro-Wilk crudo:** al caer 100 bolas en pocos valores enteros (`0..X`), más del 85% son empates exactos y el test rechaza casi el 100% de las muestras (`0,0%` hasta `X = 11`).

![Comparación de columnas Etapa 1](assets/charts/etapa1_comparacion_columnas.webp)

### Etapa 2 · Triángulo defectuoso (`70%` izq. / `30%` der.) en el 4.º renglón

- **Peso del tráfico nodal:** tras 3 renglones sanos, los dos triángulos centrales reciben el **37,5%** de las bolas cada uno, el **triple** que los extremos (**12,5%**), por lo que triplican el corrimiento de la media ($\Delta\mu = -0.075$ vs. $-0.025$).
- **Efecto sobre la dispersión:** una falla en la mitad izquierda (`Pos 0`, `Pos 1`) empuja bolas hacia la cola izquierda y **aumenta** el desvío estándar ($s \approx 1.600$); una falla en la mitad derecha (`Pos 2`, `Pos 3`) las devuelve al centro y **reduce** la dispersión ($s \approx 1.554$).
- **Detectabilidad:** con una sola tirada de 100 bolas, el sesgo máximo representa apenas el 4,7% de $\sigma$, por lo que queda tapado por el ruido muestral (rechazo $\chi^2$ entre `4,1%` y `6,6%`).

![Análisis de tráfico e impacto Etapa 2](assets/charts/etapa2_analisis_trafico_e_impacto.webp)

---

## Stack técnico y estructura del proyecto

| Componente | Tecnología | Descripción |
|---|---|---|
| Simulador web | HTML5 Canvas, CSS3, JavaScript | Motor físico en vivo, cálculos estadísticos y gráficos interactivos |
| Motor numérico | Python, NumPy, SciPy, Pandas | Simulación Monte Carlo vectorizada, programación dinámica y tests |
| Visualización | Matplotlib, Seaborn, Pillow | Gráficos de alta resolución (`output/*.png`) y optimización WebP (`assets/charts/`) |
| Testing & CI/CD | Pytest, GitHub Actions, GitHub Pages | Tests automáticos y despliegue estático gratuito |

```text
Simulacion_Champagne/
├── index.html                        # Simulador interactivo principal (GitHub Pages)
├── demo.py                           # Lanzador local del simulador en el navegador
├── main.py                           # Simulación completa (Etapas 1 y 2) + exportación CSV/PNG
├── assets/charts/                    # Gráficos optimizados en WebP para la web
├── output/                           # Gráficos PNG (300 DPI) y tablas CSV originales
├── src/
│   ├── simulator.py                  # Motor Monte Carlo y distribución exacta
│   ├── statistics.py                 # Normal discretizada, Chi² (Cochran), K² y Shapiro-Wilk
│   └── visualization.py              # Generación de figuras comparativas
├── tests/test_galton.py              # Suite de 7 pruebas unitarias
├── INFORME_TECNICO.md                # Informe completo en Markdown
└── Informe_TP_Copas_de_Champagne.docx # Informe académico en Word
```

---

## Ejecución local

- **Solo simulador visual (sin instalar nada):** abrí [index.html](index.html) en cualquier navegador o visitá la [demo en vivo](https://baisa54.github.io/Simulacion_Champagne/).
- **Simulación completa y pruebas en Python:**
  ```powershell
  pip install -r requirements.txt
  py main.py          # Ejecuta Etapas 1 y 2, imprime tablas y regenera output/
  py demo.py          # Abre el simulador web local
  py -m pytest -v     # Corre las pruebas unitarias
  ```

---

## Documentación académica

- Informe completo en Markdown: [INFORME_TECNICO.md](INFORME_TECNICO.md)
- Documento formateado en Word: [Informe_TP_Copas_de_Champagne.docx](Informe_TP_Copas_de_Champagne.docx)
- Versión académica original preservada: release [`v1.0.0-mstd`](https://github.com/Baisa54/Simulacion_Champagne/releases/tag/v1.0.0-mstd)
