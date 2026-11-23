# Aproximación Numérica de Derivadas de Orden Superior en MATLAB y GNU Octave

[![MATLAB](https://img.shields.io/badge/Language-MATLAB%20%2F%20GNU%20Octave-blue.svg)](https://www.mathworks.com/products/matlab.html)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

Implementación didáctica y cálculo numérico de derivadas de orden superior mediante el esquema de **diferencias finitas centradas** en MATLAB y GNU Octave. Este repositorio aborda la aproximación computacional de la cuarta derivada ($f^{(4)}(x)$) para funciones continuas y el análisis del balance óptimo del tamaño de paso ($h$) para mitigar errores de truncamiento y redondeo de punto flotante.

---

## 📐 Fundamento Teórico y Matemático

En el cálculo numérico, las derivadas no siempre pueden obtenerse de manera simbólica o cerrada (por ejemplo, al trabajar con conjuntos de datos experimentales o modelos complejos). La diferenciación por diferencias finitas se fundamenta en el desarrollo en serie de Taylor alrededor del punto $x$:

$$f(x+h) = f(x) + h f'(x) + \frac{h^2}{2!} f''(x) + \frac{h^3}{3!} f'''(x) + \frac{h^4}{4!} f^{(4)}(x) + O(h^5)$$
$$f(x-h) = f(x) - h f'(x) + \frac{h^2}{2!} f''(x) - \frac{h^3}{3!} f'''(x) + \frac{h^4}{4!} f^{(4)}(x) - O(h^5)$$

Combinando expansiones simétricas para $x \pm h$ y $x \pm 2h$, se deduce la fórmula de diferencias finitas centradas para la **cuarta derivada**:

$$f^{(4)}(x) \approx \frac{f(x + 2h) - 4f(x + h) + 6f(x) - 4f(x - h) + f(x - 2h)}{h^4}$$

### Selección del Paso Óptimo ($h$)

El error total en diferenciación numérica se compone de:
1. **Error de truncamiento ($E_{trunc}$)**: Disminuye a medida que $h \to 0$ con orden $O(h^2)$.
2. **Error de redondeo de máquina ($E_{round}$)**: Crece rápidamente cuando $h \to 0$ debido a la cancelación catastrófica (pérdida de dígitos significativos al restar números casi idénticos).

Para minimizar el error total, el paso óptimo se estima teóricamente en función de la precisión de la máquina ($\epsilon \approx 10^{-15}$ en punto flotante de doble precisión IEEE 754), el orden de la derivada $d = 4$ y el orden del error $o = 2$:

$$h_{opt} \approx 2 \cdot \left(\frac{\epsilon}{1}\right)^{\frac{1}{d+o}} \approx 8.27 \times 10^{-3}$$

---

## 📂 Estructura del Proyecto

```text
derivada-matlab/
└── derivada.m       # Script principal de evaluación con constantes y cálculo numérico
```

---

## 🚀 Requisitos y Ejecución

### Prerrequisitos

- **MATLAB** (R2016a o superior) o **GNU Octave** (4.0 o superior, disponible en Linux, macOS y Windows).

### Ejecución en GNU Octave (Terminal)

```bash
# Instalar GNU Octave en macOS (Homebrew)
brew install octave

# Instalar GNU Octave en Ubuntu/Debian
sudo apt-get install octave

# Ejecutar el script
octave --no-gui derivada.m
```

### Ejecución en MATLAB

1. Abre MATLAB y navega hasta el directorio del repositorio.
2. Abre el archivo `derivada.m`.
3. Presiona **Run** o escribe `derivada` en la ventana de comandos (`Command Window`).

---

## 💻 Código de Referencia

El script evalúa la función potencial $f(x) = x^{5.7}$ evaluada en $C = 24$, aplicando el paso óptimo $h = 8.27 \times 10^{-3}$:

```matlab
C = 24;
fx = C^5.7;

E = 10E-15; % Error de maquina (precision de punto flotante)
o = 2;       % Orden del error de truncamiento
d = 4;       % Orden de la derivada requerida

h = 8.27E-3; % Paso optimo calculado

y = fx;
der = (y + (h*2)) - (4*(y + h)) + (6*y) - 4*(y - h) + (y - (2*h));
```

---

## 📄 Licencia

Distribuido bajo la Licencia MIT. Consulta el archivo `LICENSE` para más información.
