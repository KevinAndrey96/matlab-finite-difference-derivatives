# Derivadas numéricas por diferencias finitas en MATLAB y GNU Octave

[![CI](https://github.com/KevinAndrey96/matlab-finite-difference-derivatives/actions/workflows/ci.yml/badge.svg)](https://github.com/KevinAndrey96/matlab-finite-difference-derivatives/actions/workflows/ci.yml)
![MATLAB](https://img.shields.io/badge/MATLAB-R2026a-0076A8)
![GNU Octave](https://img.shields.io/badge/GNU%20Octave-11-0790C0)
[![Licencia: MIT](https://img.shields.io/badge/licencia-MIT-yellow.svg)](LICENSE)

Funciones para aproximar derivadas de cualquier orden en MATLAB y GNU Octave con **diferencias finitas centradas, progresivas o regresivas** de la precisión que se pida. Los coeficientes se deducen del sistema de Taylor para cualquier plantilla de puntos, el **paso óptimo** se calcula equilibrando el error de truncamiento y el de redondeo, y un **estudio del paso** muestra en números esa compensación. Sin toolboxes, probado en Octave 11 y en MATLAB en cada cambio.

## Contenido

- [Fundamento matemático](#fundamento-matemático)
- [Uso](#uso)
- [Resultados](#resultados)
- [Estructura](#estructura)
- [Pruebas y calidad](#pruebas-y-calidad)
- [Historia del proyecto](#historia-del-proyecto)

## Fundamento matemático

Una fórmula de diferencias finitas aproxima la derivada de orden $d$ con una combinación de evaluaciones en una plantilla de desplazamientos $s_j$:

$$
f^{(d)}(x) \approx \frac{1}{h^d}\sum_j w_j\, f(x + s_j h).
$$

Al expandir cada $f(x + s_j h)$ en serie de Taylor y exigir que se anulen todos los términos salvo el de orden $d$, los pesos resultan de un sistema de Vandermonde:

$$
\sum_j w_j\,\frac{s_j^k}{k!} = \begin{cases} 1 & k = d \\ 0 & k \ne d \end{cases}, \qquad k = 0, \dots, n - 1.
$$

Con la plantilla $\{-2, -1, 0, 1, 2\}$ y $d = 4$ se obtiene la fórmula clásica

$$
f^{(4)}(x) \approx \frac{f(x + 2h) - 4f(x + h) + 6f(x) - 4f(x - h) + f(x - 2h)}{h^4} + O(h^2).
$$

**Elección del paso.** El error total combina el truncamiento, que decrece como $C_1 h^p$, y el redondeo de punto flotante, que crece como $C_2\,\varepsilon / h^d$ por la cancelación al restar valores casi iguales. El mínimo está en

$$
h^\ast \propto \varepsilon^{1/(d + p)} \max(1, |x|),
$$

donde $\varepsilon \approx 2.2 \times 10^{-16}$ es el épsilon de máquina. Escalar con $|x|$ es clave: un paso fijo pierde precisión lejos del origen.

## Uso

```matlab
addpath('src');

% Cuarta derivada centrada con paso óptimo automático
[d4, h] = finite_difference(@(x) x.^5.7, 24, 4);

% Primera derivada progresiva (útil en el borde de un dominio)
d1 = finite_difference(@sqrt, 1, 1, struct('scheme', 'forward'));

% Fórmula centrada de cuarto orden con paso fijo
d1 = finite_difference(@sin, 1, 1, struct('accuracy', 4, 'step', 0.1));

% Pesos para cualquier plantilla, incluso no uniforme
w = finite_difference_weights(-2:2, 4)      % [1 -4 6 -4 1]
w = finite_difference_weights([-1 0 2], 1)

% Error para varios pasos
estudio = step_study(@exp, 1, 2, exp(1), logspace(-1, -7, 7));
```

| Función | Descripción |
| :--- | :--- |
| `finite_difference(f, x, orden, opciones)` | Derivada de orden `orden`. Opciones: `scheme` (`central`, `forward`, `backward`), `accuracy` (orden del truncamiento, `2` por defecto) y `step`. Devuelve también el paso usado. |
| `finite_difference_weights(offsets, orden)` | Coeficientes de la fórmula para una plantilla arbitraria. |
| `optimal_step(orden, precision, x)` | Paso que equilibra truncamiento y redondeo. |
| `step_study(f, x, orden, exacta, pasos)` | Aproximación y errores para cada paso. |

## Resultados

`examples/fourth_derivative_demo.m` reproduce el ejercicio original: la cuarta derivada de $f(x) = x^{5.7}$ en $x = 24$, cuyo valor exacto es $5.7 \cdot 4.7 \cdot 3.7 \cdot 2.7 \cdot 24^{1.7} \approx 59415.1657$.

```text
         h           approximation     abs error     rel error
         1        59435.6251002550     2.046e+01     3.443e-04
       0.3        59417.0069768105     1.841e+00     3.099e-05
       0.1        59415.3708219528     2.051e-01     3.452e-06
     0.059        59415.2382990631     7.259e-02     1.222e-06
      0.03        59415.1608737899     4.840e-03     8.146e-08
    0.0083        59408.9434703751     6.222e+00     1.047e-04
     0.003        59788.6097284011     3.734e+02     6.285e-03
     0.001       134110.4507446289     7.470e+04     1.257e+00

Default step h = eps^(1/6) * |x| = 0.05906 gives 59415.2406231526 (rel error 1.26e-06)
Fourth-order formula, h = 0.2652, gives 59415.1657194914 (rel error 9.78e-11)
```

La tabla muestra la curva en V: con pasos grandes domina el truncamiento y con pasos pequeños el redondeo. El paso de $8.27 \times 10^{-3}$ del ejercicio original, calculado sin escalar por $|x|$, cae en la zona de redondeo y pierde dos cifras frente al paso escalado. La fórmula de cuarto orden llega a diez cifras correctas.

```bash
octave-cli examples/fourth_derivative_demo.m
matlab -batch "run('examples/fourth_derivative_demo.m')"
```

## Estructura

```text
src/
  finite_difference.m          derivada de cualquier orden y esquema
  finite_difference_weights.m  coeficientes por el sistema de Taylor
  optimal_step.m               paso que minimiza el error total
  step_study.m                 error para una lista de pasos
examples/
  fourth_derivative_demo.m     ejercicio original con x^5.7 en x = 24
tests/
  run_tests.m                  ejecutor compatible con MATLAB y Octave
  test_*.m                     suites de pruebas
```

## Pruebas y calidad

```bash
octave-cli --eval "cd tests; run_tests"
matlab -batch "cd tests; run_tests"
```

12 pruebas verifican los coeficientes de las plantillas clásicas centradas y laterales, plantillas no uniformes, exactitud en polinomios, el orden de truncamiento observado, los esquemas laterales, la ventaja de la fórmula de cuarto orden, la escala del paso y la validación de entradas. El pipeline de GitHub Actions ejecuta MISS_HIT (`mh_style`, `mh_lint`, `mh_metric`), las pruebas en el contenedor oficial de GNU Octave 11 y las mismas pruebas en MATLAB con las acciones de MathWorks.

## Historia del proyecto

El repositorio nació en 2020 como un script de clase que intentaba calcular la cuarta derivada de $x^{5.7}$ en 24. La fórmula original sumaba $h$ al valor $f(x)$ en lugar de evaluar $f(x + h)$, por lo que los términos se cancelaban y el resultado era siempre cero salvo el ruido de redondeo. En 2026 se reescribió como una librería general con deducción de coeficientes, esquemas laterales, paso óptimo escalado, pruebas automatizadas y CI en MATLAB y Octave. El código original se conserva en el tag [`v0.1-matlab-coursework-2020`](https://github.com/KevinAndrey96/matlab-finite-difference-derivatives/tree/v0.1-matlab-coursework-2020).

## Autor

**Kevin Andrey Herrera Silva** · [GitHub](https://github.com/KevinAndrey96)

## Licencia

Distribuido bajo la [licencia MIT](LICENSE).
