
clear; clc;

% --- 1. DATOS DEL ENUNCIADO ---
V = [1, 1.25, 1.5, 1.75, 2, 2.25, 2.5, 2.75, 3, 3.25, 3.5, 3.75, 4];
P = [300.2, 242.1, 201.5, 169.8, 151, 134.3, 120.8, 107.9, 99.1, 93.4, 86.2, 79.5, 75.1];

h = 0.25;       % Tamaño del paso (subintervalo)
n = 12;         % Número de subintervalos
a = 1;          % Límite inferior (V_mín)
b = 4;          % Límite superior (V_máx)

% --- 2. MÉTODO DEL TRAPECIO COMPUESTO (desde cero) ---
I_trap = (h / 2) * (P(1) + 2 * sum(P(2:end-1)) + P(end));

% --- 3. MÉTODO DE SIMPSON 1/3 COMPUESTO (desde cero) ---
% Suma de nodos impares (multiplicados por 4) y pares (multiplicados por 2) en índices de MATLAB
I_simp13 = (h / 3) * (P(1) + 4 * sum(P(2:2:end-1)) + 2 * sum(P(3:2:end-2)) + P(end));

% --- 4. MÉTODO DE SIMPSON 3/8 COMPUESTO (desde cero) ---
pesos_38 = ones(1, length(P));
for i = 2:12
    if mod(i-1, 3) == 0
        pesos_38(i) = 2; % Fronteras entre bloques de 3
    else
        pesos_38(i) = 3; % Nodos internos de cada bloque
    end
end
I_simp38 = (3 * h / 8) * sum(pesos_38 .* P);

% --- 5. CUADRATURA DE GAUSS-LEGENDRE (m = 3 puntos) ---
% Interpolación por Spline Cúbico para generar la función continua P(V)
pp = spline(V, P); 

% Nodos (t) y pesos (w) de Gauss-Legendre estándar para m = 3 en el intervalo [-1, 1]
t = [-sqrt(0.6), 0, sqrt(0.6)];
w = [5/9, 8/9, 5/9];

% Cambio de variable lineal para transformar t de [-1, 1] a V en [a, b]
V_t = ((b - a) / 2) * t + (a + b) / 2;

% Evaluación de los puntos usando el Spline interpolado
P_t = ppval(pp, V_t);

% Cálculo de la integral por Gauss-Legendre
I_gl = ((b - a) / 2) * sum(w .* P_t);

% --- 6. VALOR DE REFERENCIA Y ERRORES RELATIVOS ---
% Integramos numéricamente de forma exacta el spline cúbico continuo
I_ref = integral(@(v) ppval(pp, v), a, b);

% Cálculo de errores relativos porcentuales (%)
err_trap   = abs((I_ref - I_trap) / I_ref) * 100;
err_simp13 = abs((I_ref - I_simp13) / I_ref) * 100;
err_simp38 = abs((I_ref - I_simp38) / I_ref) * 100;
err_gl     = abs((I_ref - I_gl) / I_ref) * 100;

fprintf('\n');
fprintf('MÉTODO          | VALOR APROXIMADO | ERROR RELATIVO %%\n');
fprintf('-----------------------------------------------------\n');
fprintf('Trapecio        | %16.4f | %15.4f%%\n', I_trap, err_trap);
fprintf('Simpson 1/3     | %16.4f | %15.4f%%\n', I_simp13, err_simp13);
fprintf('Simpson 3/8     | %16.4f | %15.4f%%\n', I_simp38, err_simp38);
fprintf('Gauss-Legendre  | %16.4f | %15.4f%%\n', I_gl, err_gl);
fprintf('\n');