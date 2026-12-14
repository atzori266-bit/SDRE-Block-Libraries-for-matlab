function [K, t_calc] = sdre_icare(A, B, Q, R, segno)
%SDRE_ICARE Guadagno SDRE risolvendo la CARE con icare (Control System Toolbox).
%   [K, t_calc] = sdre_icare(A, B, Q, R, segno)
%
%   Dimensioni generiche: A (n x n), B (n x m), Q (n x n), R (m x m).
%   icare viene chiamata come funzione extrinsic: il blocco funziona in
%   simulazione ma non supporta la generazione di codice.
%
%   segno = 1 (default): K = -R^-1 B' P   ->  u =  K x
%   segno = 2          : K =  R^-1 B' P   ->  u = -K x
%   t_calc: tempo di calcolo del blocco [s].

coder.extrinsic('icare');

if nargin < 5
    segno = 1;
end

t0 = tic;

n = size(A, 1);
m = size(B, 2);

% Pre-allocazione necessaria per gli output di una chiamata extrinsic
P  = zeros(n, n);
Kc = zeros(m, n);

% icare restituisce Kc = R^-1 B' P (convenzione u = -Kc x)
[P, Kc] = icare(A, B, Q, R);

K = Kc;
if segno == 1
    K = -K;
end

t_calc = toc(t0);
end
