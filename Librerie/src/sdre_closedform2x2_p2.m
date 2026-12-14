function [K, t_calc] = sdre_closedform2x2_p2(A, B, Q, R, segno)
%SDRE_CLOSEDFORM2X2_P2 Guadagno SDRE in forma chiusa 2x2, soluzione P2 = P(1,2).
%   [K, t_calc] = sdre_closedform2x2_p2(A, B, Q, R, segno)
%
%   Dimensioni FISSE: A (2 x 2), B (2 x 1), Q (2 x 2), R (1 x 1).
%   P(1,2): p21 = (a12*r11 + c3)/b11^2, p22 = -c13/4 + SR1/2 - SR2/2.
%   Prima dell'uso verificare con il blocco SDRE Test Forma Chiusa che
%   P(1,2) sia stabilizzante sull'insieme di lavoro.
%
%   segno = 1 (default): K = -R^-1 B' P   ->  u =  K x
%   segno = 2          : K =  R^-1 B' P   ->  u = -K x
%   t_calc: tempo di calcolo del blocco [s].

if nargin < 5
    segno = 1;
end

t0 = tic;

P = real(sdre_cf2x2_core(A, B, Q, R, 1, 2));

K = (1/R(1,1)) * B' * P;
if segno == 1
    K = -K;
end

t_calc = toc(t0);
end
