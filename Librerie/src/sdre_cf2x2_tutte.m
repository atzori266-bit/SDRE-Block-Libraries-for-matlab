function [stab, canon, Kall] = sdre_cf2x2_tutte(A, B, Q, R)
%SDRE_CF2X2_TUTTE Le 8 soluzioni in forma chiusa P(i,j) e i loro requisiti, in un punto.
%   [stab, canon, Kall] = sdre_cf2x2_tutte(A, B, Q, R)
%
%   Indice s = 4*(i-1) + j:  s = 1..4 -> P(1,1)..P(1,4),  s = 5..8 -> P(2,1)..P(2,4)
%   stab  (8 x 1 logico): P(i,j) stabilizzante secondo le assunzioni
%   canon (8 x 1 logico): P(i,j) e' anche la soluzione canonica della CARE
%   Kall  (8 x 2): guadagno K = -R^-1 B' real(P(i,j)) (convenzione u = K x)

stab  = false(8, 1);
canon = false(8, 1);
Kall  = zeros(8, 2);
cc = sdre_cf2x2_coeff(A, B, Q, R);   % coefficienti comuni, calcolati una volta
for i = 1:2
    for j = 1:4
        s = 4*(i-1) + j;
        [P, cf] = sdre_cf2x2_core(A, B, Q, R, i, j, cc);
        [st, ca] = sdre_cf2x2_valida(A, B, Q, R, P, cf);
        stab(s)  = st;
        canon(s) = ca;
        Kall(s, :) = -(1/R(1,1)) * B' * real(P);
    end
end
end
