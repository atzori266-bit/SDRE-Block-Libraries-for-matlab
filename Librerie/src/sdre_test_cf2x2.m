function [K, valide_sim, canonica] = sdre_test_cf2x2(A, B, Q, R, t, segno)
%SDRE_TEST_CF2X2 Parte in simulazione del blocco SDRE Test Forma Chiusa.
%   [K, valide_sim, canonica] = sdre_test_cf2x2(A, B, Q, R, t, segno)
%
%   Dimensioni FISSE: A (2 x 2), B (2 x 1), Q (2 x 2), R (1 x 1); t tempo.
%   A ogni passo calcola le 8 soluzioni P(i,j) (indice s = 4*(i-1) + j) e
%   ne verifica i requisiti (sdre_cf2x2_tutte):
%     valide_sim (8 x 1): 1 se la soluzione e' stata stabilizzante in TUTTI
%                         i passi della simulazione fin qui
%     canonica          : indice s della soluzione canonica al passo
%                         corrente (0 = nessuna)
%     K                 : guadagno della soluzione canonica, per far
%                         proseguire la simulazione. Se non c'e' una
%                         canonica K = 0 e viene dato un warning (una volta).
%
%   segno = 1 (default): K = -R^-1 B' P   ->  u =  K x
%   segno = 2          : K =  R^-1 B' P   ->  u = -K x

coder.extrinsic('warning');

if nargin < 6
    segno = 1;
end

persistent acc avvisato
if isempty(acc)
    acc = true(8, 1);
    avvisato = false;
end

[stab, canon, Kall] = sdre_cf2x2_tutte(A, B, Q, R);
acc = acc & stab;
valide_sim = acc;

canonica = 0;
for s = 8:-1:1
    if canon(s)
        canonica = s;
    end
end

if canonica > 0
    K = Kall(canonica, :);
else
    K = zeros(1, 2);
    if ~avvisato
        avvisato = true;
        warning('SDRE:test:K0', ...
            'SDRE Test: nessuna soluzione canonica a t = %g s, K = 0 (la simulazione prosegue).', t);
    end
end

if segno == 2
    K = -K;
end
end
