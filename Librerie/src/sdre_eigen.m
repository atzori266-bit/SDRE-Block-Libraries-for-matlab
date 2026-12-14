function [K, t_calc] = sdre_eigen(A, B, Q, R, segno)
%SDRE_EIGEN Guadagno SDRE con il metodo degli autovettori dell'Hamiltoniana.
%   [K, t_calc] = sdre_eigen(A, B, Q, R, segno)
%
%   Dimensioni generiche: A (n x n), B (n x m), Q (n x n), R (m x m).
%   Si costruisce l'Hamiltoniana H = [A, -B R^-1 B'; -Q, -A'], se ne
%   calcolano gli autovettori passando dalla forma di Schur (piu' robusto
%   di eig(H) diretto), si selezionano gli n autovettori stabili
%   X = [X1; X2] e si ottiene P = X2 / X1.
%
%   segno = 1 (default): K = -R^-1 B' P   ->  u =  K x
%   segno = 2          : K =  R^-1 B' P   ->  u = -K x
%   t_calc: tempo di calcolo del blocco [s].

if nargin < 5
    segno = 1;
end

t0 = tic;

n = size(A, 1);

H = [ A, -(B/R)*B' ;
     -Q, -A'       ];

[U, TS] = schur(H);

% Autovettori calcolati sulla forma di Schur e riportati nello spazio di H
[V, L] = eig(TS);
W = U * V;

lambda = diag(L);
chiave = zeros(1, 2*n);
for k = 1:2*n
    % Classificazione netta: evita salti numerici in simulazione
    if real(lambda(k)) < 0
        chiave(k) = -1;
    elseif real(lambda(k)) > 0
        chiave(k) = 1;
    else
        chiave(k) = 0;
    end
end

% 'descend' porta gli autovalori stabili (-1) nelle ultime n posizioni
[~, idx] = sort(chiave, 'descend');
W = W(:, idx);

X1 = W(1:n,     n+1:2*n);
X2 = W(n+1:2*n, n+1:2*n);

P = real(X2 / X1);

K = R \ (B' * P);
if segno == 1
    K = -K;
end

t_calc = toc(t0);
end
