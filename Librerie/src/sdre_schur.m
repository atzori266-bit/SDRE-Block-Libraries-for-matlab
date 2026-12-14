function [K, t_calc] = sdre_schur(A, B, Q, R, segno, riordino)
%SDRE_SCHUR Guadagno SDRE con il metodo di Schur (Laub), frozen-time.
%   [K, t_calc] = sdre_schur(A, B, Q, R, segno, riordino)
%
%   Dimensioni generiche: A (n x n), B (n x m), Q (n x n), R (m x m).
%   Forma di Schur reale dell'Hamiltoniana H = [A, -B R^-1 B'; -Q, -A'],
%   riordinata in modo che il sottospazio stabile occupi le prime n
%   colonne di U; poi P = U21 / U11.
%
%   riordino = 1 (default): scambio di blocchi alla Bai-Demmel scritto a
%                           mano, compatibile con la generazione di codice.
%   riordino = 2          : ordschur(U, T, 'lhp') di MATLAB (chiamata
%                           extrinsic: solo simulazione, niente codegen).
%
%   segno = 1 (default): K = -R^-1 B' P   ->  u =  K x
%   segno = 2          : K =  R^-1 B' P   ->  u = -K x
%   t_calc: tempo di calcolo del blocco [s].

coder.extrinsic('ordschur');

if nargin < 5
    segno = 1;
end
if nargin < 6
    riordino = 1;
end

t0 = tic;

n = size(A, 1);
N = 2*n;

H = [ A, -(B/R)*B' ;
     -Q, -A'       ];

[U, T] = schur(H, 'real');

if riordino == 2
    US = zeros(N, N);
    US = ordschur(U, T, 'lhp');
    U = US;
else
    [U, T] = riordina_bai_demmel(U, T);
end

U11 = U(1:n,   1:n);
U21 = U(n+1:N, 1:n);

P = U21 / U11;
P = (P + P')/2;

K = R \ (B' * P);
if segno == 1
    K = -K;
end

t_calc = toc(t0);
end

% -------------------------------------------------------------------------
function [U, T] = riordina_bai_demmel(U, T)
% Bubble-sort dei blocchi diagonali (1x1 o 2x2) della forma di Schur reale:
% ogni blocco instabile seguito da un blocco stabile viene scambiato
% risolvendo l'equazione di Sylvester T11*X - X*T22 = T12.
N = size(T, 1);

coder.varsize('T11', 'T22', 'T12', 'X', [2 2]);
coder.varsize('Qs', [4 4]);
coder.varsize('Mk', [4 4]);
coder.varsize('x', [4 1]);
coder.varsize('r', [1 4]);

for it = 1:N
    cambiato = false;
    i = 1;
    while i < N
        % dimensione del blocco corrente (1x1 o 2x2)
        if T(i+1, i) ~= 0
            p = 2;
        else
            p = 1;
        end
        if i + p > N
            break;
        end
        % dimensione del blocco successivo
        j = i + p;
        if j < N && T(j+1, j) ~= 0
            q = 2;
        else
            q = 1;
        end

        % parte reale media degli autovalori dei due blocchi
        tr1 = 0;
        for k = 0:p-1
            tr1 = tr1 + T(i+k, i+k);
        end
        tr2 = 0;
        for k = 0:q-1
            tr2 = tr2 + T(j+k, j+k);
        end

        if ~(tr1/p < 0) && (tr2/q < 0)
            % blocco instabile seguito da blocco stabile: scambio
            r   = i:j+q-1;
            T11 = T(i:j-1,   i:j-1);
            T22 = T(j:j+q-1, j:j+q-1);
            T12 = T(i:j-1,   j:j+q-1);
            Mk  = kron(eye(q), T11) - kron(T22.', eye(p));
            x   = Mk \ T12(:);
            X   = reshape(x, p, q);
            [Qs, ~] = qr([-X; eye(q)]);
            T(:, r) = T(:, r) * Qs;
            T(r, :) = Qs' * T(r, :);
            U(:, r) = U(:, r) * Qs;
            T(i+q:j+q-1, i:i+q-1) = 0;
            cambiato = true;
            i = i + q;   % il blocco in posizione i ora ha dimensione q
        else
            i = i + p;
        end
    end
    if ~cambiato
        break;
    end
end
end
