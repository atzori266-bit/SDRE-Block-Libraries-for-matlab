function test_sdre_functions()
%TEST_SDRE_FUNCTIONS Confronta i metodi SDRE (funzioni .m) con icare.
%   Pendolo 2x2 su una griglia di theta + sistemi casuali n x n (n = 3..6).

root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root, 'src'));

tol = 1e-6;
nErr = 0;

% ---------------- Pendolo 2x2 -------------------------------------------
[Q, R] = deal(diag([10 100]), 1.222);
thetas = linspace(-1.2, 1.2, 25);
maxErr = zeros(1, 5);
for th = thetas
    [A, B] = pendolo(th);
    [~, Kc] = icare(A, B, Q, R);
    Kref = -Kc;
    K = { sdre_eigen(A, B, Q, R), ...
          sdre_schur(A, B, Q, R, 1, 1), ...
          sdre_schur(A, B, Q, R, 1, 2), ...
          sdre_icare(A, B, Q, R), ...
          sdre_closedform2x2_p1(A, B, Q, R) };
    for k = 1:numel(K)
        maxErr(k) = max(maxErr(k), norm(K{k} - Kref) / norm(Kref));
    end
end
nomi = {'eigen', 'schur (Bai-Demmel)', 'schur (ordschur)', 'icare', 'closed form P1'};
fprintf('\nPendolo 2x2, errore relativo max vs icare su %d angoli:\n', numel(thetas));
for k = 1:numel(nomi)
    ok = maxErr(k) < tol;
    nErr = nErr + ~ok;
    fprintf('  %-20s %.2e  %s\n', nomi{k}, maxErr(k), esito(ok));
end

% P2 (soluzione spuria): stesso K della funzione originale closed_form2_K.m
progetto = fileparts(root);
if exist(fullfile(progetto, 'closed_form2_K.m'), 'file')
    addpath(progetto);
    e2 = 0;
    for th = thetas
        [A, B] = pendolo(th);
        Kold = closed_form2_K(R, Q, B, A);
        e2 = max(e2, norm(sdre_closedform2x2_p2(A, B, Q, R) - Kold) / norm(Kold));
    end
    ok = e2 < 1e-12;
    nErr = nErr + ~ok;
    fprintf('  %-20s %.2e  %s  (vs closed_form2_K.m originale)\n', 'closed form P2', e2, esito(ok));
end

% Le 8 soluzioni in un punto: P(1,1) canonica (= icare), P(1,2) spuria stabilizzante
[A, B] = pendolo(0.3);
[stab, canon, Kall] = sdre_cf2x2_tutte(A, B, Q, R);
[~, Kc] = icare(A, B, Q, R);
ok = stab(1) && canon(1) && stab(2) && ~canon(2) && sum(canon) == 1 && ...
     norm(Kall(1, :) + Kc) / norm(Kc) < tol && ...
     norm(Kall(2, :) - sdre_closedform2x2_p2(A, B, Q, R)) < 1e-12;
nErr = nErr + ~ok;
fprintf('  8 soluzioni a theta=0.3: stabilizzanti [%s], canonica [%s]  %s\n', ...
    num2str(stab.'), num2str(canon.'), esito(ok));

% Test analitico su theta in [0, pi] (senza grafico ne' warning)
Af = @(th) [-0.26043, 23.98899*sin(th)/th; 1, 0];
Bf = @(th) [2.44623*cos(th); 0];
wc = warning('off', 'SDRE:test:canonica');
wi = warning('off', 'SDRE:test:puntiIsolati');
rep = sdre_test_matematico(Af, Bf, Q, R, {[0, pi]}, 0.95, false);
% P(1,1) e P(1,2): [0, pi/2) U (pi/2, pi] esatto, 100%, pi/2 punto isolato escluso
ok = isequal(rep.valide, [true true false(1, 6)]) && ...
     all(isAlways(rep.intervalli{1} == sym([0, pi/2; pi/2, pi])), 'all') && ...
     isequal(rep.intervalli{2}, rep.intervalli{1}) && ...
     isequal(rep.chiusi{1}, [true false; false true]) && ...
     strcmp(rep.insieme{1}, '[0, pi/2) U (pi/2, pi]') && ...
     strcmp(rep.insieme_gradi{1}, '[0, 90) U (90, 180]') && ...
     all(rep.percentuale(1:2) == 1) && all(rep.percentuale(3:8) == 0) && ...
     isAlways(rep.isolati{1} == sym(pi)/2) && all(rep.punti_esatti) && ...
     strcmp(rep.condizioni(strcmp({rep.condizioni.nome}, 'c18')).segno, '= 0 identicamente') && ...
     strcmp(rep.canonica{1}, '[0, pi/2) U (pi/2, pi]');
nErr = nErr + ~ok;
fprintf('  test analitico pendolo: P(1,1), P(1,2) in %s, %.4f%%  %s\n', ...
    rep.insieme{1}, 100*rep.percentuale(1), esito(ok));

% Esempio del paper (sezione IV, eq. (17)): Q = diag([10 10]), R = 0.01, x2 in [-100, 100].
% c17, c19, delta come a pag. 4 del paper; P(1,1) e P(1,2) (= P1,3 della (14)) valide ovunque
x2 = sym('x2', 'real');
Ap = @(x2) [-0.25, 4.9*sin(x2)/x2; 1, 0];
Bp = @(x2) [0.25; 0];
repp = sdre_test_matematico(Ap, Bp, diag([10 10]), 0.01, {[-100, 100]}, 0.95, false);
cp = @(n) repp.condizioni(strcmp({repp.condizioni.nome}, n));
c17p = -7*(6250*x2^2 + 2401*sin(x2)^2)*(715*x2 + 112*sin(x2)) / (156250*x2^3);
c19p = (6250*x2^2 + 2401*sin(x2)^2)^2*(4690005*x2 + 1569568*sin(x2)) / (19531250000*x2^5);
dp   = 64*(6250*x2^2 + 2401*sin(x2)^2)^3 / (6103515625*x2^6);
ok = isequal(repp.valide, [true true false(1, 6)]) && ...
     strcmp(repp.insieme{1}, '[-100, 100]') && strcmp(repp.insieme{2}, '[-100, 100]') && ...
     strcmp(repp.canonica{1}, '[-100, 100]') && ...
     isAlways(simplify(cp('c17').espressione - c17p) == 0) && ...
     isAlways(simplify(cp('c19').espressione - c19p) == 0) && ...
     isAlways(simplify(cp('delta').espressione - dp) == 0) && ...
     strcmp(cp('K').segno, '> 0 in [-100, 100]') && ...
     strcmp(cp('c17').segno, '< 0 in [-100, 100]') && strcmp(cp('c19').segno, '> 0 in [-100, 100]');
assume(x2, 'clear');
nErr = nErr + ~ok;
fprintf('  esempio del paper: P(1,1), P(1,2) in %s, c17/c19/delta come nel paper  %s\n', ...
    repp.insieme{1}, esito(ok));

% Confine interno esatto: a21 = th - 1 cambia segno in th = 1 (Hurwitz: P(1,j) se
% a21 > 0, P(2,j) se a21 < 0)
Ae = @(th) [-0.26043, 23.98899; th - 1, 0];
Bc = @(th) [2.44623; 0];
repe = sdre_test_matematico(Ae, Bc, Q, R, {[0, 2]}, 0.95, false);
ok = strcmp(repe.insieme{1}, '(1, 2]') && strcmp(repe.insieme{5}, '[0, 1)') && ...
     abs(repe.percentuale(1) - 0.5) < 1e-12 && ~any(repe.valide);
nErr = nErr + ~ok;
fprintf('  test analitico confine esatto: P(1,1) in %s, P(2,1) in %s  %s\n', ...
    repe.insieme{1}, repe.insieme{5}, esito(ok));

% Confine non esplicito: a21 = sin(th) - th/2, zero trovato a 50 cifre
An = @(th) [-0.26043, 23.98899; sin(th) - th/2, 0];
repn = sdre_test_matematico(An, Bc, Q, R, {[0.5, 3]}, 0.95, false);
r = double(repn.intervalli{1}(1, 2));
ok = abs(r - 1.895494267033981) < 1e-14 && ~repn.punti_esatti(2) && ...
     isequal(repn.chiusi{1}, [true false]) && abs(repn.percentuale(1) - (r - 0.5)/2.5) < 1e-12;
nErr = nErr + ~ok;
fprintf('  test analitico confine numerico: P(1,1) in %s (%.4f%%)  %s\n', ...
    repn.insieme{1}, 100*repn.percentuale(1), esito(ok));

% Dominio ridotto senza 90 gradi: P(1,1) valida al 100%, un solo intervallo chiuso
rep3 = sdre_test_matematico(Af, Bf, Q, R, [0, 1.2], 0.95, false);
ok = rep3.percentuale(1) == 1 && strcmp(rep3.insieme{1}, '[0, 6/5]') && ...
     isequal(rep3.chiusi{1}, [true true]);
nErr = nErr + ~ok;
fprintf('  test analitico [0, 1.2] rad: P(1,1) in %s  %s\n', rep3.insieme{1}, esito(ok));

% Due variabili (theta e attrito): griglia a 50 cifre, retta theta = 90 gradi esclusa
Af2 = @(th, kk) [-kk, 23.98899*sin(th)/th; 1, 0];
Bf2 = @(th, kk) [2.44623*cos(th); 0];
rep2 = sdre_test_matematico(Af2, Bf2, Q, R, {linspace(0, pi, 7), linspace(0.1, 0.5, 3)}, 0.95, false);
warning(wc);
warning(wi);
ok = size(rep2.X, 1) == 21 && isequal(rep2.variabili, {'th', 'kk'}) && ...
     rep2.percentuale(1) == 1 && size(rep2.isolati{1}, 1) == 3 && rep2.valide(1);
nErr = nErr + ~ok;
fprintf('  test analitico 2 var  valide: %s, P(1,1) %.2f%% (%d punti su insiemi di misura nulla)  %s\n', ...
    strjoin(rep2.nomi(rep2.valide), ' '), 100*rep2.percentuale(1), size(rep2.isolati{1}, 1), esito(ok));

% Struttura non ammessa dalla forma chiusa: a22 ~= 0
try
    sdre_test_matematico(@(th) [0, 1; 1, th], Bc, Q, R, {[0, 1]}, 0.95, false);
    ok = false;
catch err
    ok = strcmp(err.identifier, 'SDRE:test:struttura');
end
nErr = nErr + ~ok;
fprintf('  test analitico rifiuta a22 ~= 0   %s\n', esito(ok));

% Hurwitz in forma analitica (a22 = b21 = 0): P(1,j) stabile <=> a21 > 0 e y_j > 0,
% P(2,j) stabile <=> a21 < 0 e y_j > 0, con y_j = p22 + c13/4
rng(2);
nd = 0; nt = 0;
for t = 1:200
    Ar = [randn, randn; randn, 0]; Br = [randn; 0]; Qr = diag(10*rand(2, 1)); Rr = rand + 0.1;
    cc = sdre_cf2x2_coeff(Ar, Br, Qr, Rr);
    for i = 1:2
        for j = 1:4
            [P, cf] = sdre_cf2x2_core(Ar, Br, Qr, Rr, i, j, cc);
            if ~all(isfinite(P(:))) || max(abs(imag(P(:)))) > 1e-8 * max(abs(P(:)))
                continue
            end
            h = all(real(eig(Ar - Br*(Br'/Rr)*real(P))) < 0);
            l = (3 - 2*i)*Ar(2,1) > 0 && real(cf.p22 + cf.c13/4) > 0;
            nt = nt + 1;
            nd = nd + (h ~= l);
        end
    end
end
ok = nd == 0 && nt > 500;
nErr = nErr + ~ok;
fprintf('  Hurwitz analitico concorde con eig su %d soluzioni reali  %s\n', nt, esito(ok));

% Convenzione di segno
K1 = sdre_eigen(A, B, Q, R, 1);
K2 = sdre_eigen(A, B, Q, R, 2);
ok = norm(K1 + K2) < 1e-12;
nErr = nErr + ~ok;
fprintf('  segno 1 / 2 opposti   %s\n', esito(ok));

% ---------------- Sistemi casuali n x n ---------------------------------
rng(1);
fprintf('\nSistemi casuali (stabilizzabili), errore relativo vs icare:\n');
for n = 3:6
    m = max(1, floor(n/2));
    A = randn(n); B = randn(n, m);
    Q = eye(n); R = eye(m);
    [~, Kc] = icare(A, B, Q, R);
    Kref = -Kc;
    e = [norm(sdre_eigen(A, B, Q, R) - Kref), ...
         norm(sdre_schur(A, B, Q, R, 1, 1) - Kref), ...
         norm(sdre_schur(A, B, Q, R, 1, 2) - Kref), ...
         norm(sdre_icare(A, B, Q, R) - Kref)] / norm(Kref);
    ok = all(e < tol);
    nErr = nErr + ~ok;
    fprintf('  n=%d m=%d  eigen %.1e  schurBD %.1e  ordschur %.1e  icare %.1e  %s\n', ...
        n, m, e, esito(ok));
end

if nErr > 0
    error('test_sdre_functions: %d controlli falliti', nErr);
end
fprintf('\nTutti i controlli superati.\n');
end

function [A, B] = pendolo(theta)
m = 0.062; L = 0.303; J_p = 0.0019874; g = 9.8065; k = 0.002;
if abs(theta) < 1e-4
    sint = 1;
else
    sint = sin(theta)/theta;
end
Jt = J_p + m*L^2;
A = [-k/Jt, m*g*L*sint/Jt; 1 0];
B = [m*L*cos(theta)/Jt; 0];
end

function s = esito(ok)
if ok, s = 'OK'; else, s = 'FALLITO'; end
end
