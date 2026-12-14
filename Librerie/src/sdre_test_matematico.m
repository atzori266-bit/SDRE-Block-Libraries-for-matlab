function rep = sdre_test_matematico(Afun, Bfun, Qv, Rv, dominio, soglia, mostra)
%SDRE_TEST_MATEMATICO Test ANALITICO delle 8 soluzioni in forma chiusa P(i,j) su un dominio di variabili.
%   rep = sdre_test_matematico(Afun, Bfun, Qv, Rv, dominio, soglia, mostra)
%
%   Afun, Bfun : function handle delle variabili, es. @(th) [...] oppure
%                @(th, w) [...]; restituiscono A (2x2) e B (2x1)
%   Qv, Rv     : matrici costanti oppure function handle delle stesse variabili
%   dominio    : cell array con un intervallo [min, max] per ogni variabile,
%                es. {[0, pi]}; un vettore semplice vale per una variabile.
%                Con piu' variabili un vettore di piu' di 2 valori e' usato
%                come griglia, un intervallo e' diviso in 11 punti.
%   soglia     : frazione minima del dominio in cui la soluzione deve essere
%                stabilizzante per essere considerata valida (default 0.95)
%   mostra     : true (default) stampa il riepilogo e, con una variabile, disegna il grafico
%
%   Richiede Symbolic Math Toolbox. Il test e' indipendente dalla
%   simulazione e usa i requisiti di sdre_cf2x2_valida (Ass1-6, radici
%   reali, Hurwitz; canonica: anche residuo CARE e P definita positiva) per
%   le 8 soluzioni P(i,j) (numerazione del paper, eq. (9) e (15), indice
%   s = 4*(i-1) + j). E' piu' lento di un test numerico.
%
%   DESCRIZIONE ANALITICA. A, B, Q, R sono scritti in forma simbolica (i
%   decimali come frazioni esatte) e i coefficienti della forma chiusa
%   sono semplificati simbolicamente. Con a22 = 0 e b21 = 0 i requisiti
%   dipendono solo dalle espressioni
%       q11, q22, r11                    (Ass1)
%       b11                              (Ass2, Ass5: b11 ~= 0)
%       a21                              (Ass5; Hurwitz)
%       K = a12^2*r11 + b11^2*q22        (Ass3, Ass4, Ass6: K > 0; c3 = sqrt(r11*K))
%       c18, c17, c19, delta = c17^2 - 4*c19   (radici reali, OPZIONE 1/2)
%       Delta0, Disc                     (solo se c18 non e' nullo: OPZIONE 2)
%   e da y_j = p22 + c13/4, radice j della quartica ridotta
%   y^4 + c17*y^2 + c18*y + c19 = 0. Infatti, con A_cl = A - B*inv(R)*B'*P,
%       det(A_cl)   =  a21*c3/r11   (i = 1),   -a21*c3/r11   (i = 2)
%       trace(A_cl) = -a21*b11^2*y_j/c3 (i = 1), a21*b11^2*y_j/c3 (i = 2)
%   quindi P(1,j) e' Hurwitz se a21 > 0 e y_j > 0, P(2,j) se a21 < 0 e y_j > 0.
%
%   UNA VARIABILE: il test trova i punti in cui le espressioni sopra si
%   annullano o non sono definite (punti critici): con solve in forma
%   esatta (es. th = pi/2), altrimenti con vpasolve in alta precisione
%   (segnalati come numerici). Tra due punti critici consecutivi nessun
%   requisito cambia valore: ogni soluzione e' valutata nei punti critici
%   e in 7 punti di ogni intervallo, in aritmetica a 50 cifre (vpa), e un
%   eventuale cambio non previsto viene localizzato per bisezione. Il
%   risultato e' l'insieme di validita' esatto, es. [0, pi/2) U (pi/2, pi].
%   La percentuale e' la lunghezza dell'insieme diviso quella del dominio:
%   i punti isolati (misura nulla) non la influenzano e sono riportati a
%   parte con un warning.
%
%   PIU' VARIABILI: condizioni analitiche come sopra e valutazione a 50
%   cifre nei punti della griglia; i punti in cui un'espressione critica
%   si annulla o non e' definita (insiemi di misura nulla) sono esclusi
%   dalla percentuale e riportati in rep.isolati.
%
%   rep.valide       (1 x 8) logico: percentuale >= soglia
%   rep.percentuale  (1 x 8): frazione del dominio in cui la soluzione stabilizza
%   rep.insieme      {1 x 8}: insieme di validita' (testo esatto; 1 variabile)
%   rep.intervalli   {1 x 8}: righe [inizio, fine] (sym esatti; 1 variabile)
%   rep.chiusi       {1 x 8}: righe [inizio chiuso, fine chiusa]
%   rep.isolati      {1 x 8}: punti isolati in cui la soluzione non stabilizza
%   rep.canonica     testo: dove ogni soluzione e' la canonica
%   rep.condizioni   struct: espressioni critiche semplificate, zeri e segno
%   rep.punti, rep.stab_punti, rep.stab_celle, ...: decomposizione del dominio
%
%   Esempio (pendolo):
%     Af = @(th) [-0.26043, 23.98899*sin(th)/th; 1, 0];
%     Bf = @(th) [2.44623*cos(th); 0];
%     rep = sdre_test_matematico(Af, Bf, diag([10 100]), 1.222, {[0, pi]});

if nargin < 6 || isempty(soglia)
    soglia = 0.95;
end
if nargin < 7 || isempty(mostra)
    mostra = true;
end
if ~license('test', 'Symbolic_Toolbox') || isempty(ver('symbolic'))
    error('SDRE:test:simbolico', 'Il test analitico richiede Symbolic Math Toolbox.');
end
if ~iscell(dominio)
    dominio = {dominio};
end
dominio = cellfun(@(g) sort(double(g(:).')), dominio, 'UniformOutput', false);
nv = numel(dominio);

cifrePrima = digits(50);
ripristina = onCleanup(@() digits(cifrePrima));

nomiVar = nomi_variabili(Afun, nv);
x = variabili_simboliche(nomiVar);
pulisci = onCleanup(@() assume(x, 'clear'));
M = modello_simbolico(Afun, Bfun, Qv, Rv, x);

if mostra
    fprintf('\nTest ANALITICO delle 8 soluzioni in forma chiusa (Symbolic Math Toolbox), soglia %.4g%%.\n', ...
        100*soglia);
    fprintf(['Attenzione: calcolo simbolico e in precisione a 50 cifre, piu'' lento di un test ' ...
             'numerico.\n']);
end

C = condizioni_analitiche(M);
if nv == 1
    rep = analisi_1d(M, C, dominio{1});
else
    rep = analisi_nd(M, C, dominio);
end

rep.nomi      = {'P(1,1)', 'P(1,2)', 'P(1,3)', 'P(1,4)', 'P(2,1)', 'P(2,2)', 'P(2,3)', 'P(2,4)'};
rep.variabili = nomiVar;
rep.x         = x;
rep.sistema   = struct('A', M.A, 'B', M.B, 'Q', M.Q, 'R', M.R);
rep.soglia    = soglia;
rep.valide    = rep.percentuale >= soglia - 1e-12;

if mostra
    stampa_riepilogo(rep);
    if nv == 1
        disegna(rep);
    end
end
end

% =========================================================================
% Modello simbolico
% =========================================================================
function x = variabili_simboliche(nomi)
x = sym(zeros(1, numel(nomi)));
for k = 1:numel(nomi)
    try
        v = sym(nomi{k}, 'real');
        if isempty(symvar(v))
            error('SDRE:test:nome', 'nome riservato');
        end
    catch
        v = sym(sprintf('x%d', k), 'real');
    end
    x(k) = v;
end
end

function M = modello_simbolico(Afun, Bfun, Qv, Rv, x)
M.x = x;
M.A = in_simbolico(Afun, x);
M.B = in_simbolico(Bfun, x);
M.Q = in_simbolico(Qv, x);
M.R = in_simbolico(Rv, x);
if ~isequal(size(M.A), [2 2]) || ~isequal(size(M.B), [2 1]) || ...
        ~isequal(size(M.Q), [2 2]) || numel(M.R) ~= 1
    error('SDRE:test:dimensioni', ...
        'Dimensioni richieste: A 2x2, B 2x1, Q 2x2, R 1x1.');
end
if ~nullo(M.A(2,2)) || ~nullo(M.B(2)) || ~nullo(M.Q(1,2)) || ~nullo(M.Q(2,1))
    error('SDRE:test:struttura', ...
        ['La forma chiusa richiede a22 = 0, b21 = 0 e Q diagonale ' ...
         '(a22 = %s, b21 = %s, q12 = %s).'], char(M.A(2,2)), char(M.B(2)), char(M.Q(1,2)));
end
end

function t = nullo(e)
t = isAlways(simplify(e) == 0, 'Unknown', 'false');
end

function E = in_simbolico(f, x)
% Matrice simbolica; i decimali scritti nel function handle diventano
% frazioni decimali esatte (es. 23.98899 -> 2398899/100000).
if ~isa(f, 'function_handle')
    E = sym(f);
    return
end
xc = num2cell(x);
E = sym(f(xc{:}));
try
    tok = regexp(func2str(f), '^@\(([^)]*)\)\s*(.*)$', 'tokens', 'once');
    par = strtrim(strsplit(tok{1}, ','));
    Es = str2sym(decimali_esatti(tok{2}));
    Es = subs(Es, sym(par), x(1:numel(par)));
    info = functions(f);
    if isfield(info, 'workspace') && ~isempty(info.workspace)
        ws = info.workspace{1};
        fn = fieldnames(ws);
        for k = 1:numel(fn)
            if isnumeric(ws.(fn{k})) && isscalar(ws.(fn{k}))
                Es = subs(Es, sym(fn{k}), sym(ws.(fn{k})));
            end
        end
    end
    if isequal(size(Es), size(E)) && all(ismember(symvar(Es), x)) && ...
            uguali_numericamente(Es, E, x)
        E = Es;
    end
catch
    % si usa la valutazione diretta del function handle
end
end

function s = decimali_esatti(s)
[num, ini, fin] = regexp(s, '(?<![\w.])(\d+\.\d*|\.\d+)([eE][+-]?\d+)?', 'match', 'start', 'end');
for k = numel(num):-1:1
    s = [s(1:ini(k)-1) razionale(num{k}) s(fin(k)+1:end)];
end
end

function r = razionale(t)
tok = regexp(t, '^(\d*)\.(\d*)(?:[eE]([+-]?\d+))?$', 'tokens', 'once');
cifre = regexprep([tok{1} tok{2}], '^0+', '');
if isempty(cifre)
    cifre = '0';
end
esp = numel(tok{2});
if numel(tok) >= 3 && ~isempty(tok{3})
    esp = esp - str2double(tok{3});
end
if esp > 0
    r = sprintf('(%s/1%s)', cifre, repmat('0', 1, esp));
else
    r = sprintf('(%s%s)', cifre, repmat('0', 1, -esp));
end
end

function ok = uguali_numericamente(E1, E2, x)
xt = 0.3711 + 0.1137*(1:numel(x));
v1 = double(subs(E1, x, xt));
v2 = double(subs(E2, x, xt));
ok = all(abs(v1(:) - v2(:)) <= 1e-9 * (1 + abs(v2(:))));
end

% =========================================================================
% Condizioni analitiche
% =========================================================================
function C = condizioni_analitiche(M)
A = M.A; B = M.B; Q = M.Q; R = M.R;
cs = sdre_cf2x2_coeff(A, B, Q, R);
c17 = simplify(cs.c17);
c18 = simplify(cs.c18);
c19 = simplify(cs.c19);

C = struct('nome', {}, 'espr', {}, 'num', {}, 'den', {}, 'ruolo', {}, ...
           'costante', {}, 'identica_zero', {});
C = agg(C, 'q11', Q(1,1), 'Ass1: q11 >= 0');
C = agg(C, 'q22', Q(2,2), 'Ass1: q22 >= 0');
C = agg(C, 'r11', R(1,1), 'Ass1: r11 > 0');
C = agg(C, 'b11', B(1), 'Ass2, Ass5: b11 ~= 0');
C = agg(C, 'a21', A(2,1), 'Ass5: a21 ~= 0;  Hurwitz: a21 > 0 per P(1,j), a21 < 0 per P(2,j)');
C = agg(C, 'K', simplify(A(1,2)^2*R(1,1) + B(1)^2*Q(2,2)), ...
    'Ass3, Ass4, Ass6: K = a12^2*r11 + b11^2*q22 > 0  (c3 = sqrt(r11*K))');
C = agg(C, 'c18', c18, 'radici reali: OPZIONE 1 dove c18 = 0, OPZIONE 2 altrove');
C = agg(C, 'c17', c17, 'radici reali (OPZIONE 1): c17 <= +sqrt(delta) (radici 1,2), <= -sqrt(delta) (3,4)');
C = agg(C, 'c19', c19, 'Hurwitz: y_j = 0 solo dove c19 = 0');
C = agg(C, 'delta', simplify(c17^2 - 4*c19), 'radici reali (OPZIONE 1): delta = c17^2 - 4*c19 >= 0');
if ~C(end-3).identica_zero
    D0  = simplify(c17^2 + 12*c19);
    c24 = c17^3 + (27/2)*c18^2 - 36*c19*c17;
    C = agg(C, 'Delta0', D0, 'radici reali (OPZIONE 2): Delta0 = c17^2 + 12*c19');
    C = agg(C, 'Disc', simplify(D0^3 - c24^2), ...
        'radici reali (OPZIONE 2): le radici cambiano natura solo dove Disc = Delta0^3 - c24^2 = 0');
end
end

function C = agg(C, nome, e, ruolo)
e = sym(e);
k = numel(C) + 1;
C(k).nome  = nome;
C(k).espr  = e;
[C(k).num, C(k).den] = numden(e);
C(k).ruolo = ruolo;
C(k).costante = isempty(symvar(e));
C(k).identica_zero = isAlways(e == 0, 'Unknown', 'false');
end

% =========================================================================
% Valutazione in un punto (50 cifre)
% =========================================================================
function V = valuta(M, C, x0)
V.stab  = false(8, 1);
V.canon = false(8, 1);
V.crit  = nan(numel(C), 1);
[A, B, Q, R, ok] = matrici_punto(M, x0);
if ~ok
    return
end
Av = vpa(A); Bv = vpa(B); Qv = vpa(Q); Rv = vpa(R);
base = struct('q11', Qv(1,1), 'q22', Qv(2,2), 'r11', Rv(1,1), 'b11', Bv(1), ...
              'a21', Av(2,1), 'K', Av(1,2)^2*Rv(1,1) + Bv(1)^2*Qv(2,2));
for k = 1:numel(C)
    if isfield(base, C(k).nome)
        V.crit(k) = double(base.(C(k).nome));
    end
end
% b11 = 0 o a21 = 0: coefficienti non definiti, Ass2/Ass5 false
if isAlways(Bv(1) == 0, 'Unknown', 'false') || isAlways(Av(2,1) == 0, 'Unknown', 'false')
    return
end
try
    cc = sdre_cf2x2_coeff(Av, Bv, Qv, Rv);
catch
    return
end
c17 = cc.c17; c18 = cc.c18; c19 = cc.c19;
c24 = c17^3 + (27/2)*c18^2 - 36*c19*c17;
coef = struct('c17', c17, 'c18', c18, 'c19', c19, 'delta', c17^2 - 4*c19, ...
              'Delta0', c17^2 + 12*c19, 'Disc', (c17^2 + 12*c19)^3 - c24^2);
for k = 1:numel(C)
    if isfield(coef, C(k).nome)
        V.crit(k) = real(double(coef.(C(k).nome)));
    end
end
Ad = double(Av); Bd = double(Bv); Qd = double(Qv); Rd = double(Rv);
for i = 1:2
    for j = 1:4
        s = 4*(i-1) + j;
        try
            [P, cf] = sdre_cf2x2_core(Av, Bv, Qv, Rv, i, j, cc);
            cfd = structfun(@double, cf, 'UniformOutput', false);
            [V.stab(s), V.canon(s)] = sdre_cf2x2_valida(Ad, Bd, Qd, Rd, double(P), cfd);
        catch
            % divisione per zero o radice non definita: soluzione non valida
        end
    end
end
end

function [A, B, Q, R, ok] = matrici_punto(M, x0)
ok = false;
E = {M.A, M.B, M.Q, M.R};
for k = 1:4
    try
        v = subs(E{k}, M.x, x0);
        if ~finite_sym(v)
            error('SDRE:test:nonFinito', 'non finito');
        end
    catch
        % singolarita' eliminabile (es. sin(th)/th in th = 0): limite
        try
            v = E{k};
            for d = 1:numel(M.x)
                v = limit(v, M.x(d), x0(d));
            end
        catch
            return
        end
        if ~finite_sym(v)
            return
        end
    end
    E{k} = v;
end
[A, B, Q, R] = E{:};
ok = true;
end

function t = finite_sym(v)
d = double(vpa(v(:)));
t = all(isfinite(d));
end

% =========================================================================
% Una variabile: decomposizione esatta del dominio
% =========================================================================
function rep = analisi_1d(M, C, g)
x  = M.x;
lo = sym(g(1));
hi = sym(g(end));

% ---- punti critici -------------------------------------------------------
pts   = [lo, hi];
esat  = [true, true];
da    = {{}, {}};
for k = 1:numel(C)
    if C(k).costante || C(k).identica_zero
        continue
    end
    for parte = {C(k).num, C(k).den}
        [z, ez] = zeri_1d(parte{1}, x, lo, hi);
        for m = 1:numel(z)
            [pts, esat, da, idx] = inserisci(pts, esat, da, z(m), ez(m));
            % zero vero dell'espressione: il numeratore si annulla e il
            % denominatore no (altrimenti singolarita', es. eliminabile in 0)
            if isequal(parte{1}, C(k).num) && ~den_nullo(C(k).den, x, z(m))
                da{idx} = [da{idx}, {C(k).nome}];
            end
        end
    end
end

% ---- valutazione nei punti e controllo degli intervalli -----------------
vp = cell(1, numel(pts));
for k = 1:numel(pts)
    vp{k} = valuta(M, C, pts(k));
end
vc = cell(1, numel(pts) - 1);
attivi = ~[C.costante] & ~[C.identica_zero];
k = 1;
while k <= numel(pts) - 1
    a = pts(k);
    b = pts(k+1);
    frazioni = (1:7) / 8;
    campioni = cell(1, 7);
    for m = 1:7
        campioni{m} = valuta(M, C, a + (b - a)*frazioni(m));
    end
    firma = @(V) [V.stab; V.canon; segno(V.crit(attivi))];
    diverso = find(arrayfun(@(m) ~isequal(firma(campioni{m}), firma(campioni{1})), 2:7), 1);
    if isempty(diverso)
        vc{k} = campioni{4};      % valore nel punto medio
        k = k + 1;
        continue
    end
    % cambio non previsto: localizzazione per bisezione (punto numerico)
    m2 = diverso + 1;
    xa = vpa(a + (b - a)*frazioni(m2 - 1));
    xb = vpa(a + (b - a)*frazioni(m2));
    fa = firma(campioni{m2 - 1});
    for it = 1:60
        xm = (xa + xb) / 2;
        if isequal(firma(valuta(M, C, xm)), fa)
            xa = xm;
        else
            xb = xm;
        end
    end
    xn = (xa + xb) / 2;
    [pts, esat, da, idx] = inserisci(pts, esat, da, xn, false);
    vp = [vp(1:idx-1), {valuta(M, C, xn)}, vp(idx:end)];
    vc = [vc(1:idx-2), {[]}, {[]}, vc(idx:end)];
end

% ---- insiemi di validita' ------------------------------------------------
n = numel(pts);
lung = double(vpa(pts(2:end) - pts(1:end-1)));
L = double(vpa(hi - lo));
SP = cell2mat(cellfun(@(V) V.stab.',  vp, 'UniformOutput', false).');
SC = cell2mat(cellfun(@(V) V.stab.',  vc, 'UniformOutput', false).');
CP = cell2mat(cellfun(@(V) V.canon.', vp, 'UniformOutput', false).');
CC = cell2mat(cellfun(@(V) V.canon.', vc, 'UniformOutput', false).');

ang = abs(double(lo)) <= 2*pi + 1e-9 && abs(double(hi)) <= 2*pi + 1e-9;
rep.insieme = cell(1, 8);
rep.insieme_gradi = cell(1, 8);
rep.intervalli = cell(1, 8);
rep.chiusi = cell(1, 8);
rep.isolati = cell(1, 8);
rep.percentuale = zeros(1, 8);
rep.canonica = cell(1, 8);
for s = 1:8
    [I, Ch, iso] = insieme(pts, SP(:, s).', SC(:, s).');
    rep.intervalli{s} = I;
    rep.chiusi{s} = Ch;
    rep.isolati{s} = pts(iso);
    rep.insieme{s} = testo_insieme(I, Ch, pts, esat, false);
    if ang
        rep.insieme_gradi{s} = testo_insieme(I, Ch, pts, esat, true);
    end
    rep.percentuale(s) = sum(lung(SC(:, s).')) / L;
    [Ic, Chc] = insieme(pts, CP(:, s).', CC(:, s).');
    rep.canonica{s} = testo_insieme(Ic, Chc, pts, esat, false);
end
nessunaP = ~any(CP, 2).';
nessunaC = ~any(CC, 2).';
[In, Chn] = insieme(pts, nessunaP, nessunaC);
rep.senza_canonica = testo_insieme(In, Chn, pts, esat, false);
rep.senza_canonica_vuoto = isempty(In);

% ---- descrizione delle espressioni critiche -----------------------------
CPt = cell2mat(cellfun(@(V) V.crit.', vp, 'UniformOutput', false).');
CCe = cell2mat(cellfun(@(V) V.crit.', vc, 'UniformOutput', false).');
cond = struct('nome', {}, 'espressione', {}, 'ruolo', {}, 'zeri', {}, 'segno', {});
for k = 1:numel(C)
    sp = segno(CPt(:, k).');
    for q = 1:n
        if any(strcmp(da{q}, C(k).nome))
            sp(q) = 0;
        end
    end
    sc = segno(CCe(:, k).');
    if C(k).identica_zero
        testo = '= 0 identicamente';
    else
        testo = descrivi_segno(pts, esat, sp, sc);
    end
    zk = pts(cellfun(@(d) any(strcmp(d, C(k).nome)), da));
    cond(k) = struct('nome', C(k).nome, 'espressione', C(k).espr, 'ruolo', C(k).ruolo, ...
                     'zeri', zk, 'segno', testo); %#ok<AGROW>
end

rep.condizioni = cond;
rep.dominio    = [lo, hi];
rep.angolare   = ang;
rep.punti      = pts;
rep.punti_esatti = esat;
rep.stab_punti = SP;
rep.stab_celle = SC;
rep.canon_punti = CP;
rep.canon_celle = CC;
rep.X = [];
end

function [pts, esat, da, idx] = inserisci(pts, esat, da, v, e)
% Inserisce v nell'elenco ordinato dei punti (senza duplicati; i valori
% esatti prevalgono su quelli numerici).
dv = double(vpa(v));
dp = double(vpa(pts));
uguale = find(abs(dp - dv) <= 1e-12 * (1 + abs(dv)), 1);
if ~isempty(uguale)
    idx = uguale;
    if e && ~esat(idx)
        pts(idx) = v;
        esat(idx) = true;
    end
    return
end
idx = find(dp > dv, 1);
if isempty(idx)
    idx = numel(pts) + 1;
end
pts  = [pts(1:idx-1), v, pts(idx:end)];
esat = [esat(1:idx-1), e, esat(idx:end)];
da   = [da(1:idx-1), {{}}, da(idx:end)];
end

function t = den_nullo(den, x, z)
if isempty(symvar(den))
    t = isAlways(den == 0, 'Unknown', 'false');
    return
end
try
    d = abs(double(vpa(subs(den, x, z))));
    t = d <= 1e-30;
catch
    t = true;
end
end

function s = segno(v)
s = sign(v);
s(isnan(v)) = 2;   % non definita
end

function [z, esatti] = zeri_1d(e, x, lo, hi)
% Zeri di e(x) in [lo, hi]: esatti con solve, poi controllo numerico ad
% alta precisione (vpasolve) per quelli che solve non trova in forma esplicita.
z = sym([]);
esatti = false(1, 0);
if isempty(symvar(e)) || isAlways(e == 0, 'Unknown', 'false')
    return
end
avvisi = warning('off', 'all');
ripr = onCleanup(@() warning(avvisi));
try
    [s, par, cnd] = solve(e == 0, x, 'Real', true, 'ReturnConditions', true);
    z = enumera(s, par, cnd, lo, hi);
    esatti = true(1, numel(z));
catch
    z = sym([]);
    esatti = false(1, 0);
end
zn = zeri_numerici(e, x, lo, hi);
for m = 1:numel(zn)
    dz = double(zn(m));
    if any(abs(double(vpa(z)) - dz) <= 1e-12 * (1 + abs(dz)))
        continue
    end
    % riconoscimento di un valore esatto (es. multipli razionali di pi)
    cand = sym(dz);
    if isAlways(simplify(subs(e, x, cand)) == 0, 'Unknown', 'false')
        z(end+1) = cand; %#ok<AGROW>
        esatti(end+1) = true; %#ok<AGROW>
    else
        z(end+1) = zn(m); %#ok<AGROW>
        esatti(end+1) = false; %#ok<AGROW>
    end
end
end

function z = enumera(s, par, cnd, lo, hi)
% Soluzioni esplicite di solve (anche famiglie con parametro intero k) in [lo, hi]
z = sym([]);
dlo = double(lo); dhi = double(hi);
for m = 1:numel(s)
    sm = s(m);
    if numel(cnd) == numel(s)
        cm = cnd(m);
    else
        cm = cnd(1);
    end
    if contains(char(sm), 'root(')
        error('SDRE:test:implicita', 'soluzione implicita');
    end
    pv = par(arrayfun(@(p) has(sm, p), par));
    if isempty(pv)
        cand = {sm};
        cc = {cm};
    elseif numel(pv) == 1
        k = pv;
        f0 = double(subs(sm, k, 0));
        f1 = double(subs(sm, k, 1));
        f2 = double(subs(sm, k, 2));
        d = f1 - f0;
        if abs((f2 - f1) - d) > 1e-9 * max(1, abs(d)) || d == 0
            error('SDRE:test:famiglia', 'famiglia non lineare');
        end
        kk = sort([(dlo - f0)/d, (dhi - f0)/d]);
        ks = ceil(kk(1) - 1e-9):floor(kk(2) + 1e-9);
        cand = arrayfun(@(q) subs(sm, k, q), ks, 'UniformOutput', false);
        cc = arrayfun(@(q) subs(cm, k, q), ks, 'UniformOutput', false);
    else
        error('SDRE:test:famiglia', 'piu'' parametri');
    end
    for q = 1:numel(cand)
        v = simplify(cand{q});
        dv = double(v);
        if ~isreal(dv) || dv < dlo - 1e-12 || dv > dhi + 1e-12
            continue
        end
        if isAlways(cc{q}, 'Unknown', 'false') && ...
                isAlways(v >= lo, 'Unknown', 'true') && isAlways(v <= hi, 'Unknown', 'true')
            z(end+1) = v; %#ok<AGROW>
        end
    end
end
end

function z = zeri_numerici(e, x, lo, hi)
% Cambi di segno (e minimi di |e| vicini a zero) su 4001 campioni, raffinati
% con vpasolve a 50 cifre e verificati in alta precisione.
z = sym([]);
try
    f = matlabFunction(e, 'Vars', x);
catch
    return
end
t = linspace(double(lo), double(hi), 4001);
y = real(arrayfun(@(v) f(v), t));
y(~isfinite(y)) = NaN;
fin = isfinite(y);
cand = zeros(0, 2);
for k = 1:numel(t) - 1
    if fin(k) && fin(k+1) && y(k)*y(k+1) < 0
        cand(end+1, :) = [t(k), t(k+1)]; %#ok<AGROW>
    end
end
ay = abs(y);
scala = max(ay(fin));
for k = 2:numel(t) - 1
    if fin(k) && ay(k) <= 1e-6*scala && ay(k) <= ay(k-1) && ay(k) <= ay(k+1)
        cand(end+1, :) = [t(k-1), t(k+1)]; %#ok<AGROW>
    end
end
for r = 1:size(cand, 1)
    try
        v = vpasolve(e, x, cand(r, :));
    catch
        v = sym([]);
    end
    if isempty(v)
        continue
    end
    v = v(1);
    ev = abs(double(vpa(subs(e, x, v))));
    if ev <= 1e-25 * max(1, scala)
        z(end+1) = v; %#ok<AGROW>
    end
end
end

function [I, Ch, iso] = insieme(pts, lp, lc)
% Insieme in cui l'etichetta e' vera: sequenza punto, intervallo, punto, ...
n = numel(pts);
seq = false(1, 2*n - 1);
seq(1:2:end) = lp;
seq(2:2:end) = lc;
I = sym(zeros(0, 2));
Ch = false(0, 2);
e = 1;
while e <= numel(seq)
    if ~seq(e)
        e = e + 1;
        continue
    end
    f = e;
    while f < numel(seq) && seq(f+1)
        f = f + 1;
    end
    if mod(e, 2) == 1
        ia = (e + 1)/2;  ca = true;
    else
        ia = e/2;        ca = false;
    end
    if mod(f, 2) == 1
        ib = (f + 1)/2;  cb = true;
    else
        ib = f/2 + 1;    cb = false;
    end
    I(end+1, :) = [pts(ia), pts(ib)]; %#ok<AGROW>
    Ch(end+1, :) = [ca, cb]; %#ok<AGROW>
    e = f + 1;
end
% punti isolati in cui l'etichetta e' falsa ma vera negli intervalli adiacenti
iso = false(1, n);
for k = 1:n
    if lp(k)
        continue
    end
    sx = k == 1 || lc(k-1);
    dx = k == n || lc(k);
    iso(k) = sx && dx && n > 1;
end
end

function t = testo_punto(v, pts, esat, gradi)
k = find(arrayfun(@(p) isequal(p, v), pts), 1);
esatto = ~isempty(k) && esat(k);
if gradi
    w = v * 180 / sym(pi);
else
    w = v;
end
if esatto
    w = simplify(w);
    t = char(w);
    % forme esatte lunghe (radicali): valore a 10 cifre, forma esatta in rep.punti
    if numel(t) > 30 || (gradi && isnan(str2double(t)))
        t = sprintf('%.10g', double(w));
    end
else
    t = sprintf('%.10g', double(w));
end
end

function t = testo_insieme(I, Ch, pts, esat, gradi)
if isempty(I)
    t = 'vuoto';
    return
end
pezzi = cell(1, size(I, 1));
for r = 1:size(I, 1)
    a = testo_punto(I(r, 1), pts, esat, gradi);
    b = testo_punto(I(r, 2), pts, esat, gradi);
    if isequal(I(r, 1), I(r, 2))
        pezzi{r} = ['{' a '}'];
    else
        pa = '(';  pb = ')';
        if Ch(r, 1), pa = '['; end
        if Ch(r, 2), pb = ']'; end
        pezzi{r} = [pa a ', ' b pb];
    end
end
t = strjoin(pezzi, ' U ');
end

function t = descrivi_segno(pts, esat, sp, sc)
etichette = {1, '> 0'; -1, '< 0'; 0, '= 0'; 2, 'non definita'};
pezzi = {};
for q = 1:size(etichette, 1)
    v = etichette{q, 1};
    [I, Ch] = insieme(pts, sp == v, sc == v);
    if ~isempty(I)
        pezzi{end+1} = sprintf('%s in %s', etichette{q, 2}, testo_insieme(I, Ch, pts, esat, false)); %#ok<AGROW>
    end
end
t = strjoin(pezzi, ';  ');
end

% =========================================================================
% Piu' variabili: griglia a 50 cifre
% =========================================================================
function rep = analisi_nd(M, C, dominio)
nv = numel(dominio);
griglia = cell(1, nv);
for d = 1:nv
    g = dominio{d};
    if numel(g) == 2
        g = linspace(g(1), g(2), 11);
    end
    griglia{d} = g;
end
G = cell(1, nv);
[G{:}] = ndgrid(griglia{:});
Np = numel(G{1});
X = zeros(Np, nv);
for d = 1:nv
    X(:, d) = G{d}(:);
end
stab  = false(Np, 8);
canon = false(Np, 8);
crit  = nan(Np, numel(C));
for p = 1:Np
    V = valuta(M, C, sym(X(p, :)));
    stab(p, :)  = V.stab.';
    canon(p, :) = V.canon.';
    crit(p, :)  = V.crit.';
end
% punti su insiemi di misura nulla: un'espressione critica e' nulla o non definita
attivi = find(~[C.costante] & ~[C.identica_zero]);
nulloP = false(Np, 1);
for k = attivi
    v = crit(:, k);
    sc = max([abs(v(isfinite(v))); 1]);
    nulloP = nulloP | isnan(v) | abs(v) <= 1e-30 * sc;
end
rep.percentuale = zeros(1, 8);
rep.isolati = cell(1, 8);
for s = 1:8
    rep.percentuale(s) = sum(stab(~nulloP, s)) / max(1, sum(~nulloP));
    rep.isolati{s} = X(nulloP & ~stab(:, s), :);
end
cond = struct('nome', {}, 'espressione', {}, 'ruolo', {}, 'zeri', {}, 'segno', {});
for k = 1:numel(C)
    if C(k).identica_zero
        testo = '= 0 identicamente';
    elseif C(k).costante
        testo = sprintf('costante = %s', char(C(k).espr));
    else
        v = crit(:, k);
        testo = sprintf('> 0 in %d, < 0 in %d, = 0 in %d, non definita in %d punti', ...
            sum(v > 0), sum(v < 0), sum(v == 0), sum(isnan(v)));
    end
    cond(k) = struct('nome', C(k).nome, 'espressione', C(k).espr, 'ruolo', C(k).ruolo, ...
                     'zeri', sym([]), 'segno', testo); %#ok<AGROW>
end
rep.condizioni = cond;
rep.griglia = griglia;
rep.X = X;
rep.stab = stab;
rep.canon = canon;
rep.nulli = nulloP;
rep.canonica = {};
rep.insieme = {};
end

% =========================================================================
% Stampa e grafico
% =========================================================================
function nomi = nomi_variabili(Afun, nv)
nomi = arrayfun(@(k) sprintf('x%d', k), 1:nv, 'UniformOutput', false);
if ~isa(Afun, 'function_handle')
    return
end
tok = regexp(func2str(Afun), '^@\(([^)]*)\)', 'tokens', 'once');
if ~isempty(tok)
    n = strtrim(strsplit(tok{1}, ','));
    if numel(n) == nv && all(~cellfun(@isempty, n))
        nomi = n;
    end
end
end

function t = corto(e, nmax)
t = char(e);
if numel(t) > nmax
    t = [t(1:nmax) ' ...'];
end
end

function stampa_riepilogo(rep)
nv = numel(rep.variabili);
S = rep.sistema;
fprintf('\nSistema (forma chiusa: a22 = 0, b21 = 0, Q diagonale):\n');
fprintf('  a11 = %s\n  a12 = %s\n  a21 = %s\n  b11 = %s\n  q11 = %s,  q22 = %s,  r11 = %s\n', ...
    char(S.A(1,1)), char(S.A(1,2)), char(S.A(2,1)), char(S.B(1)), ...
    char(S.Q(1,1)), char(S.Q(2,2)), char(S.R));
if nv == 1
    fprintf('Dominio: %s in [%s, %s]\n', rep.variabili{1}, char(rep.dominio(1)), char(rep.dominio(2)));
end

fprintf('\nCondizioni analitiche (formule complete in sdre_test_risultato.condizioni):\n');
for k = 1:numel(rep.condizioni)
    c = rep.condizioni(k);
    fprintf('  %-7s = %s\n', c.nome, corto(c.espressione, 110));
    fprintf('            %s\n            segno: %s\n', c.ruolo, c.segno);
end
fprintf(['  Hurwitz:  det(A_cl) = +-a21*c3/r11,  trace(A_cl) = -+a21*b11^2*y_j/c3  ' ...
         '(y_j = p22 + c13/4)\n            P(1,j) stabile se a21 > 0 e y_j > 0;  ' ...
         'P(2,j) se a21 < 0 e y_j > 0\n']);

fprintf('\n  (Dominio = percentuale in cui la soluzione stabilizza; i punti isolati non la influenzano)\n');
if nv == 1
    fprintf('  %-8s %-10s %-11s %s\n', 'Sol.', 'Dominio', 'Esito', ...
        sprintf('Insieme di validita'' in %s', rep.variabili{1}));
else
    fprintf('  %-8s %-10s %-11s %s\n', 'Sol.', 'Dominio', 'Esito', 'Punti stabilizzanti');
end
for s = 1:8
    if rep.valide(s)
        esito = 'VALIDA';
    else
        esito = 'non valida';
    end
    if nv == 1
        extra = rep.insieme{s};
        if rep.angolare && ~strcmp(extra, 'vuoto')
            extra = sprintf('%s   =  %s gradi', extra, rep.insieme_gradi{s});
        end
    else
        extra = sprintf('%d / %d  (%d su insiemi di misura nulla esclusi)', ...
            sum(rep.stab(~rep.nulli, s)), sum(~rep.nulli), sum(rep.nulli));
    end
    fprintf('  %-8s %8.4f%%  %-11s %s\n', rep.nomi{s}, 100*rep.percentuale(s), esito, extra);
end

if nv == 1
    fprintf('\n  Soluzione canonica (residuo CARE < 1e-6, P def. pos., Hurwitz):\n');
    for s = 1:8
        if ~strcmp(rep.canonica{s}, 'vuoto')
            fprintf('    %s in %s\n', rep.nomi{s}, rep.canonica{s});
        end
    end
    if ~rep.senza_canonica_vuoto
        fprintf('    nessuna canonica in %s\n', rep.senza_canonica);
    end
end

fprintf('\n  Soluzioni valide (>= %.4g%% del dominio): %s\n', 100*rep.soglia, ...
    strjoin(rep.nomi(rep.valide), ', '));
if ~any(rep.valide)
    fprintf('  (nessuna)\n');
end

for s = find(rep.valide)
    ni = size(rep.isolati{s}, 1) * (nv > 1) + numel(rep.isolati{s}) * (nv == 1);
    if ni > 0
        if nv == 1
            pts = strjoin(arrayfun(@(p) char(p), rep.isolati{s}, 'UniformOutput', false), ', ');
        else
            pts = sprintf('%d punti della griglia', ni);
        end
        warning('SDRE:test:puntiIsolati', ...
            ['%s non e'' stabilizzante in punti isolati di (%s), esclusi dalla ' ...
             'percentuale (insieme di misura nulla): %s'], ...
            rep.nomi{s}, strjoin(rep.variabili, ', '), pts);
    end
end
if nv == 1 && ~rep.senza_canonica_vuoto
    warning('SDRE:test:canonica', 'Nessuna soluzione canonica in %s = %s.', ...
        rep.variabili{1}, rep.senza_canonica);
end
end

function disegna(rep)
pts = double(vpa(rep.punti));
if rep.angolare
    f = 180/pi;  unita = ' [gradi]';
else
    f = 1;       unita = '';
end
figure('Name', 'Test analitico delle soluzioni in forma chiusa', 'Color', 'w', ...
    'Position', [100 100 820 440]);
hold on
verde = [0.30 0.69 0.29];
rosso = [0.85 0.33 0.31];
for r = 1:9
    if r <= 8
        lp = rep.stab_punti(:, r);  lc = rep.stab_celle(:, r);
    else
        lp = any(rep.canon_punti, 2);  lc = any(rep.canon_celle, 2);
    end
    for k = 1:numel(pts) - 1
        col = rosso;
        if lc(k), col = verde; end
        plot(f*pts(k:k+1), [r r], '-', 'Color', col, 'LineWidth', 9);
    end
    for k = 1:numel(pts)
        if lp(k)
            plot(f*pts(k), r, 'o', 'MarkerSize', 7, 'MarkerFaceColor', verde, 'MarkerEdgeColor', 'k');
        else
            plot(f*pts(k), r, 'o', 'MarkerSize', 7, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', rosso, ...
                'LineWidth', 1.5);
        end
    end
end
nomiAsse = cell(1, 9);
for s = 1:8
    nomiAsse{s} = sprintf('%s  %.2f%%', rep.nomi{s}, 100*rep.percentuale(s));
    if rep.valide(s)
        nomiAsse{s} = [nomiAsse{s} ' \surd'];
    end
end
nomiAsse{9} = 'canonica';
set(gca, 'YTick', 1:9, 'YTickLabel', nomiAsse, 'TickLabelInterpreter', 'tex', 'YDir', 'reverse');
ylim([0.4 9.6]);
xlim(f*[pts(1) pts(end)]);
xlabel([rep.variabili{1} unita]);
grid on
title({'Insiemi di validita'' esatti: verde = stabilizzante, cerchio vuoto = punto escluso', ...
       sprintf('\\surd = valida: stabilizzante in almeno il %.4g%% del dominio', 100*rep.soglia)});
end
