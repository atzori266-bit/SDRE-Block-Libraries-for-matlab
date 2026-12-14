function test_sdre_blocks()
%TEST_SDRE_BLOCKS Simula i blocchi di SDRE_Lib e confronta K con icare.

root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
addpath(fullfile(root, 'src'));
tol = 1e-6;
nErr = 0;

% Pendolo 2x2 (theta = 0.4)
th = 0.4;
m = 0.062; L = 0.303; J_p = 0.0019874; g = 9.8065; k = 0.002; Jt = J_p + m*L^2;
A2 = [-k/Jt, m*g*L*(sin(th)/th)/Jt; 1 0];
B2 = [m*L*cos(th)/Jt; 0];
Q2 = diag([10 100]); R2 = 1.222;

% Sistema 4x4 con 2 ingressi
rng(3);
A4 = randn(4); B4 = randn(4, 2); Q4 = eye(4); R4 = diag([1 2]);

casi = {
  % blocco                 A   B   Q   R   param maschera                 confronto
  'SDRE Autovalori',      A2, B2, Q2, R2, {},                             'ref'
  'SDRE Schur',           A2, B2, Q2, R2, {},                             'ref'
  'SDRE ICARE',           A2, B2, Q2, R2, {},                             'ref'
  'SDRE Closed Form P1',  A2, B2, Q2, R2, {},                             'ref'
  'SDRE Closed Form P2',  A2, B2, Q2, R2, {},                             'P2'
  'SDRE Autovalori',      A4, B4, Q4, R4, {},                             'ref'
  'SDRE Autovalori',      A4, B4, Q4, R4, {'segno', 'u = -K*x  (K = inv(R)*B''*P)'}, 'neg'
  'SDRE Schur',           A4, B4, Q4, R4, {},                             'ref'
  'SDRE Schur',           A4, B4, Q4, R4, {'riordino', 'ordschur (solo simulazione)'}, 'ref'
  'SDRE ICARE',           A4, B4, Q4, R4, {},                             'ref'
  'SDRE ICARE',           A4, B4, Q4, R4, {'segno', 'u = -K*x  (K = inv(R)*B''*P)'}, 'neg'
};

for c = 1:size(casi, 1)
    [nome, A, B, Q, R, par, tipo] = casi{c, :};
    y = simula(nome, A, B, Q, R, par);
    K = y{1}; tc = y{2};
    [~, Kc] = icare(A, B, Q, R);
    switch tipo
        case 'ref', Katt = -Kc;
        case 'neg', Katt =  Kc;
        case 'P2',  Katt = sdre_closedform2x2_p2(A, B, Q, R);
    end
    e = norm(K - Katt) / norm(Katt);
    ok = isequal(size(K), size(Katt)) && e < tol && isscalar(tc) && tc >= 0;
    nErr = nErr + ~ok;
    etichetta = strjoin(par, '=');
    if numel(etichetta) > 38, etichetta = [etichetta(1:35) '...']; end
    fprintf('%-24s n=%d m=%d %-40s err %.1e  t_calc %.1e s  %s\n', nome, size(A,1), ...
        size(B,2), etichetta, e, tc, ternario(ok, 'OK', 'FALLITO'));
end

% Blocco Test: K canonico, 8 booleani in simulazione, indice della canonica
[stab, ~, Kall] = sdre_cf2x2_tutte(A2, B2, Q2, R2);
y = simula('SDRE Test Forma Chiusa', A2, B2, Q2, R2, {'test_avvio', 'off'});
[~, Kc] = icare(A2, B2, Q2, R2);
ok = norm(y{1} + Kc) / norm(Kc) < tol && isequal(logical(y{2}(:)), stab) && y{3} == 1 && ...
     norm(Kall(1, :) - y{1}) < 1e-12;
nErr = nErr + ~ok;
fprintf('%-24s valide_sim [%s], canonica %d, K = K icare           %s\n', ...
    'SDRE Test Forma Chiusa', num2str(y{2}(:).'), y{3}, ternario(ok, 'OK', 'FALLITO'));

% Blocco Test: test analitico all'avvio (StartFcn)
evalin('base', 'clear sdre_test_risultato');
ws = warning('off', 'SDRE:test:puntiIsolati');
wc = warning('off', 'SDRE:test:canonica');
evalc('simula(''SDRE Test Forma Chiusa'', A2, B2, Q2, R2, {''test_avvio'', ''on''});');
warning(ws); warning(wc);
ok = evalin('base', 'exist(''sdre_test_risultato'', ''var'')') == 1;
if ok
    rep = evalin('base', 'sdre_test_risultato');
    ok = numel(rep.valide) == 8 && rep.valide(1) && strcmp(rep.insieme{1}, '[0, pi/2) U (pi/2, pi]');
end
nErr = nErr + ~ok;
fprintf('%-24s test analitico all''avvio -> sdre_test_risultato        %s\n', ...
    'SDRE Test Forma Chiusa', ternario(ok, 'OK', 'FALLITO'));

% Blocco Test senza canonica: K = 0 e warning, la simulazione prosegue
A90 = [-0.26043, 23.98899*sin(pi/2)/(pi/2); 1, 0];
B90 = [0; 0];
lastwarn('');
evalc('y = simula(''SDRE Test Forma Chiusa'', A90, B90, Q2, R2, {''test_avvio'', ''off''});');
[msg, id] = lastwarn;
ok = all(y{1} == 0) && y{3} == 0 && strcmp(id, 'SDRE:test:K0');
nErr = nErr + ~ok;
fprintf('%-24s b11 = 0: K = 0, canonica 0, warning "%s"  %s\n', ...
    'SDRE Test Forma Chiusa', msg(1:min(end, 40)), ternario(ok, 'OK', 'FALLITO'));

% Il closed form deve rifiutare un sistema 4x4
try
    simula('SDRE Closed Form P1', A4, B4(:,1), Q4, R4(1,1), {});
    ok = false;
catch
    ok = true;
end
nErr = nErr + ~ok;
fprintf('%-24s rifiuta ingresso 4x4                                       %s\n', ...
    'SDRE Closed Form P1', ternario(ok, 'OK', 'FALLITO'));

if nErr > 0
    error('test_sdre_blocks: %d controlli falliti', nErr);
end
fprintf('\nTutti i blocchi superano i controlli.\n');
end

% -------------------------------------------------------------------------
function y = simula(nome, A, B, Q, R, par)
% Restituisce l'ultimo campione di ogni uscita del blocco
mdl = 'sdre_test_harness';
if bdIsLoaded(mdl), close_system(mdl, 0); end
new_system(mdl);
load_system('SDRE_Lib');
c = onCleanup(@() close_system(mdl, 0));

set_param(mdl, 'Solver', 'FixedStepDiscrete', 'FixedStep', '0.01', 'StopTime', '0.02');
blk = [mdl '/SDRE'];
add_block(['SDRE_Lib/' nome], blk, 'Position', [200 50 340 170]);
for i = 1:2:numel(par)
    set_param(blk, par{i}, par{i+1});
end

ingressi = {A, B, Q, R};
for i = 1:4
    cb = sprintf('%s/C%d', mdl, i);
    add_block('simulink/Sources/Constant', cb, 'Value', mat2str(ingressi{i}, 17), ...
        'Position', [60 30+40*i 120 50+40*i]);
    add_line(mdl, sprintf('C%d/1', i), sprintf('SDRE/%d', i));
end
nOut = numel(get_param(blk, 'PortHandles').Outport);
for i = 1:nOut
    wb = sprintf('%s/W%d', mdl, i);
    add_block('simulink/Sinks/To Workspace', wb, 'VariableName', sprintf('uscita%d', i), ...
        'SaveFormat', 'Timeseries', 'Position', [420 40+60*i 500 60+60*i]);
    add_line(mdl, sprintf('SDRE/%d', i), sprintf('W%d/1', i));
end

out = sim(mdl);
y = cell(1, nOut);
for i = 1:nOut
    d = double(out.get(sprintf('uscita%d', i)).Data);
    if ndims(d) == 3
        y{i} = d(:, :, end);
    else
        y{i} = d(end, :);
    end
end
end

function s = ternario(c, a, b)
if c, s = a; else, s = b; end
end
