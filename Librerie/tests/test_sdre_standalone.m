function test_sdre_standalone()
%TEST_SDRE_STANDALONE Usa i blocchi di blocchi/*.slx come un utente che li scarica.
%   Ogni blocco e' copiato da solo in un modello nuovo, SENZA la libreria
%   ne' src/ sul path, e simulato; K e' confrontato con icare. Per il blocco
%   Test si esegue anche il test analitico all'avvio, con il codice
%   incorporato nel blocco.

root = fileparts(fileparts(mfilename('fullpath')));
src  = fullfile(root, 'src');
dirB = fullfile(root, 'blocchi');
tol  = 1e-6;
nErr = 0;

% Riferimenti calcolati con src/ sul path
addpath(src);
th = 0.4;
m = 0.062; L = 0.303; J_p = 0.0019874; g = 9.8065; k = 0.002; Jt = J_p + m*L^2;
A2 = [-k/Jt, m*g*L*(sin(th)/th)/Jt; 1 0];
B2 = [m*L*cos(th)/Jt; 0];
Q2 = diag([10 100]); R2 = 1.222;
rng(3);
A4 = randn(4); B4 = randn(4, 2); Q4 = eye(4); R4 = diag([1 2]);
[~, Kc2] = icare(A2, B2, Q2, R2);
[~, Kc4] = icare(A4, B4, Q4, R4);
Kp2 = sdre_closedform2x2_p2(A2, B2, Q2, R2);
stab2 = sdre_cf2x2_tutte(A2, B2, Q2, R2);

% Da qui in poi: nessun file della libreria sul path
percorso = path;
ripristina = onCleanup(@() path(percorso));
cartella = cd(tempdir);               % la cartella corrente non deve vedere la libreria
torna = onCleanup(@() cd(cartella));
tmpTest = fullfile(tempdir, 'SDRE_Lib_test');
rimuovi = {src, root, dirB, tmpTest};
for i = 1:numel(rimuovi)
    if contains([pathsep path pathsep], [pathsep rimuovi{i} pathsep])
        rmpath(rimuovi{i});
    end
end
if exist(tmpTest, 'dir')
    rmdir(tmpTest, 's');
end
if bdIsLoaded('SDRE_Lib'), close_system('SDRE_Lib', 0); end
clear functions %#ok<CLFUNC>
ok = isempty(which('sdre_eigen')) && isempty(which('sdre_test_matematico')) && isempty(which('SDRE_Lib'));
nErr = nErr + ~ok;
fprintf('libreria e src/ fuori dal path                                   %s\n', esito(ok));

file = dir(fullfile(dirB, '*.slx'));
fprintf('Blocchi autonomi in blocchi/: %s\n', strjoin({file.name}, ', '));

casi = {
  % file                     A   B   Q   R   K atteso
  'SDRE_Autovalori',        A2, B2, Q2, R2, -Kc2
  'SDRE_Schur',             A2, B2, Q2, R2, -Kc2
  'SDRE_ICARE',             A2, B2, Q2, R2, -Kc2
  'SDRE_ClosedForm_P1',     A2, B2, Q2, R2, -Kc2
  'SDRE_ClosedForm_P2',     A2, B2, Q2, R2, Kp2
  'SDRE_Autovalori',        A4, B4, Q4, R4, -Kc4
  'SDRE_Schur',             A4, B4, Q4, R4, -Kc4
  'SDRE_ICARE',             A4, B4, Q4, R4, -Kc4
};
for c = 1:size(casi, 1)
    [nome, A, B, Q, R, Katt] = casi{c, :};
    [y, info] = simula(fullfile(dirB, [nome '.slx']), A, B, Q, R, {});
    e = norm(y{1} - Katt) / norm(Katt);
    ok = isequal(size(y{1}), size(Katt)) && e < tol && info.autonomo;
    nErr = nErr + ~ok;
    fprintf('%-22s n=%d m=%d  err %.1e  link %-4s  aiuto interno %d  %s\n', nome, ...
        size(A, 1), size(B, 2), e, info.link, info.aiuto, esito(ok));
end

% Blocco Test: simulazione e test analitico all'avvio con il codice incorporato
fTest = fullfile(dirB, 'SDRE_Test_FormaChiusa.slx');
y = simula(fTest, A2, B2, Q2, R2, {'test_avvio', 'off'});
ok = norm(y{1} + Kc2) / norm(Kc2) < tol && isequal(logical(y{2}(:)), stab2) && y{3} == 1;
nErr = nErr + ~ok;
fprintf('%-22s valide_sim [%s], canonica %d, K = K icare   %s\n', 'SDRE_Test_FormaChiusa', ...
    num2str(y{2}(:).'), y{3}, esito(ok));

evalin('base', 'clear sdre_test_risultato');
ws = warning('off', 'SDRE:test:puntiIsolati');
wc = warning('off', 'SDRE:test:canonica');
evalc('[~, info] = simula(fTest, A2, B2, Q2, R2, {''test_avvio'', ''on''});');
warning(ws); warning(wc);
ok = evalin('base', 'exist(''sdre_test_risultato'', ''var'')') == 1 && info.autonomo;
if ok
    rep = evalin('base', 'sdre_test_risultato');
    ok = isequal(rep.valide, [true true false(1, 6)]) && ...
         strcmp(rep.insieme{1}, '[0, pi/2) U (pi/2, pi]') && ...
         strcmp(fileparts(which('sdre_test_matematico')), tmpTest);
end
nErr = nErr + ~ok;
fprintf('%-22s test analitico all''avvio con codice incorporato   %s\n', ...
    'SDRE_Test_FormaChiusa', esito(ok));
fprintf('  (codice estratto in %s)\n', tmpTest);

ok = ~bdIsLoaded('SDRE_Lib');
nErr = nErr + ~ok;
fprintf('SDRE_Lib mai caricata                                            %s\n', esito(ok));

if nErr > 0
    error('test_sdre_standalone: %d controlli falliti', nErr);
end
fprintf('\nTutti i blocchi autonomi superano i controlli.\n');
end

% -------------------------------------------------------------------------
function [y, info] = simula(fileBlocco, A, B, Q, R, par)
% Copia il blocco del file autonomo in un modello nuovo, chiude il file e
% simula: restituisce l'ultimo campione di ogni uscita
[~, src] = fileparts(fileBlocco);
if bdIsLoaded(src), close_system(src, 0); end
load_system(fileBlocco);
blocchi = find_system(src, 'SearchDepth', 1, 'Mask', 'on');
assert(numel(blocchi) == 1, 'il file %s deve contenere un solo blocco', src);

mdl = 'sdre_harness_autonomo';
if bdIsLoaded(mdl), close_system(mdl, 0); end
new_system(mdl);
c = onCleanup(@() close_system(mdl, 0));
blk = [mdl '/SDRE'];
add_block(blocchi{1}, blk, 'Position', [200 50 340 170]);
close_system(src, 0);

info.link = get_param(blk, 'LinkStatus');
info.aiuto = ~contains(get_param(blk, 'MaskHelp'), 'which(');
info.autonomo = strcmp(info.link, 'none') && info.aiuto;

set_param(mdl, 'Solver', 'FixedStepDiscrete', 'FixedStep', '0.01', 'StopTime', '0.02');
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

function s = esito(c)
if c, s = 'OK'; else, s = 'FALLITO'; end
end
